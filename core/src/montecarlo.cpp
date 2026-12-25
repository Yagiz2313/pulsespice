#include "pulsespice/montecarlo.hpp"
#include "pulsespice/expr.hpp"
#include "pulsespice/solver.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>
#include <numeric>
#include <random>

#ifdef _WIN32
#define WIN32_LEAN_AND_MEAN
#include <windows.h>
#else
#include <thread>
#endif

namespace pulsespice {

namespace {

int detectHardwareThreads() {
#ifdef _WIN32
    SYSTEM_INFO si;
    GetSystemInfo(&si);
    int n = static_cast<int>(si.dwNumberOfProcessors);
    return (n > 0) ? n : 4;
#else
    unsigned int n = std::thread::hardware_concurrency();
    return (n > 0) ? static_cast<int>(n) : 4;
#endif
}

std::string pickTargetNode(const Circuit& ckt, const std::string& requested) {
    if (!requested.empty()) {
        std::string lo = toLower(requested);
        if (ckt.node_map.count(lo) && ckt.node_map.at(lo) > 0) return lo;
    }
    // Prefer common output node names
    const char* preferred[] = {"out", "vout", "vo", "load", "v_out", "vc", "vd", "y"};
    for (const char* p : preferred) {
        if (ckt.node_map.count(p) && ckt.node_map.at(p) > 0) return p;
    }
    // Otherwise pick the last top-level non-ground node
    for (int i = ckt.num_voltage_nodes; i >= 1; --i) {
        if (ckt.node_names[i].find(':') == std::string::npos) return ckt.node_names[i];
    }
    return (ckt.num_voltage_nodes >= 1) ? ckt.node_names[1] : "";
}

double sampleToleranceFactor(std::mt19937& rng, double tol, const std::string& dist) {
    if (tol <= 0.0) return 1.0;
    if (dist == "uniform") {
        std::uniform_real_distribution<double> u(-tol, tol);
        return std::max(0.05, 1.0 + u(rng));
    }
    // Gaussian 3-sigma = tol (industry standard 3-sigma manufacturing spread)
    std::normal_distribution<double> g(0.0, tol / 3.0);
    double delta = std::max(-tol * 1.5, std::min(tol * 1.5, g(rng)));
    return std::max(0.05, 1.0 + delta);
}

Circuit perturbCircuit(const Circuit& base, unsigned int seed) {
    Circuit ckt = base;
    std::mt19937 rng(seed);
    bool any_explicit_tol = false;
    for (const auto& c : ckt.components) {
        if (c.tol > 0.0) {
            any_explicit_tol = true;
            break;
        }
    }

    // If user didn't specify per-component tol= and didn't set rtol/ctol, apply sensible 5% R / 10% C / 10% L defaults
    double def_r = ckt.mc.default_r_tol;
    double def_c = ckt.mc.default_c_tol;
    double def_l = ckt.mc.default_l_tol;
    if (!any_explicit_tol && def_r == 0.0 && def_c == 0.0 && def_l == 0.0) {
        def_r = 0.05;
        def_c = 0.10;
        def_l = 0.10;
    }

    for (auto& c : ckt.components) {
        double tol = c.tol;
        std::string dist = (c.tol > 0.0) ? c.tol_dist : ckt.mc.distribution;
        if (tol <= 0.0) {
            if (c.type == ComponentType::RESISTOR) tol = def_r;
            else if (c.type == ComponentType::CAPACITOR) tol = def_c;
            else if (c.type == ComponentType::INDUCTOR) tol = def_l;
        }
        if (tol > 0.0) {
            c.value *= sampleToleranceFactor(rng, tol, dist);
        }
    }
    return ckt;
}

std::vector<double> resampleTrace(const std::vector<double>& t,
                                  const std::vector<double>& y,
                                  const std::vector<double>& grid) {
    std::vector<double> out(grid.size(), 0.0);
    if (t.empty() || y.empty()) return out;
    size_t idx = 0;
    for (size_t k = 0; k < grid.size(); ++k) {
        double tk = grid[k];
        while (idx + 1 < t.size() && t[idx + 1] < tk) ++idx;
        if (idx + 1 < t.size()) {
            double den = t[idx + 1] - t[idx];
            double a = (den > 0.0) ? ((tk - t[idx]) / den) : 0.0;
            a = std::max(0.0, std::min(1.0, a));
            out[k] = y[idx] + a * (y[idx + 1] - y[idx]);
        } else {
            out[k] = y.back();
        }
    }
    return out;
}

double computeCutoff3dB(const std::vector<double>& freqs, const std::vector<double>& db) {
    if (freqs.size() < 2 || freqs.size() != db.size()) return 0.0;
    double ref = db.front();
    double target = ref - 3.0103;
    for (size_t i = 1; i < db.size(); ++i) {
        if (db[i] <= target && db[i - 1] > target) {
            double alpha = (db[i - 1] - target) / std::max(1e-12, db[i - 1] - db[i]);
            return freqs[i - 1] * std::pow(freqs[i] / freqs[i - 1], alpha);
        }
    }
    // High-pass fallback: check from high frequency downward
    ref = db.back();
    target = ref - 3.0103;
    for (size_t i = db.size() - 1; i >= 1; --i) {
        if (db[i - 1] <= target && db[i] > target) {
            double alpha = (db[i] - target) / std::max(1e-12, db[i] - db[i - 1]);
            return freqs[i] * std::pow(freqs[i - 1] / freqs[i], alpha);
        }
    }
    return 0.0;
}

McMetricStats summarizeMetric(const std::string& name, const std::string& unit,
                              double nominal, const std::vector<double>& vals) {
    McMetricStats ms;
    ms.name = name;
    ms.unit = unit;
    ms.nominal = nominal;
    ms.samples = vals;
    if (vals.empty()) return ms;

    std::vector<double> sorted = vals;
    std::sort(sorted.begin(), sorted.end());

    double sum = std::accumulate(sorted.begin(), sorted.end(), 0.0);
    ms.mean = sum / static_cast<double>(sorted.size());
    double var = 0.0;
    for (double v : sorted) var += (v - ms.mean) * (v - ms.mean);
    ms.stddev = std::sqrt(var / std::max<size_t>(1, sorted.size() - 1));
    ms.min_val = sorted.front();
    ms.max_val = sorted.back();
    ms.p5 = sorted[static_cast<size_t>(0.05 * (sorted.size() - 1))];
    ms.p95 = sorted[static_cast<size_t>(0.95 * (sorted.size() - 1))];

    // 14-bin histogram
    int nbins = 14;
    double span = ms.max_val - ms.min_val;
    if (span <= 1e-18) span = std::max(1e-9, std::fabs(ms.mean) * 0.02);
    double bw = span / nbins;
    ms.histogram.resize(nbins);
    for (int b = 0; b < nbins; ++b) {
        ms.histogram[b].lo = ms.min_val + b * bw;
        ms.histogram[b].hi = ms.min_val + (b + 1) * bw;
        ms.histogram[b].count = 0;
    }
    for (double v : sorted) {
        int b = static_cast<int>((v - ms.min_val) / bw);
        b = std::max(0, std::min(nbins - 1, b));
        ++ms.histogram[b].count;
    }
    return ms;
}

struct TrialOutput {
    bool ok = false;
    std::vector<double> trace;
    double m1 = 0.0;
    double m2 = 0.0;
};

struct WorkerTask {
    const Circuit* base_ckt;
    const std::string* mode;
    const std::string* target_node;
    const std::vector<double>* grid_x;
    unsigned int base_seed;
    int start_idx;
    int end_idx;
    std::vector<TrialOutput>* outputs;
};

void executeWorkerRange(WorkerTask* task) {
    const Circuit& base = *task->base_ckt;
    const std::string& mode = *task->mode;
    const std::string& node = *task->target_node;
    const std::vector<double>& grid_x = *task->grid_x;

    for (int i = task->start_idx; i < task->end_idx; ++i) {
        Circuit trial_ckt = perturbCircuit(base, task->base_seed + static_cast<unsigned int>(i) * 2654435761u);
        TrialOutput& out = (*task->outputs)[i];

        if (mode == "ac") {
            AcResult ac = solveAcAnalysis(trial_ckt);
            if (ac.converged && ac.node_traces.count(node)) {
                out.ok = true;
                out.trace = ac.node_traces[node].mag_db;
                out.m1 = computeCutoff3dB(ac.frequencies, out.trace);
                out.m2 = *std::max_element(out.trace.begin(), out.trace.end());
            }
        } else if (mode == "tran") {
            TranResult tr = solveTransient(trial_ckt);
            if (tr.converged && tr.node_voltages.count(node) && !tr.time.empty()) {
                out.ok = true;
                const auto& y = tr.node_voltages[node];
                out.trace = resampleTrace(tr.time, y, grid_x);
                out.m1 = *std::max_element(y.begin(), y.end());
                // Steady-state (last 30%) peak-to-peak or final value
                size_t s0 = static_cast<size_t>(y.size() * 0.7);
                double lo = *std::min_element(y.begin() + s0, y.end());
                double hi = *std::max_element(y.begin() + s0, y.end());
                out.m2 = (hi - lo > 1e-6) ? (hi - lo) : y.back();
            }
        } else {
            OpResult op = solveOperatingPoint(trial_ckt);
            if (op.converged && op.node_voltages.count(node)) {
                out.ok = true;
                out.m1 = op.node_voltages[node];
                out.m2 = op.total_power_w;
            }
        }
    }
}

#ifdef _WIN32
DWORD WINAPI winThreadEntry(LPVOID param) {
    executeWorkerRange(static_cast<WorkerTask*>(param));
    return 0;
}
#endif

} // namespace

McResult runMonteCarlo(const Circuit& base_ckt,
                       const std::string& target_node_req,
                       const std::string& mode_override) {
    McResult res;
    auto t0 = std::chrono::high_resolution_clock::now();

    std::string mode = toLower(mode_override);
    if (mode.empty()) {
        if (base_ckt.ac.enabled) mode = "ac";
        else if (base_ckt.tran.enabled) mode = "tran";
        else mode = "op";
    }
    res.mode = mode;

    std::string target_node = pickTargetNode(base_ckt, target_node_req);
    if (target_node.empty()) {
        res.ok = false;
        res.error = "No valid target node found for Monte Carlo analysis.";
        return res;
    }
    res.target_node = target_node;

    int runs = std::max(5, std::min(1000, base_ckt.mc.runs > 0 ? base_ckt.mc.runs : 100));
    res.runs_requested = runs;

    // 1. Run nominal baseline first
    std::vector<double> grid_x;
    std::vector<double> nominal_y;
    double nom_m1 = 0.0, nom_m2 = 0.0;
    std::string m1_name, m1_unit, m2_name, m2_unit;

    if (mode == "ac") {
        AcResult nom = solveAcAnalysis(base_ckt);
        if (!nom.converged || !nom.node_traces.count(target_node)) {
            res.ok = false;
            res.error = "Nominal AC analysis failed: " + nom.error;
            return res;
        }
        grid_x = nom.frequencies;
        nominal_y = nom.node_traces[target_node].mag_db;
        nom_m1 = computeCutoff3dB(grid_x, nominal_y);
        nom_m2 = *std::max_element(nominal_y.begin(), nominal_y.end());
        m1_name = "Cutoff Frequency (-3dB)";
        m1_unit = "Hz";
        m2_name = "Peak Magnitude";
        m2_unit = "dB";
    } else if (mode == "tran") {
        TranResult nom = solveTransient(base_ckt);
        if (!nom.converged || !nom.node_voltages.count(target_node) || nom.time.size() < 2) {
            res.ok = false;
            res.error = "Nominal Transient analysis failed: " + nom.error;
            return res;
        }
        int grid_n = 300;
        grid_x.resize(grid_n);
        double ts = nom.time.front(), te = nom.time.back();
        for (int k = 0; k < grid_n; ++k) {
            grid_x[k] = ts + (te - ts) * k / static_cast<double>(grid_n - 1);
        }
        const auto& y = nom.node_voltages[target_node];
        nominal_y = resampleTrace(nom.time, y, grid_x);
        nom_m1 = *std::max_element(y.begin(), y.end());
        size_t s0 = static_cast<size_t>(y.size() * 0.7);
        double lo = *std::min_element(y.begin() + s0, y.end());
        double hi = *std::max_element(y.begin() + s0, y.end());
        nom_m2 = (hi - lo > 1e-6) ? (hi - lo) : y.back();
        m1_name = "Peak Voltage V(" + target_node + ")";
        m1_unit = "V";
        m2_name = (hi - lo > 1e-6) ? "Steady-State Ripple (Vpp)" : "Steady-State Final Voltage";
        m2_unit = "V";
    } else {
        OpResult nom = solveOperatingPoint(base_ckt);
        if (!nom.converged || !nom.node_voltages.count(target_node)) {
            res.ok = false;
            res.error = "Nominal DC OP failed: " + nom.error;
            return res;
        }
        nom_m1 = nom.node_voltages[target_node];
        nom_m2 = nom.total_power_w;
        m1_name = "DC Node Voltage V(" + target_node + ")";
        m1_unit = "V";
        m2_name = "Total DC Power Dissipation";
        m2_unit = "W";
    }

    // 2. Dispatch parallel worker threads across hardware cores
    int hw_threads = detectHardwareThreads();
    int nthreads = (base_ckt.mc.threads > 0) ? base_ckt.mc.threads : hw_threads;
    nthreads = std::max(1, std::min(nthreads, runs));
    res.threads_used = nthreads;

    std::vector<TrialOutput> outputs(runs);
    std::vector<WorkerTask> tasks(nthreads);
    int base_chunk = runs / nthreads;
    int rem = runs % nthreads;
    int cur = 0;
    for (int t = 0; t < nthreads; ++t) {
        int len = base_chunk + (t < rem ? 1 : 0);
        tasks[t] = {&base_ckt, &mode, &target_node, &grid_x,
                    base_ckt.mc.seed, cur, cur + len, &outputs};
        cur += len;
    }

    if (nthreads == 1) {
        executeWorkerRange(&tasks[0]);
    } else {
#ifdef _WIN32
        std::vector<HANDLE> handles;
        handles.reserve(nthreads);
        for (int t = 0; t < nthreads; ++t) {
            HANDLE h = CreateThread(nullptr, 0, winThreadEntry, &tasks[t], 0, nullptr);
            if (h) handles.push_back(h);
            else executeWorkerRange(&tasks[t]);
        }
        if (!handles.empty()) {
            WaitForMultipleObjects(static_cast<DWORD>(handles.size()), handles.data(), TRUE, INFINITE);
            for (HANDLE h : handles) CloseHandle(h);
        }
#else
        std::vector<std::thread> workers;
        for (int t = 0; t < nthreads; ++t) {
            workers.emplace_back(executeWorkerRange, &tasks[t]);
        }
        for (auto& w : workers) w.join();
#endif
    }

    // 3. Aggregate statistical envelopes & scalar metrics
    std::vector<double> m1_vals, m2_vals;
    std::vector<const std::vector<double>*> valid_traces;
    for (const auto& o : outputs) {
        if (!o.ok) continue;
        ++res.runs_succeeded;
        m1_vals.push_back(o.m1);
        m2_vals.push_back(o.m2);
        if (!o.trace.empty() && o.trace.size() == grid_x.size()) {
            valid_traces.push_back(&o.trace);
        }
    }

    if (res.runs_succeeded == 0) {
        res.ok = false;
        res.error = "All Monte Carlo trials failed to converge.";
        return res;
    }

    if (!valid_traces.empty()) {
        size_t M = grid_x.size();
        res.envelope.x = grid_x;
        res.envelope.nominal = nominal_y;
        res.envelope.mean.assign(M, 0.0);
        res.envelope.minus1sigma.assign(M, 0.0);
        res.envelope.plus1sigma.assign(M, 0.0);
        res.envelope.min_band.assign(M, std::numeric_limits<double>::infinity());
        res.envelope.max_band.assign(M, -std::numeric_limits<double>::infinity());

        for (size_t k = 0; k < M; ++k) {
            double sum = 0.0;
            double lo = std::numeric_limits<double>::infinity();
            double hi = -std::numeric_limits<double>::infinity();
            for (const auto* tr : valid_traces) {
                double v = (*tr)[k];
                sum += v;
                if (v < lo) lo = v;
                if (v > hi) hi = v;
            }
            double mean = sum / static_cast<double>(valid_traces.size());
            double var = 0.0;
            for (const auto* tr : valid_traces) {
                double d = (*tr)[k] - mean;
                var += d * d;
            }
            double sd = std::sqrt(var / std::max<size_t>(1, valid_traces.size() - 1));
            res.envelope.mean[k] = mean;
            res.envelope.minus1sigma[k] = mean - sd;
            res.envelope.plus1sigma[k] = mean + sd;
            res.envelope.min_band[k] = lo;
            res.envelope.max_band[k] = hi;
        }

        // Keep up to 35 ghost traces for crisp visualization without bloating JSON payload
        size_t ghost_count = std::min<size_t>(35, valid_traces.size());
        size_t stride = std::max<size_t>(1, valid_traces.size() / ghost_count);
        for (size_t i = 0; i < valid_traces.size() && res.envelope.ghost_traces.size() < ghost_count; i += stride) {
            res.envelope.ghost_traces.push_back(*valid_traces[i]);
        }
    }

    if (!m1_vals.empty()) {
        if (mode != "ac" || nom_m1 > 0.0) {
            res.metrics.push_back(summarizeMetric(m1_name, m1_unit, nom_m1, m1_vals));
        }
        res.metrics.push_back(summarizeMetric(m2_name, m2_unit, nom_m2, m2_vals));
    }

    res.ok = true;
    auto t1 = std::chrono::high_resolution_clock::now();
    res.elapsed_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    return res;
}

} // namespace pulsespice
