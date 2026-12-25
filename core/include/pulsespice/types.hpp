#pragma once

#include <cmath>
#include <complex>
#include <map>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace pulsespice {

constexpr double kPi = 3.14159265358979323846;
constexpr double kTwoPi = 2.0 * kPi;
constexpr double kBoltzmann = 1.380649e-23;
constexpr double kElemCharge = 1.602176634e-19;
constexpr double kDefaultTempK = 300.15; // 27 deg C
constexpr double kThermalVoltage = kBoltzmann * kDefaultTempK / kElemCharge; // ~0.025865 V

enum class ComponentType {
    RESISTOR,
    CAPACITOR,
    INDUCTOR,
    MUTUAL_K,
    VSOURCE,
    ISOURCE,
    VCVS,
    VCCS,
    CCCS,
    CCVS,
    DIODE,
    BJT,
    MOSFET,
    VSWITCH
};

enum class WaveformType {
    NONE,
    SIN,
    PULSE,
    PWL,
    EXP,
    CHIRP
};

struct WaveformSpec {
    WaveformType type = WaveformType::NONE;
    // SIN: vo, va, freq, td, theta, phase_deg
    // PULSE: v1, v2, td, tr, tf, pw, per
    // EXP: v1, v2, td1, tau1, td2, tau2
    // CHIRP: vo, va, f0, f1, t1
    std::vector<double> p;
    std::vector<std::pair<double, double>> pwl;

    double eval(double t, double dc_fallback) const {
        switch (type) {
            case WaveformType::NONE:
                return dc_fallback;
            case WaveformType::SIN: {
                double vo = p.size() > 0 ? p[0] : 0.0;
                double va = p.size() > 1 ? p[1] : 0.0;
                double freq = p.size() > 2 ? p[2] : 0.0;
                double td = p.size() > 3 ? p[3] : 0.0;
                double theta = p.size() > 4 ? p[4] : 0.0;
                double phase = p.size() > 5 ? p[5] * kPi / 180.0 : 0.0;
                if (t <= td) return vo + va * std::sin(phase);
                double dt = t - td;
                return vo + va * std::exp(-theta * dt) * std::sin(kTwoPi * freq * dt + phase);
            }
            case WaveformType::PULSE: {
                double v1 = p.size() > 0 ? p[0] : 0.0;
                double v2 = p.size() > 1 ? p[1] : 0.0;
                double td = p.size() > 2 ? p[2] : 0.0;
                double tr = (p.size() > 3 && p[3] > 0.0) ? p[3] : 1e-9;
                double tf = (p.size() > 4 && p[4] > 0.0) ? p[4] : 1e-9;
                double pw = p.size() > 5 ? p[5] : 1e-6;
                double per = p.size() > 6 ? p[6] : 1e30;
                if (t < td) return v1;
                double dt = t - td;
                if (per > 0.0 && per < 1e29) {
                    dt = std::fmod(dt, per);
                    if (dt < 0.0) dt += per;
                }
                if (dt < tr) {
                    return v1 + (v2 - v1) * (dt / tr);
                } else if (dt < tr + pw) {
                    return v2;
                } else if (dt < tr + pw + tf) {
                    return v2 + (v1 - v2) * ((dt - tr - pw) / tf);
                } else {
                    return v1;
                }
            }
            case WaveformType::PWL: {
                if (pwl.empty()) return dc_fallback;
                if (t <= pwl.front().first) return pwl.front().second;
                if (t >= pwl.back().first) return pwl.back().second;
                for (size_t i = 0; i + 1 < pwl.size(); ++i) {
                    if (t >= pwl[i].first && t <= pwl[i + 1].first) {
                        double dt = pwl[i + 1].first - pwl[i].first;
                        if (dt <= 0.0) return pwl[i + 1].second;
                        double alpha = (t - pwl[i].first) / dt;
                        return pwl[i].second + alpha * (pwl[i + 1].second - pwl[i].second);
                    }
                }
                return pwl.back().second;
            }
            case WaveformType::EXP: {
                double v1 = p.size() > 0 ? p[0] : 0.0;
                double v2 = p.size() > 1 ? p[1] : 0.0;
                double td1 = p.size() > 2 ? p[2] : 0.0;
                double tau1 = (p.size() > 3 && p[3] > 0.0) ? p[3] : 1e-6;
                double td2 = p.size() > 4 ? p[4] : td1 + tau1;
                double tau2 = (p.size() > 5 && p[5] > 0.0) ? p[5] : tau1;
                if (t <= td1) return v1;
                double rise = (v2 - v1) * (1.0 - std::exp(-(t - td1) / tau1));
                if (t <= td2) return v1 + rise;
                double fall = (v1 - v2) * (1.0 - std::exp(-(t - td2) / tau2));
                return v1 + rise + fall;
            }
            case WaveformType::CHIRP: {
                double vo = p.size() > 0 ? p[0] : 0.0;
                double va = p.size() > 1 ? p[1] : 1.0;
                double f0 = p.size() > 2 ? p[2] : 100.0;
                double f1 = p.size() > 3 ? p[3] : 10000.0;
                double t1 = (p.size() > 4 && p[4] > 0.0) ? p[4] : 1e-3;
                double k = (f1 - f0) / t1;
                double phase = kTwoPi * (f0 * t + 0.5 * k * t * t);
                return vo + va * std::sin(phase);
            }
        }
        return dc_fallback;
    }

    void collectBreakpoints(double tstart, double tstop, std::vector<double>& out) const {
        if (type == WaveformType::PULSE) {
            double td = p.size() > 2 ? p[2] : 0.0;
            double tr = (p.size() > 3 && p[3] > 0.0) ? p[3] : 1e-9;
            double tf = (p.size() > 4 && p[4] > 0.0) ? p[4] : 1e-9;
            double pw = p.size() > 5 ? p[5] : 1e-6;
            double per = p.size() > 6 ? p[6] : 1e30;
            int max_cycles = 5000;
            double base = td;
            for (int c = 0; c < max_cycles && base <= tstop; ++c) {
                double pts[4] = {base, base + tr, base + tr + pw, base + tr + pw + tf};
                for (double pt : pts) {
                    if (pt > tstart && pt < tstop) out.push_back(pt);
                }
                if (per <= 0.0 || per >= 1e29) break;
                base += per;
            }
        } else if (type == WaveformType::PWL) {
            for (const auto& pt : pwl) {
                if (pt.first > tstart && pt.first < tstop) out.push_back(pt.first);
            }
        } else if (type == WaveformType::EXP) {
            double td1 = p.size() > 2 ? p[2] : 0.0;
            double td2 = p.size() > 4 ? p[4] : td1;
            if (td1 > tstart && td1 < tstop) out.push_back(td1);
            if (td2 > tstart && td2 < tstop) out.push_back(td2);
        }
    }
};

struct DeviceModel {
    std::string name;
    std::string kind; // D, NPN, PNP, NMOS, PMOS, SW
    std::unordered_map<std::string, double> params;

    double get(const std::string& key, double fallback) const {
        auto it = params.find(key);
        return (it != params.end()) ? it->second : fallback;
    }
};

struct Component {
    std::string name;
    ComponentType type = ComponentType::RESISTOR;
    std::vector<std::string> node_names;
    std::vector<int> nodes; // 0 = GND, 1..N = unknown voltages
    double value = 0.0;     // R, C, L, DC val, Gain, Coupling k
    double ac_mag = 0.0;
    double ac_phase_deg = 0.0;
    bool has_ac = false;
    bool has_ic = false;
    double ic = 0.0;
    double tol = 0.0;       // fractional tolerance, e.g. 0.05 for 5%
    std::string tol_dist = "gaussian"; // gaussian (3-sigma) or uniform
    std::string model_name;
    std::string ref_dev1;   // for CCCS/CCVS (V-source name) or K (L1 name)
    std::string ref_dev2;   // for K (L2 name)
    int ref_idx1 = -1;
    int ref_idx2 = -1;
    int branch_idx = -1;    // MNA branch current index (offset after num_nodes)
    double area = 1.0;
    double w = 10e-6;       // MOSFET width
    double l = 1e-6;        // MOSFET length
    WaveformSpec waveform;
    std::unordered_map<std::string, double> extra;
};

struct OpSpec {
    bool enabled = false;
};

struct DcSpec {
    bool enabled = false;
    std::string source_name;
    double start = 0.0;
    double stop = 5.0;
    double step = 0.1;
};

struct AcSpec {
    bool enabled = false;
    std::string sweep_type = "dec"; // dec, oct, lin
    int points = 25;
    double fstart = 10.0;
    double fstop = 1e6;
};

enum class IntegrationMethod {
    BACKWARD_EULER,
    TRAPEZOIDAL,
    GEAR2
};

struct TranSpec {
    bool enabled = false;
    double tstep = 1e-6;
    double tstop = 1e-3;
    double tstart = 0.0;
    double tmax = 0.0;
    bool uic = false;
    bool adaptive = true;
    IntegrationMethod method = IntegrationMethod::TRAPEZOIDAL;
};

struct FourSpec {
    bool enabled = false;
    double freq = 1000.0;
    std::string node_name;
};

struct McSpec {
    bool enabled = false;
    int runs = 100;
    unsigned int seed = 42;
    int threads = 0; // 0 = auto
    double default_r_tol = 0.0;
    double default_c_tol = 0.0;
    double default_l_tol = 0.0;
    std::string distribution = "gaussian";
};

struct SolverOptions {
    double reltol = 1e-3;
    double abstol = 1e-12;
    double vntol = 1e-6;
    double gmin = 1e-12;
    int max_nr_iter = 100;
    int max_tran_steps = 250000;
    bool force_dense = false;
    bool force_sparse = false;
    double temp_c = 27.0;
};

struct Circuit {
    std::string title;
    std::vector<std::string> node_names; // index 0 is "0"
    std::unordered_map<std::string, int> node_map;
    std::vector<Component> components;
    std::unordered_map<std::string, DeviceModel> models;
    std::unordered_map<std::string, double> params;
    std::unordered_map<std::string, double> initial_conditions;
    std::vector<std::string> param_order;

    OpSpec op;
    DcSpec dc;
    AcSpec ac;
    TranSpec tran;
    FourSpec four;
    McSpec mc;
    SolverOptions options;

    int num_voltage_nodes = 0; // excluding ground (0)
    int num_branches = 0;      // voltage sources, inductors, VCVS, CCVS
    int mna_size() const { return num_voltage_nodes + num_branches; }

    int getOrCreateNode(const std::string& raw_name);
    int findComponentByName(const std::string& name) const;
    void finalizeIndices();
};

struct SolverStats {
    int mna_size = 0;
    int matrix_nnz = 0;
    int factor_nnz = 0;
    double fill_in_pct = 0.0;
    bool used_sparse = false;
    int total_nr_iters = 0;
    int total_lu_solves = 0;
    int accepted_steps = 0;
    int rejected_steps = 0;
    double solve_time_ms = 0.0;
    std::string convergence_path = "direct_nr";
    double max_kcl_residual = 0.0;
};

struct DevicePower {
    std::string name;
    std::string type;
    double voltage = 0.0;
    double current = 0.0;
    double power_w = 0.0;
    std::string region;
};

struct OpResult {
    bool converged = false;
    std::string error;
    std::map<std::string, double> node_voltages;
    std::map<std::string, double> branch_currents;
    std::vector<DevicePower> device_op;
    double total_power_w = 0.0;
    SolverStats stats;
};

struct DcResult {
    bool converged = false;
    std::string error;
    std::string sweep_source;
    std::vector<double> sweep_values;
    std::map<std::string, std::vector<double>> node_voltages;
    std::map<std::string, std::vector<double>> branch_currents;
    SolverStats stats;
};

struct AcTrace {
    std::vector<double> mag_linear;
    std::vector<double> mag_db;
    std::vector<double> phase_deg;
    std::vector<double> group_delay_s;
};

struct AcResult {
    bool converged = false;
    std::string error;
    std::vector<double> frequencies;
    std::map<std::string, AcTrace> node_traces;
    std::map<std::string, AcTrace> branch_traces;
    SolverStats stats;
};

struct FftResult {
    bool valid = false;
    std::string signal_name;
    double sample_rate_hz = 0.0;
    int fft_size = 0;
    double fundamental_hz = 0.0;
    double fundamental_vpeak = 0.0;
    double thd_pct = 0.0;
    double thd_db = 0.0;
    double snr_db = 0.0;
    double sinad_db = 0.0;
    double enob = 0.0;
    std::vector<double> frequencies;
    std::vector<double> mag_v;
    std::vector<double> mag_dbv;
    std::vector<std::pair<int, double>> harmonics_dbv; // (harmonic #, dBV)
};

struct TranResult {
    bool converged = false;
    std::string error;
    std::vector<double> time;
    std::vector<double> timesteps;
    std::map<std::string, std::vector<double>> node_voltages;
    std::map<std::string, std::vector<double>> branch_currents;
    std::map<std::string, FftResult> spectra;
    SolverStats stats;
};

struct FullSimulationResult {
    std::string title;
    bool ok = true;
    std::string error;
    bool has_op = false;
    bool has_dc = false;
    bool has_ac = false;
    bool has_tran = false;
    OpResult op;
    DcResult dc;
    AcResult ac;
    TranResult tran;
};

} // namespace pulsespice
