#include "pulsespice/expr.hpp"
#include "pulsespice/json_io.hpp"
#include "pulsespice/linalg.hpp"
#include "pulsespice/montecarlo.hpp"
#include "pulsespice/parser.hpp"
#include "pulsespice/solver.hpp"

#include <cstdlib>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>

using namespace pulsespice;

namespace {

std::string readFileText(const std::string& path) {
    if (path == "-") {
        std::ostringstream ss;
        ss << std::cin.rdbuf();
        return ss.str();
    }
    std::ifstream ifs(path);
    if (!ifs) {
        throw std::runtime_error("Could not open input file: " + path);
    }
    std::ostringstream ss;
    ss << ifs.rdbuf();
    return ss.str();
}

void writeOutputText(const std::string& path, const std::string& data) {
    if (path.empty() || path == "-") {
        std::cout << data << "\n";
        return;
    }
    std::ofstream ofs(path);
    if (!ofs) throw std::runtime_error("Could not write output file: " + path);
    ofs << data;
}

void printUsage() {
    std::cerr
        << "PulseSPICE v1.0.0 - C++14 Analog/Mixed-Signal SPICE Engine\n"
        << "Usage:\n"
        << "  pulsespice run <netlist.cir | -> [--format json|csv] [--out file]\n"
        << "                 [--method trap|be|gear2] [--adaptive 0|1]\n"
        << "                 [--solver auto|dense|sparse] [--param k=v ...]\n"
        << "  pulsespice mc  <netlist.cir | -> [--runs N] [--seed S] [--threads T]\n"
        << "                 [--node NAME] [--mode ac|tran|op] [--rtol 0.05] [--ctol 0.10]\n"
        << "                 [--dist gaussian|uniform] [--param k=v ...] [--out file]\n"
        << "  pulsespice bench [--nodes 50,100,200,400,600]\n"
        << "  pulsespice inspect <netlist.cir | ->\n";
}

} // namespace

int main(int argc, char** argv) {
    if (argc < 2) {
        printUsage();
        return 1;
    }

    std::string cmd = toLower(argv[1]);
    if (cmd == "-h" || cmd == "--help" || cmd == "help") {
        printUsage();
        return 0;
    }

    try {
        if (cmd == "bench") {
            std::vector<int> counts = {32, 64, 128, 256, 400, 600};
            std::string out_file;
            for (int i = 2; i < argc; ++i) {
                std::string arg = argv[i];
                if (arg == "--nodes" && i + 1 < argc) {
                    counts.clear();
                    std::istringstream iss(argv[++i]);
                    std::string tok;
                    while (std::getline(iss, tok, ',')) {
                        int v = std::atoi(tok.c_str());
                        if (v >= 4) counts.push_back(v);
                    }
                } else if (arg == "--out" && i + 1 < argc) {
                    out_file = argv[++i];
                }
            }
            auto pts = runSparseVsDenseBenchmark(counts);
            writeOutputText(out_file, serializeBenchmarkResult(pts));
            return 0;
        }

        if (argc < 3) {
            printUsage();
            return 1;
        }
        std::string input_path = argv[2];
        std::string netlist = readFileText(input_path);

        std::string format = "json";
        std::string out_file;
        std::string method_override;
        int adaptive_override = -1;
        std::string solver_override = "auto";
        int mc_runs = -1;
        int mc_seed = -1;
        int mc_threads = -1;
        double mc_rtol = -1.0, mc_ctol = -1.0, mc_ltol = -1.0;
        std::string mc_dist;
        std::string mc_node;
        std::string mc_mode;
        std::unordered_map<std::string, double> param_overrides;

        for (int i = 3; i < argc; ++i) {
            std::string arg = argv[i];
            if (arg == "--format" && i + 1 < argc) format = toLower(argv[++i]);
            else if (arg == "--out" && i + 1 < argc) out_file = argv[++i];
            else if (arg == "--method" && i + 1 < argc) method_override = toLower(argv[++i]);
            else if (arg == "--adaptive" && i + 1 < argc) adaptive_override = std::atoi(argv[++i]);
            else if (arg == "--solver" && i + 1 < argc) solver_override = toLower(argv[++i]);
            else if (arg == "--runs" && i + 1 < argc) mc_runs = std::atoi(argv[++i]);
            else if (arg == "--seed" && i + 1 < argc) mc_seed = std::atoi(argv[++i]);
            else if (arg == "--threads" && i + 1 < argc) mc_threads = std::atoi(argv[++i]);
            else if (arg == "--rtol" && i + 1 < argc) mc_rtol = std::atof(argv[++i]);
            else if (arg == "--ctol" && i + 1 < argc) mc_ctol = std::atof(argv[++i]);
            else if (arg == "--ltol" && i + 1 < argc) mc_ltol = std::atof(argv[++i]);
            else if (arg == "--dist" && i + 1 < argc) mc_dist = toLower(argv[++i]);
            else if (arg == "--node" && i + 1 < argc) mc_node = toLower(argv[++i]);
            else if (arg == "--mode" && i + 1 < argc) mc_mode = toLower(argv[++i]);
            else if (arg == "--param" && i + 1 < argc) {
                std::string kv = argv[++i];
                size_t eq = kv.find('=');
                if (eq != std::string::npos) {
                    std::string k = toLower(trim(kv.substr(0, eq)));
                    std::string v = trim(kv.substr(eq + 1));
                    double dv = 0.0;
                    if (parseSpiceNumber(v, param_overrides, dv)) {
                        param_overrides[k] = dv;
                    }
                }
            }
        }

        ParseResult parsed = parseNetlist(netlist, param_overrides);
        if (!parsed.ok) {
            std::string err_json = "{\"ok\":false,\"error\":\"" + jsonEscape(parsed.error) + "\"}";
            writeOutputText(out_file, err_json);
            return 2;
        }

        Circuit& ckt = parsed.circuit;
        if (solver_override == "dense") ckt.options.force_dense = true;
        else if (solver_override == "sparse") ckt.options.force_sparse = true;

        if (!method_override.empty()) {
            if (method_override == "be" || method_override == "euler") ckt.tran.method = IntegrationMethod::BACKWARD_EULER;
            else if (method_override == "gear" || method_override == "gear2" || method_override == "bdf2")
                ckt.tran.method = IntegrationMethod::GEAR2;
            else ckt.tran.method = IntegrationMethod::TRAPEZOIDAL;
        }
        if (adaptive_override >= 0) ckt.tran.adaptive = (adaptive_override != 0);

        if (cmd == "inspect") {
            writeOutputText(out_file, serializeCircuitTopology(ckt));
            return 0;
        }

        if (cmd == "mc") {
            if (mc_runs > 0) ckt.mc.runs = mc_runs;
            if (mc_seed >= 0) ckt.mc.seed = static_cast<unsigned int>(mc_seed);
            if (mc_threads >= 0) ckt.mc.threads = mc_threads;
            if (mc_rtol >= 0.0) ckt.mc.default_r_tol = mc_rtol;
            if (mc_ctol >= 0.0) ckt.mc.default_c_tol = mc_ctol;
            if (mc_ltol >= 0.0) ckt.mc.default_l_tol = mc_ltol;
            if (!mc_dist.empty()) ckt.mc.distribution = mc_dist;

            McResult mc = runMonteCarlo(ckt, mc_node, mc_mode);
            writeOutputText(out_file, serializeMcResult(ckt, mc));
            return mc.ok ? 0 : 3;
        }

        if (cmd == "run") {
            FullSimulationResult sim = runCircuitAnalyses(ckt);
            if (format == "csv") {
                if (sim.has_tran && sim.tran.converged) writeOutputText(out_file, serializeTranCsv(sim.tran));
                else if (sim.has_ac && sim.ac.converged) writeOutputText(out_file, serializeAcCsv(sim.ac));
                else if (sim.has_dc && sim.dc.converged) writeOutputText(out_file, serializeDcCsv(sim.dc));
                else writeOutputText(out_file, serializeFullResult(ckt, sim));
            } else {
                writeOutputText(out_file, serializeFullResult(ckt, sim));
            }
            return sim.ok ? 0 : 3;
        }

        printUsage();
        return 1;
    } catch (const std::exception& ex) {
        std::cout << "{\"ok\":false,\"error\":\"" << jsonEscape(ex.what()) << "\"}\n";
        return 4;
    }
}
