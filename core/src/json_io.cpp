#include "pulsespice/json_io.hpp"

#include <cmath>
#include <iomanip>
#include <sstream>

namespace pulsespice {

std::string jsonEscape(const std::string& s) {
    std::string out;
    out.reserve(s.size() + 8);
    for (unsigned char c : s) {
        switch (c) {
            case '\"': out += "\\\""; break;
            case '\\': out += "\\\\"; break;
            case '\b': out += "\\b"; break;
            case '\f': out += "\\f"; break;
            case '\n': out += "\\n"; break;
            case '\r': out += "\\r"; break;
            case '\t': out += "\\t"; break;
            default:
                if (c < 0x20) {
                    char buf[8];
                    std::snprintf(buf, sizeof(buf), "\\u%04x", c);
                    out += buf;
                } else {
                    out.push_back(static_cast<char>(c));
                }
        }
    }
    return out;
}

namespace {

inline void writeNum(std::ostringstream& os, double v) {
    if (!std::isfinite(v)) {
        os << "null";
    } else if (v == 0.0) {
        os << "0";
    } else {
        os << std::setprecision(9) << v;
    }
}

void writeDoubleVec(std::ostringstream& os, const std::vector<double>& vec) {
    os << "[";
    for (size_t i = 0; i < vec.size(); ++i) {
        if (i > 0) os << ",";
        writeNum(os, vec[i]);
    }
    os << "]";
}

std::string compTypeStr(ComponentType t) {
    switch (t) {
        case ComponentType::RESISTOR: return "R";
        case ComponentType::CAPACITOR: return "C";
        case ComponentType::INDUCTOR: return "L";
        case ComponentType::MUTUAL_K: return "K";
        case ComponentType::VSOURCE: return "V";
        case ComponentType::ISOURCE: return "I";
        case ComponentType::VCVS: return "E";
        case ComponentType::VCCS: return "G";
        case ComponentType::CCCS: return "F";
        case ComponentType::CCVS: return "H";
        case ComponentType::DIODE: return "D";
        case ComponentType::BJT: return "Q";
        case ComponentType::MOSFET: return "M";
        case ComponentType::VSWITCH: return "S";
    }
    return "?";
}

void writeStats(std::ostringstream& os, const SolverStats& s) {
    os << "{"
       << "\"mna_size\":" << s.mna_size << ","
       << "\"matrix_nnz\":" << s.matrix_nnz << ","
       << "\"factor_nnz\":" << s.factor_nnz << ","
       << "\"fill_in_pct\":"; writeNum(os, s.fill_in_pct); os << ","
       << "\"used_sparse\":" << (s.used_sparse ? "true" : "false") << ","
       << "\"total_nr_iters\":" << s.total_nr_iters << ","
       << "\"total_lu_solves\":" << s.total_lu_solves << ","
       << "\"accepted_steps\":" << s.accepted_steps << ","
       << "\"rejected_steps\":" << s.rejected_steps << ","
       << "\"solve_time_ms\":"; writeNum(os, s.solve_time_ms); os << ","
       << "\"convergence_path\":\"" << jsonEscape(s.convergence_path) << "\","
       << "\"max_kcl_residual\":"; writeNum(os, s.max_kcl_residual);
    os << "}";
}

void writeFft(std::ostringstream& os, const FftResult& f) {
    os << "{"
       << "\"valid\":" << (f.valid ? "true" : "false") << ","
       << "\"signal_name\":\"" << jsonEscape(f.signal_name) << "\","
       << "\"sample_rate_hz\":"; writeNum(os, f.sample_rate_hz); os << ","
       << "\"fft_size\":" << f.fft_size << ","
       << "\"fundamental_hz\":"; writeNum(os, f.fundamental_hz); os << ","
       << "\"fundamental_vpeak\":"; writeNum(os, f.fundamental_vpeak); os << ","
       << "\"thd_pct\":"; writeNum(os, f.thd_pct); os << ","
       << "\"thd_db\":"; writeNum(os, f.thd_db); os << ","
       << "\"snr_db\":"; writeNum(os, f.snr_db); os << ","
       << "\"sinad_db\":"; writeNum(os, f.sinad_db); os << ","
       << "\"enob\":"; writeNum(os, f.enob); os << ","
       << "\"frequencies\":"; writeDoubleVec(os, f.frequencies); os << ","
       << "\"mag_v\":"; writeDoubleVec(os, f.mag_v); os << ","
       << "\"mag_dbv\":"; writeDoubleVec(os, f.mag_dbv); os << ","
       << "\"harmonics\":[";
    for (size_t i = 0; i < f.harmonics_dbv.size(); ++i) {
        if (i > 0) os << ",";
        os << "{\"order\":" << f.harmonics_dbv[i].first << ",\"dbv\":";
        writeNum(os, f.harmonics_dbv[i].second);
        os << "}";
    }
    os << "]}";
}

void writeTopologyInner(std::ostringstream& os, const Circuit& ckt) {
    os << "{"
       << "\"title\":\"" << jsonEscape(ckt.title) << "\","
       << "\"num_nodes\":" << ckt.num_voltage_nodes << ","
       << "\"num_branches\":" << ckt.num_branches << ","
       << "\"mna_size\":" << ckt.mna_size() << ","
       << "\"nodes\":[";
    for (size_t i = 0; i < ckt.node_names.size(); ++i) {
        if (i > 0) os << ",";
        os << "\"" << jsonEscape(ckt.node_names[i]) << "\"";
    }
    os << "],\"params\":[";
    for (size_t i = 0; i < ckt.param_order.size(); ++i) {
        if (i > 0) os << ",";
        const std::string& k = ckt.param_order[i];
        os << "{\"name\":\"" << jsonEscape(k) << "\",\"value\":";
        writeNum(os, ckt.params.at(k));
        os << "}";
    }
    os << "],\"components\":[";
    for (size_t i = 0; i < ckt.components.size(); ++i) {
        if (i > 0) os << ",";
        const auto& c = ckt.components[i];
        os << "{\"name\":\"" << jsonEscape(c.name) << "\","
           << "\"type\":\"" << compTypeStr(c.type) << "\","
           << "\"value\":"; writeNum(os, c.value); os << ","
           << "\"tol\":"; writeNum(os, c.tol); os << ","
           << "\"model\":\"" << jsonEscape(c.model_name) << "\","
           << "\"nodes\":[";
        for (size_t k = 0; k < c.node_names.size(); ++k) {
            if (k > 0) os << ",";
            os << "\"" << jsonEscape(c.node_names[k]) << "\"";
        }
        os << "]}";
    }
    os << "]}";
}

} // namespace

std::string serializeCircuitTopology(const Circuit& ckt) {
    std::ostringstream os;
    writeTopologyInner(os, ckt);
    return os.str();
}

std::string serializeFullResult(const Circuit& ckt, const FullSimulationResult& res) {
    std::ostringstream os;
    os << "{"
       << "\"ok\":" << (res.ok ? "true" : "false") << ","
       << "\"title\":\"" << jsonEscape(res.title) << "\","
       << "\"error\":\"" << jsonEscape(res.error) << "\","
       << "\"topology\":";
    writeTopologyInner(os, ckt);

    // OP
    os << ",\"op\":";
    if (!res.has_op) {
        os << "null";
    } else {
        os << "{"
           << "\"converged\":" << (res.op.converged ? "true" : "false") << ","
           << "\"error\":\"" << jsonEscape(res.op.error) << "\","
           << "\"total_power_w\":"; writeNum(os, res.op.total_power_w); os << ","
           << "\"node_voltages\":{";
        bool first = true;
        for (const auto& kv : res.op.node_voltages) {
            if (!first) os << ",";
            first = false;
            os << "\"" << jsonEscape(kv.first) << "\":";
            writeNum(os, kv.second);
        }
        os << "},\"branch_currents\":{";
        first = true;
        for (const auto& kv : res.op.branch_currents) {
            if (!first) os << ",";
            first = false;
            os << "\"" << jsonEscape(kv.first) << "\":";
            writeNum(os, kv.second);
        }
        os << "},\"devices\":[";
        for (size_t i = 0; i < res.op.device_op.size(); ++i) {
            if (i > 0) os << ",";
            const auto& d = res.op.device_op[i];
            os << "{\"name\":\"" << jsonEscape(d.name) << "\","
               << "\"type\":\"" << jsonEscape(d.type) << "\","
               << "\"voltage\":"; writeNum(os, d.voltage); os << ","
               << "\"current\":"; writeNum(os, d.current); os << ","
               << "\"power_w\":"; writeNum(os, d.power_w); os << ","
               << "\"region\":\"" << jsonEscape(d.region) << "\"}";
        }
        os << "],\"stats\":";
        writeStats(os, res.op.stats);
        os << "}";
    }

    // DC
    os << ",\"dc\":";
    if (!res.has_dc) {
        os << "null";
    } else {
        os << "{"
           << "\"converged\":" << (res.dc.converged ? "true" : "false") << ","
           << "\"error\":\"" << jsonEscape(res.dc.error) << "\","
           << "\"sweep_source\":\"" << jsonEscape(res.dc.sweep_source) << "\","
           << "\"sweep_values\":"; writeDoubleVec(os, res.dc.sweep_values); os << ","
           << "\"node_voltages\":{";
        bool first = true;
        for (const auto& kv : res.dc.node_voltages) {
            if (!first) os << ",";
            first = false;
            os << "\"" << jsonEscape(kv.first) << "\":";
            writeDoubleVec(os, kv.second);
        }
        os << "},\"branch_currents\":{";
        first = true;
        for (const auto& kv : res.dc.branch_currents) {
            if (!first) os << ",";
            first = false;
            os << "\"" << jsonEscape(kv.first) << "\":";
            writeDoubleVec(os, kv.second);
        }
        os << "},\"stats\":";
        writeStats(os, res.dc.stats);
        os << "}";
    }

    // AC
    os << ",\"ac\":";
    if (!res.has_ac) {
        os << "null";
    } else {
        os << "{"
           << "\"converged\":" << (res.ac.converged ? "true" : "false") << ","
           << "\"error\":\"" << jsonEscape(res.ac.error) << "\","
           << "\"frequencies\":"; writeDoubleVec(os, res.ac.frequencies); os << ","
           << "\"node_traces\":{";
        bool first = true;
        for (const auto& kv : res.ac.node_traces) {
            if (!first) os << ",";
            first = false;
            os << "\"" << jsonEscape(kv.first) << "\":{"
               << "\"mag_linear\":"; writeDoubleVec(os, kv.second.mag_linear); os << ","
               << "\"mag_db\":"; writeDoubleVec(os, kv.second.mag_db); os << ","
               << "\"phase_deg\":"; writeDoubleVec(os, kv.second.phase_deg); os << ","
               << "\"group_delay_s\":"; writeDoubleVec(os, kv.second.group_delay_s);
            os << "}";
        }
        os << "},\"branch_traces\":{";
        first = true;
        for (const auto& kv : res.ac.branch_traces) {
            if (!first) os << ",";
            first = false;
            os << "\"" << jsonEscape(kv.first) << "\":{"
               << "\"mag_linear\":"; writeDoubleVec(os, kv.second.mag_linear); os << ","
               << "\"mag_db\":"; writeDoubleVec(os, kv.second.mag_db); os << ","
               << "\"phase_deg\":"; writeDoubleVec(os, kv.second.phase_deg); os << ","
               << "\"group_delay_s\":"; writeDoubleVec(os, kv.second.group_delay_s);
            os << "}";
        }
        os << "},\"stats\":";
        writeStats(os, res.ac.stats);
        os << "}";
    }

    // TRAN
    os << ",\"tran\":";
    if (!res.has_tran) {
        os << "null";
    } else {
        os << "{"
           << "\"converged\":" << (res.tran.converged ? "true" : "false") << ","
           << "\"error\":\"" << jsonEscape(res.tran.error) << "\","
           << "\"time\":"; writeDoubleVec(os, res.tran.time); os << ","
           << "\"timesteps\":"; writeDoubleVec(os, res.tran.timesteps); os << ","
           << "\"node_voltages\":{";
        bool first = true;
        for (const auto& kv : res.tran.node_voltages) {
            if (!first) os << ",";
            first = false;
            os << "\"" << jsonEscape(kv.first) << "\":";
            writeDoubleVec(os, kv.second);
        }
        os << "},\"branch_currents\":{";
        first = true;
        for (const auto& kv : res.tran.branch_currents) {
            if (!first) os << ",";
            first = false;
            os << "\"" << jsonEscape(kv.first) << "\":";
            writeDoubleVec(os, kv.second);
        }
        os << "},\"spectra\":{";
        first = true;
        for (const auto& kv : res.tran.spectra) {
            if (!first) os << ",";
            first = false;
            os << "\"" << jsonEscape(kv.first) << "\":";
            writeFft(os, kv.second);
        }
        os << "},\"stats\":";
        writeStats(os, res.tran.stats);
        os << "}";
    }

    os << "}";
    return os.str();
}

std::string serializeMcResult(const Circuit& ckt, const McResult& res) {
    std::ostringstream os;
    os << "{"
       << "\"ok\":" << (res.ok ? "true" : "false") << ","
       << "\"error\":\"" << jsonEscape(res.error) << "\","
       << "\"mode\":\"" << jsonEscape(res.mode) << "\","
       << "\"target_node\":\"" << jsonEscape(res.target_node) << "\","
       << "\"runs_requested\":" << res.runs_requested << ","
       << "\"runs_succeeded\":" << res.runs_succeeded << ","
       << "\"threads_used\":" << res.threads_used << ","
       << "\"elapsed_ms\":"; writeNum(os, res.elapsed_ms); os << ","
       << "\"topology\":"; writeTopologyInner(os, ckt); os << ","
       << "\"envelope\":{"
       << "\"x\":"; writeDoubleVec(os, res.envelope.x); os << ","
       << "\"nominal\":"; writeDoubleVec(os, res.envelope.nominal); os << ","
       << "\"mean\":"; writeDoubleVec(os, res.envelope.mean); os << ","
       << "\"minus1sigma\":"; writeDoubleVec(os, res.envelope.minus1sigma); os << ","
       << "\"plus1sigma\":"; writeDoubleVec(os, res.envelope.plus1sigma); os << ","
       << "\"min_band\":"; writeDoubleVec(os, res.envelope.min_band); os << ","
       << "\"max_band\":"; writeDoubleVec(os, res.envelope.max_band); os << ","
       << "\"ghost_traces\":[";
    for (size_t i = 0; i < res.envelope.ghost_traces.size(); ++i) {
        if (i > 0) os << ",";
        writeDoubleVec(os, res.envelope.ghost_traces[i]);
    }
    os << "]},\"metrics\":[";
    for (size_t i = 0; i < res.metrics.size(); ++i) {
        if (i > 0) os << ",";
        const auto& m = res.metrics[i];
        os << "{\"name\":\"" << jsonEscape(m.name) << "\","
           << "\"unit\":\"" << jsonEscape(m.unit) << "\","
           << "\"nominal\":"; writeNum(os, m.nominal); os << ","
           << "\"mean\":"; writeNum(os, m.mean); os << ","
           << "\"stddev\":"; writeNum(os, m.stddev); os << ","
           << "\"min\":"; writeNum(os, m.min_val); os << ","
           << "\"max\":"; writeNum(os, m.max_val); os << ","
           << "\"p5\":"; writeNum(os, m.p5); os << ","
           << "\"p95\":"; writeNum(os, m.p95); os << ","
           << "\"samples\":"; writeDoubleVec(os, m.samples); os << ","
           << "\"histogram\":[";
        for (size_t b = 0; b < m.histogram.size(); ++b) {
            if (b > 0) os << ",";
            os << "{\"lo\":"; writeNum(os, m.histogram[b].lo);
            os << ",\"hi\":"; writeNum(os, m.histogram[b].hi);
            os << ",\"count\":" << m.histogram[b].count << "}";
        }
        os << "]}";
    }
    os << "]}";
    return os.str();
}

std::string serializeBenchmarkResult(const std::vector<BenchmarkPoint>& pts) {
    std::ostringstream os;
    os << "{\"ok\":true,\"points\":[";
    for (size_t i = 0; i < pts.size(); ++i) {
        if (i > 0) os << ",";
        const auto& p = pts[i];
        os << "{\"nodes\":" << p.nodes
           << ",\"mna_dim\":" << p.mna_dim
           << ",\"nnz\":" << p.nnz
           << ",\"sparse_factor_nnz\":" << p.sparse_factor_nnz
           << ",\"dense_ms\":"; writeNum(os, p.dense_ms);
        os << ",\"sparse_ms\":"; writeNum(os, p.sparse_ms);
        os << ",\"speedup\":"; writeNum(os, p.speedup);
        os << ",\"max_diff\":"; writeNum(os, p.max_diff);
        os << "}";
    }
    os << "]}";
    return os.str();
}

std::string serializeTranCsv(const TranResult& res) {
    std::ostringstream os;
    os << "time";
    for (const auto& kv : res.node_voltages) os << ",V(" << kv.first << ")";
    for (const auto& kv : res.branch_currents) os << "," << kv.first;
    os << "\n";
    os << std::setprecision(10);
    for (size_t i = 0; i < res.time.size(); ++i) {
        os << res.time[i];
        for (const auto& kv : res.node_voltages) os << "," << kv.second[i];
        for (const auto& kv : res.branch_currents) os << "," << kv.second[i];
        os << "\n";
    }
    return os.str();
}

std::string serializeAcCsv(const AcResult& res) {
    std::ostringstream os;
    os << "frequency_hz";
    for (const auto& kv : res.node_traces) {
        os << ",dB(V(" << kv.first << ")),Phase(V(" << kv.first << "))";
    }
    os << "\n";
    os << std::setprecision(10);
    for (size_t i = 0; i < res.frequencies.size(); ++i) {
        os << res.frequencies[i];
        for (const auto& kv : res.node_traces) {
            os << "," << kv.second.mag_db[i] << "," << kv.second.phase_deg[i];
        }
        os << "\n";
    }
    return os.str();
}

std::string serializeDcCsv(const DcResult& res) {
    std::ostringstream os;
    os << res.sweep_source;
    for (const auto& kv : res.node_voltages) os << ",V(" << kv.first << ")";
    for (const auto& kv : res.branch_currents) os << "," << kv.first;
    os << "\n";
    os << std::setprecision(10);
    for (size_t i = 0; i < res.sweep_values.size(); ++i) {
        os << res.sweep_values[i];
        for (const auto& kv : res.node_voltages) os << "," << kv.second[i];
        for (const auto& kv : res.branch_currents) os << "," << kv.second[i];
        os << "\n";
    }
    return os.str();
}

} // namespace pulsespice
