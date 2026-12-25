#include "pulsespice/parser.hpp"
#include "pulsespice/expr.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <sstream>
#include <stdexcept>

namespace pulsespice {

// ---------------- Circuit helper methods ----------------

int Circuit::getOrCreateNode(const std::string& raw_name) {
    if (node_names.empty()) {
        node_names.push_back("0");
        node_map["0"] = 0;
        node_map["gnd"] = 0;
    }
    std::string key = toLower(trim(raw_name));
    if (key == "0" || key == "gnd") return 0;
    auto it = node_map.find(key);
    if (it != node_map.end()) return it->second;
    int idx = static_cast<int>(node_names.size());
    node_names.push_back(key);
    node_map[key] = idx;
    return idx;
}

int Circuit::findComponentByName(const std::string& name) const {
    std::string key = toLower(trim(name));
    for (size_t i = 0; i < components.size(); ++i) {
        if (toLower(components[i].name) == key) return static_cast<int>(i);
    }
    return -1;
}

void Circuit::finalizeIndices() {
    if (node_names.empty()) {
        node_names.push_back("0");
        node_map["0"] = 0;
        node_map["gnd"] = 0;
    }
    num_voltage_nodes = static_cast<int>(node_names.size()) - 1;
    num_branches = 0;

    for (auto& c : components) {
        c.nodes.clear();
        for (const auto& nn : c.node_names) {
            c.nodes.push_back(getOrCreateNode(nn));
        }
        c.branch_idx = -1;
        if (c.type == ComponentType::VSOURCE ||
            c.type == ComponentType::INDUCTOR ||
            c.type == ComponentType::VCVS ||
            c.type == ComponentType::CCVS) {
            c.branch_idx = num_branches++;
        }
    }
    num_voltage_nodes = static_cast<int>(node_names.size()) - 1;

    // Resolve component cross-references (F, H, K)
    for (auto& c : components) {
        if (c.type == ComponentType::CCCS || c.type == ComponentType::CCVS) {
            c.ref_idx1 = findComponentByName(c.ref_dev1);
        } else if (c.type == ComponentType::MUTUAL_K) {
            c.ref_idx1 = findComponentByName(c.ref_dev1);
            c.ref_idx2 = findComponentByName(c.ref_dev2);
        }
    }
}

// ---------------- Parser internals ----------------

namespace {

struct SubcktDef {
    std::string name;
    std::vector<std::string> ports;
    std::unordered_map<std::string, double> default_params;
    std::vector<std::string> body_lines;
};

// Strips inline ';' comments and returns trimmed line
std::string stripComment(const std::string& line) {
    bool in_brace = false;
    for (size_t i = 0; i < line.size(); ++i) {
        if (line[i] == '{') in_brace = true;
        else if (line[i] == '}') in_brace = false;
        else if (!in_brace && line[i] == ';') {
            return trim(line.substr(0, i));
        }
    }
    return trim(line);
}

// Tokenizes a SPICE line while keeping {...} expressions intact and separating parens cleanly
std::vector<std::string> tokenizeLine(const std::string& line) {
    std::vector<std::string> tokens;
    size_t i = 0;
    const size_t n = line.size();
    while (i < n) {
        while (i < n && (std::isspace(static_cast<unsigned char>(line[i])) || line[i] == ',')) ++i;
        if (i >= n) break;

        if (line[i] == '(' || line[i] == ')') {
            tokens.push_back(std::string(1, line[i]));
            ++i;
            continue;
        }

        if (line[i] == '{') {
            int depth = 0;
            size_t start = i;
            while (i < n) {
                if (line[i] == '{') ++depth;
                else if (line[i] == '}') {
                    --depth;
                    if (depth == 0) {
                        ++i;
                        break;
                    }
                }
                ++i;
            }
            tokens.push_back(line.substr(start, i - start));
            continue;
        }

        size_t start = i;
        while (i < n &&
               !std::isspace(static_cast<unsigned char>(line[i])) &&
               line[i] != ',' && line[i] != '(' && line[i] != ')') {
            if (line[i] == '{') {
                int depth = 0;
                while (i < n) {
                    if (line[i] == '{') ++depth;
                    else if (line[i] == '}') {
                        --depth;
                        if (depth == 0) {
                            ++i;
                            break;
                        }
                    }
                    ++i;
                }
            } else {
                ++i;
            }
        }
        tokens.push_back(line.substr(start, i - start));
    }

    // Merge "key", "=", "val" into "key=val" and "key=", "val" into "key=val"
    std::vector<std::string> merged;
    for (size_t k = 0; k < tokens.size(); ++k) {
        if (tokens[k] == "=" && !merged.empty() && k + 1 < tokens.size()) {
            merged.back() += "=" + tokens[k + 1];
            ++k;
        } else if (!tokens[k].empty() && tokens[k].back() == '=' && k + 1 < tokens.size() &&
                   tokens[k + 1] != "(" && tokens[k + 1] != ")") {
            merged.push_back(tokens[k] + tokens[k + 1]);
            ++k;
        } else {
            merged.push_back(tokens[k]);
        }
    }
    return merged;
}

bool splitKeyVal(const std::string& tok, std::string& key, std::string& val) {
    size_t eq = tok.find('=');
    if (eq == std::string::npos || eq == 0 || eq + 1 >= tok.size()) return false;
    key = toLower(trim(tok.substr(0, eq)));
    val = trim(tok.substr(eq + 1));
    return true;
}

void parseWaveform(const std::vector<std::string>& toks,
                   size_t& idx,
                   const std::unordered_map<std::string, double>& params,
                   WaveformSpec& wf) {
    std::string kw = toLower(toks[idx]);
    if (kw == "sin") wf.type = WaveformType::SIN;
    else if (kw == "pulse") wf.type = WaveformType::PULSE;
    else if (kw == "pwl") wf.type = WaveformType::PWL;
    else if (kw == "exp") wf.type = WaveformType::EXP;
    else if (kw == "chirp") wf.type = WaveformType::CHIRP;
    else return;

    ++idx;
    bool has_paren = (idx < toks.size() && toks[idx] == "(");
    if (has_paren) ++idx;

    std::vector<double> vals;
    while (idx < toks.size()) {
        if (has_paren && toks[idx] == ")") {
            ++idx;
            break;
        }
        std::string lo = toLower(toks[idx]);
        if (!has_paren && (lo == "dc" || lo == "ac" || lo == "sin" || lo == "pulse" ||
                           lo == "pwl" || lo == "exp" || lo == "chirp" ||
                           lo.find('=') != std::string::npos)) {
            break;
        }
        double v = 0.0;
        std::string err;
        if (!parseSpiceNumber(toks[idx], params, v, &err)) {
            if (!has_paren) break;
            throw std::runtime_error("Invalid waveform parameter '" + toks[idx] + "': " + err);
        }
        vals.push_back(v);
        ++idx;
    }

    if (wf.type == WaveformType::PWL) {
        wf.pwl.clear();
        for (size_t k = 0; k + 1 < vals.size(); k += 2) {
            wf.pwl.push_back(std::make_pair(vals[k], vals[k + 1]));
        }
    } else {
        wf.p = vals;
    }
}

void parseSourceExtras(const std::vector<std::string>& toks,
                       size_t start_idx,
                       const std::unordered_map<std::string, double>& params,
                       Component& c) {
    size_t i = start_idx;
    bool dc_set = false;
    while (i < toks.size()) {
        std::string lo = toLower(toks[i]);
        if (lo == "dc") {
            ++i;
            if (i < toks.size()) {
                double v = 0.0;
                std::string err;
                if (!parseSpiceNumber(toks[i], params, v, &err))
                    throw std::runtime_error("Invalid DC value for " + c.name + ": " + err);
                c.value = v;
                dc_set = true;
                ++i;
            }
        } else if (lo == "ac") {
            ++i;
            c.has_ac = true;
            c.ac_mag = 1.0;
            c.ac_phase_deg = 0.0;
            if (i < toks.size()) {
                double v = 0.0;
                if (parseSpiceNumber(toks[i], params, v)) {
                    c.ac_mag = v;
                    ++i;
                    if (i < toks.size() && parseSpiceNumber(toks[i], params, v)) {
                        c.ac_phase_deg = v;
                        ++i;
                    }
                }
            }
        } else if (lo == "sin" || lo == "pulse" || lo == "pwl" || lo == "exp" || lo == "chirp") {
            parseWaveform(toks, i, params, c.waveform);
        } else {
            std::string k, vstr;
            if (splitKeyVal(toks[i], k, vstr)) {
                if (k == "tol") {
                    double tv = 0.0;
                    if (parseSpiceNumber(vstr, params, tv)) c.tol = tv;
                } else if (k == "dist") {
                    c.tol_dist = toLower(vstr);
                }
                ++i;
            } else {
                // Shorthand DC value right after nodes
                double v = 0.0;
                std::string err;
                if (!dc_set && parseSpiceNumber(toks[i], params, v, &err)) {
                    c.value = v;
                    dc_set = true;
                    ++i;
                } else {
                    ++i;
                }
            }
        }
    }

    // If no explicit DC value was specified, evaluate waveform at t=0 for DC OP
    if (!dc_set && c.waveform.type != WaveformType::NONE) {
        c.value = c.waveform.eval(0.0, 0.0);
    }
}

void parsePassiveExtras(const std::vector<std::string>& toks,
                        size_t start_idx,
                        const std::unordered_map<std::string, double>& params,
                        Component& c) {
    for (size_t i = start_idx; i < toks.size(); ++i) {
        std::string k, vstr;
        if (!splitKeyVal(toks[i], k, vstr)) continue;
        if (k == "dist") {
            c.tol_dist = toLower(vstr);
            continue;
        }
        double val = 0.0;
        std::string err;
        if (!parseSpiceNumber(vstr, params, val, &err)) {
            throw std::runtime_error("Invalid parameter '" + toks[i] + "' on " + c.name + ": " + err);
        }
        if (k == "ic") {
            c.has_ic = true;
            c.ic = val;
        } else if (k == "tol") {
            c.tol = val;
        } else {
            c.extra[k] = val;
        }
    }
}

void parseComponentLine(const std::string& line,
                        const std::string& prefix,
                        const std::unordered_map<std::string, std::string>& node_alias,
                        const std::unordered_map<std::string, double>& params,
                        const std::unordered_map<std::string, SubcktDef>& subckts,
                        Circuit& ckt,
                        int depth) {
    if (depth > 16) {
        throw std::runtime_error("Subcircuit recursion limit exceeded");
    }

    auto toks = tokenizeLine(line);
    if (toks.empty()) return;

    auto mapNode = [&](const std::string& raw) -> std::string {
        std::string lo = toLower(raw);
        if (lo == "0" || lo == "gnd") return "0";
        auto it = node_alias.find(lo);
        if (it != node_alias.end()) return it->second;
        if (!prefix.empty()) return prefix + ":" + lo;
        return lo;
    };

    auto mapCompName = [&](const std::string& raw) -> std::string {
        std::string lo = toLower(raw);
        if (!prefix.empty()) return prefix + ":" + lo;
        return raw;
    };

    char first = static_cast<char>(std::toupper(static_cast<unsigned char>(toks[0][0])));

    // Subcircuit instantiation: Xname n1 n2 ... subckt_name [k=v ...]
    if (first == 'X') {
        if (toks.size() < 3) throw std::runtime_error("Malformed subcircuit call: " + line);
        std::string inst_name = mapCompName(toks[0]);

        // Separate key=val overrides at the end from positional args
        size_t pos_end = toks.size();
        std::unordered_map<std::string, double> inst_params = params;
        std::vector<std::pair<std::string, std::string>> raw_overrides;
        while (pos_end > 2) {
            std::string k, v;
            if (splitKeyVal(toks[pos_end - 1], k, v)) {
                raw_overrides.push_back(std::make_pair(k, v));
                --pos_end;
            } else {
                break;
            }
        }
        std::string sub_name = toLower(toks[pos_end - 1]);
        auto sit = subckts.find(sub_name);
        if (sit == subckts.end()) {
            throw std::runtime_error("Unknown subcircuit '" + toks[pos_end - 1] + "' in " + toks[0]);
        }
        const SubcktDef& def = sit->second;
        size_t num_conn = pos_end - 2;
        if (num_conn != def.ports.size()) {
            throw std::runtime_error("Subcircuit '" + def.name + "' expects " +
                                     std::to_string(def.ports.size()) + " ports, got " +
                                     std::to_string(num_conn));
        }

        // Apply subcircuit defaults then instance overrides
        for (const auto& kv : def.default_params) inst_params[kv.first] = kv.second;
        for (auto it = raw_overrides.rbegin(); it != raw_overrides.rend(); ++it) {
            double v = 0.0;
            std::string err;
            if (!parseSpiceNumber(it->second, params, v, &err)) {
                throw std::runtime_error("Bad subcircuit param " + it->first + ": " + err);
            }
            inst_params[it->first] = v;
        }

        std::unordered_map<std::string, std::string> child_alias;
        for (size_t p = 0; p < def.ports.size(); ++p) {
            child_alias[toLower(def.ports[p])] = mapNode(toks[1 + p]);
        }

        for (const auto& bline : def.body_lines) {
            parseComponentLine(bline, toLower(inst_name), child_alias, inst_params, subckts, ckt, depth + 1);
        }
        return;
    }

    Component c;
    c.name = mapCompName(toks[0]);

    auto requireNumber = [&](size_t idx, const std::string& what) -> double {
        if (idx >= toks.size()) {
            throw std::runtime_error("Missing " + what + " for component " + c.name);
        }
        double v = 0.0;
        std::string err;
        if (!parseSpiceNumber(toks[idx], params, v, &err)) {
            throw std::runtime_error("Invalid " + what + " '" + toks[idx] + "' for " + c.name + ": " + err);
        }
        return v;
    };

    switch (first) {
        case 'R': {
            if (toks.size() < 4) throw std::runtime_error("Malformed resistor: " + line);
            c.type = ComponentType::RESISTOR;
            c.node_names = {mapNode(toks[1]), mapNode(toks[2])};
            c.value = requireNumber(3, "resistance");
            if (c.value == 0.0) c.value = 1e-9;
            parsePassiveExtras(toks, 4, params, c);
            break;
        }
        case 'C': {
            if (toks.size() < 4) throw std::runtime_error("Malformed capacitor: " + line);
            c.type = ComponentType::CAPACITOR;
            c.node_names = {mapNode(toks[1]), mapNode(toks[2])};
            c.value = requireNumber(3, "capacitance");
            parsePassiveExtras(toks, 4, params, c);
            // If ESR is specified, expand internally as series R_esr + C
            auto esr_it = c.extra.find("esr");
            if (esr_it != c.extra.end() && esr_it->second > 0.0) {
                std::string mid = toLower(c.name) + ":esr_mid";
                Component r_esr;
                r_esr.name = c.name + ":esr";
                r_esr.type = ComponentType::RESISTOR;
                r_esr.node_names = {c.node_names[0], mid};
                r_esr.value = esr_it->second;
                ckt.components.push_back(r_esr);
                c.node_names[0] = mid;
            }
            break;
        }
        case 'L': {
            if (toks.size() < 4) throw std::runtime_error("Malformed inductor: " + line);
            c.type = ComponentType::INDUCTOR;
            c.node_names = {mapNode(toks[1]), mapNode(toks[2])};
            c.value = requireNumber(3, "inductance");
            parsePassiveExtras(toks, 4, params, c);
            auto dcr_it = c.extra.find("dcr");
            if (dcr_it != c.extra.end() && dcr_it->second > 0.0) {
                std::string mid = toLower(c.name) + ":dcr_mid";
                Component r_dcr;
                r_dcr.name = c.name + ":dcr";
                r_dcr.type = ComponentType::RESISTOR;
                r_dcr.node_names = {c.node_names[0], mid};
                r_dcr.value = dcr_it->second;
                ckt.components.push_back(r_dcr);
                c.node_names[0] = mid;
            }
            break;
        }
        case 'K': {
            if (toks.size() < 4) throw std::runtime_error("Malformed mutual inductance K: " + line);
            c.type = ComponentType::MUTUAL_K;
            c.ref_dev1 = mapCompName(toks[1]);
            c.ref_dev2 = mapCompName(toks[2]);
            c.value = requireNumber(3, "coupling factor k");
            if (c.value <= -0.999999 || c.value >= 0.999999) {
                c.value = std::max(-0.9999, std::min(0.9999, c.value));
            }
            break;
        }
        case 'V': {
            if (toks.size() < 3) throw std::runtime_error("Malformed voltage source: " + line);
            c.type = ComponentType::VSOURCE;
            c.node_names = {mapNode(toks[1]), mapNode(toks[2])};
            parseSourceExtras(toks, 3, params, c);
            break;
        }
        case 'I': {
            if (toks.size() < 3) throw std::runtime_error("Malformed current source: " + line);
            c.type = ComponentType::ISOURCE;
            c.node_names = {mapNode(toks[1]), mapNode(toks[2])};
            parseSourceExtras(toks, 3, params, c);
            break;
        }
        case 'E': {
            if (toks.size() < 6) throw std::runtime_error("Malformed VCVS (E): " + line);
            c.type = ComponentType::VCVS;
            c.node_names = {mapNode(toks[1]), mapNode(toks[2]), mapNode(toks[3]), mapNode(toks[4])};
            c.value = requireNumber(5, "VCVS gain");
            break;
        }
        case 'G': {
            if (toks.size() < 6) throw std::runtime_error("Malformed VCCS (G): " + line);
            c.type = ComponentType::VCCS;
            c.node_names = {mapNode(toks[1]), mapNode(toks[2]), mapNode(toks[3]), mapNode(toks[4])};
            c.value = requireNumber(5, "VCCS transconductance");
            break;
        }
        case 'F': {
            if (toks.size() < 5) throw std::runtime_error("Malformed CCCS (F): " + line);
            c.type = ComponentType::CCCS;
            c.node_names = {mapNode(toks[1]), mapNode(toks[2])};
            c.ref_dev1 = mapCompName(toks[3]);
            c.value = requireNumber(4, "CCCS gain");
            break;
        }
        case 'H': {
            if (toks.size() < 5) throw std::runtime_error("Malformed CCVS (H): " + line);
            c.type = ComponentType::CCVS;
            c.node_names = {mapNode(toks[1]), mapNode(toks[2])};
            c.ref_dev1 = mapCompName(toks[3]);
            c.value = requireNumber(4, "CCVS transresistance");
            break;
        }
        case 'D': {
            if (toks.size() < 3) throw std::runtime_error("Malformed diode: " + line);
            c.type = ComponentType::DIODE;
            c.node_names = {mapNode(toks[1]), mapNode(toks[2])};
            c.model_name = (toks.size() >= 4 && toks[3].find('=') == std::string::npos)
                               ? toLower(toks[3])
                               : "default_d";
            size_t opt_start = (toks.size() >= 4 && toks[3].find('=') == std::string::npos) ? 4 : 3;
            for (size_t i = opt_start; i < toks.size(); ++i) {
                std::string k, v;
                if (splitKeyVal(toks[i], k, v)) {
                    double dv = 0.0;
                    if (parseSpiceNumber(v, params, dv)) {
                        if (k == "area") c.area = dv;
                        else c.extra[k] = dv;
                    }
                }
            }
            break;
        }
        case 'Q': {
            if (toks.size() < 5) throw std::runtime_error("Malformed BJT: " + line);
            c.type = ComponentType::BJT;
            // Qname nc nb ne [ns] model [area=...]
            c.node_names = {mapNode(toks[1]), mapNode(toks[2]), mapNode(toks[3])};
            size_t model_idx = 4;
            if (toks.size() >= 6 && toks[5].find('=') == std::string::npos &&
                ckt.models.find(toLower(toks[4])) == ckt.models.end() &&
                ckt.models.find(toLower(toks[5])) != ckt.models.end()) {
                model_idx = 5; // 4th node was substrate
            }
            c.model_name = toLower(toks[model_idx]);
            for (size_t i = model_idx + 1; i < toks.size(); ++i) {
                std::string k, v;
                if (splitKeyVal(toks[i], k, v)) {
                    double dv = 0.0;
                    if (parseSpiceNumber(v, params, dv)) {
                        if (k == "area") c.area = dv;
                        else c.extra[k] = dv;
                    }
                }
            }
            break;
        }
        case 'M': {
            if (toks.size() < 5) throw std::runtime_error("Malformed MOSFET: " + line);
            c.type = ComponentType::MOSFET;
            // Support both 3-terminal (nd ng ns model) and 4-terminal (nd ng ns nb model)
            size_t model_idx = 4;
            if (toks.size() >= 6 && toks[5].find('=') == std::string::npos) {
                // Standard SPICE 4-terminal MOSFET: Mname nd ng ns nb model ...
                c.node_names = {mapNode(toks[1]), mapNode(toks[2]), mapNode(toks[3]), mapNode(toks[4])};
                model_idx = 5;
            } else {
                // 3-terminal shorthand: bulk tied to source
                c.node_names = {mapNode(toks[1]), mapNode(toks[2]), mapNode(toks[3]), mapNode(toks[3])};
                model_idx = 4;
            }
            c.model_name = toLower(toks[model_idx]);
            for (size_t i = model_idx + 1; i < toks.size(); ++i) {
                std::string k, v;
                if (splitKeyVal(toks[i], k, v)) {
                    double dv = 0.0;
                    if (parseSpiceNumber(v, params, dv)) {
                        if (k == "w") c.w = dv;
                        else if (k == "l") c.l = dv;
                        else c.extra[k] = dv;
                    }
                }
            }
            break;
        }
        case 'S': {
            if (toks.size() < 5) throw std::runtime_error("Malformed switch (S): " + line);
            c.type = ComponentType::VSWITCH;
            c.node_names = {mapNode(toks[1]), mapNode(toks[2]), mapNode(toks[3]), mapNode(toks[4])};
            c.model_name = (toks.size() >= 6 && toks[5].find('=') == std::string::npos)
                               ? toLower(toks[5])
                               : "default_sw";
            break;
        }
        default:
            throw std::runtime_error("Unsupported element type '" + toks[0] + "'");
    }

    ckt.components.push_back(c);
}

void seedDefaultModels(Circuit& ckt) {
    {
        DeviceModel d;
        d.name = "default_d";
        d.kind = "D";
        d.params = {{"is", 1e-14}, {"n", 1.0}, {"rs", 0.0}, {"bv", 1e9}, {"ibv", 1e-3},
                    {"cjo", 0.0}, {"vj", 0.7}, {"m", 0.5}, {"tt", 0.0}};
        ckt.models[d.name] = d;
    }
    {
        DeviceModel sw;
        sw.name = "default_sw";
        sw.kind = "SW";
        sw.params = {{"ron", 0.05}, {"roff", 1e7}, {"vt", 2.5}, {"vh", 0.2}};
        ckt.models[sw.name] = sw;
    }
}

} // namespace

ParseResult parseNetlist(const std::string& netlist_text,
                         const std::unordered_map<std::string, double>& param_overrides) {
    ParseResult res;
    Circuit& ckt = res.circuit;
    seedDefaultModels(ckt);

    // 1. Split into logical lines handling '+' continuations
    std::vector<std::pair<int, std::string>> logical_lines;
    std::istringstream iss(netlist_text);
    std::string raw;
    int line_no = 0;
    bool got_title = false;

    while (std::getline(iss, raw)) {
        ++line_no;
        if (!raw.empty() && raw.back() == '\r') raw.pop_back();
        std::string trimmed = trim(raw);
        if (trimmed.empty()) continue;

        if (!got_title) {
            got_title = true;
            if (trimmed[0] == '*') {
                ckt.title = trim(trimmed.substr(1));
                continue;
            }
            // If first line doesn't look like a SPICE directive or element with >=3 tokens, treat as title
            auto first_toks = tokenizeLine(stripComment(trimmed));
            if (trimmed[0] != '.' && first_toks.size() < 3) {
                ckt.title = trimmed;
                continue;
            }
            // Otherwise also accept as title if it doesn't start with a valid element letter + digit/name
            // Standard SPICE rule: line 1 is title if it starts with '*' or isn't a directive/component.
            // Treat line 1 as title if it starts with '*'; otherwise parse it as netlist content.
            if (ckt.title.empty()) ckt.title = "PulseSPICE Circuit";
        }

        if (trimmed[0] == '*') continue;
        std::string cleaned = stripComment(trimmed);
        if (cleaned.empty()) continue;

        if (cleaned[0] == '+' && !logical_lines.empty()) {
            logical_lines.back().second += " " + trim(cleaned.substr(1));
        } else {
            logical_lines.push_back(std::make_pair(line_no, cleaned));
        }
    }

    if (ckt.title.empty()) ckt.title = "PulseSPICE Circuit";

    // 2. First pass: collect .param, .model, and .subckt definitions before instantiations.
    std::unordered_map<std::string, SubcktDef> subckts;
    std::vector<std::pair<int, std::string>> main_lines;

    try {
        bool in_subckt = false;
        SubcktDef current_sub;

        for (const auto& entry : logical_lines) {
            int ln = entry.first;
            const std::string& line = entry.second;
            auto toks = tokenizeLine(line);
            if (toks.empty()) continue;
            std::string cmd = toLower(toks[0]);

            if (in_subckt) {
                if (cmd == ".ends") {
                    subckts[toLower(current_sub.name)] = current_sub;
                    in_subckt = false;
                } else {
                    current_sub.body_lines.push_back(line);
                }
                continue;
            }

            if (cmd == ".subckt") {
                if (toks.size() < 3) {
                    throw std::runtime_error("Line " + std::to_string(ln) + ": malformed .subckt");
                }
                current_sub = SubcktDef();
                current_sub.name = toLower(toks[1]);
                for (size_t i = 2; i < toks.size(); ++i) {
                    if (toLower(toks[i]) == "params:") continue;
                    std::string k, v;
                    if (splitKeyVal(toks[i], k, v)) {
                        double dv = 0.0;
                        if (parseSpiceNumber(v, ckt.params, dv)) current_sub.default_params[k] = dv;
                    } else {
                        current_sub.ports.push_back(toLower(toks[i]));
                    }
                }
                in_subckt = true;
                continue;
            }

            if (cmd == ".param") {
                for (size_t i = 1; i < toks.size(); ++i) {
                    std::string k, v;
                    if (splitKeyVal(toks[i], k, v)) {
                        double dv = 0.0;
                        std::string err;
                        if (!parseSpiceNumber(v, ckt.params, dv, &err)) {
                            throw std::runtime_error("Line " + std::to_string(ln) + ": bad .param " + k + ": " + err);
                        }
                        if (ckt.params.find(k) == ckt.params.end()) ckt.param_order.push_back(k);
                        ckt.params[k] = dv;
                    }
                }
                continue;
            }

            if (cmd == ".model") {
                if (toks.size() < 3) {
                    throw std::runtime_error("Line " + std::to_string(ln) + ": malformed .model");
                }
                DeviceModel m;
                m.name = toLower(toks[1]);
                m.kind = toUpper(toks[2]);
                for (size_t i = 3; i < toks.size(); ++i) {
                    if (toks[i] == "(" || toks[i] == ")") continue;
                    std::string k, v;
                    if (splitKeyVal(toks[i], k, v)) {
                        double dv = 0.0;
                        if (parseSpiceNumber(v, ckt.params, dv)) {
                            m.params[k] = dv;
                        }
                    }
                }
                ckt.models[m.name] = m;
                continue;
            }

            if (cmd == ".end") break;
            main_lines.push_back(entry);
        }

        // Apply external parameter overrides (e.g. from interactive sliders or Python API)
        for (const auto& kv : param_overrides) {
            std::string k = toLower(kv.first);
            if (ckt.params.find(k) == ckt.params.end()) ckt.param_order.push_back(k);
            ckt.params[k] = kv.second;
        }

        // 3. Second pass: parse components and analysis commands
        std::unordered_map<std::string, std::string> empty_alias;
        for (const auto& entry : main_lines) {
            int ln = entry.first;
            const std::string& line = entry.second;
            auto toks = tokenizeLine(line);
            if (toks.empty()) continue;

            if (toks[0][0] == '.') {
                std::string cmd = toLower(toks[0]);
                if (cmd == ".op") {
                    ckt.op.enabled = true;
                } else if (cmd == ".dc") {
                    if (toks.size() < 5)
                        throw std::runtime_error("Line " + std::to_string(ln) + ": .dc requires SRC START STOP STEP");
                    ckt.dc.enabled = true;
                    ckt.dc.source_name = toLower(toks[1]);
                    parseSpiceNumber(toks[2], ckt.params, ckt.dc.start);
                    parseSpiceNumber(toks[3], ckt.params, ckt.dc.stop);
                    parseSpiceNumber(toks[4], ckt.params, ckt.dc.step);
                } else if (cmd == ".ac") {
                    if (toks.size() < 5)
                        throw std::runtime_error("Line " + std::to_string(ln) + ": .ac requires TYPE PTS FSTART FSTOP");
                    ckt.ac.enabled = true;
                    ckt.ac.sweep_type = toLower(toks[1]);
                    double pts = 20.0;
                    parseSpiceNumber(toks[2], ckt.params, pts);
                    ckt.ac.points = std::max(2, static_cast<int>(std::round(pts)));
                    parseSpiceNumber(toks[3], ckt.params, ckt.ac.fstart);
                    parseSpiceNumber(toks[4], ckt.params, ckt.ac.fstop);
                } else if (cmd == ".tran") {
                    if (toks.size() < 3)
                        throw std::runtime_error("Line " + std::to_string(ln) + ": .tran requires TSTEP TSTOP");
                    ckt.tran.enabled = true;
                    parseSpiceNumber(toks[1], ckt.params, ckt.tran.tstep);
                    parseSpiceNumber(toks[2], ckt.params, ckt.tran.tstop);
                    int pos = 0;
                    for (size_t i = 3; i < toks.size(); ++i) {
                        std::string lo = toLower(toks[i]);
                        if (lo == "uic") {
                            ckt.tran.uic = true;
                            continue;
                        }
                        std::string k, v;
                        if (splitKeyVal(toks[i], k, v)) {
                            std::string vlo = toLower(v);
                            if (k == "method") {
                                if (vlo == "be" || vlo == "euler") ckt.tran.method = IntegrationMethod::BACKWARD_EULER;
                                else if (vlo == "gear" || vlo == "gear2" || vlo == "bdf2") ckt.tran.method = IntegrationMethod::GEAR2;
                                else ckt.tran.method = IntegrationMethod::TRAPEZOIDAL;
                            } else if (k == "adaptive") {
                                ckt.tran.adaptive = (vlo != "0" && vlo != "false");
                            }
                            continue;
                        }
                        double dv = 0.0;
                        if (parseSpiceNumber(toks[i], ckt.params, dv)) {
                            if (pos == 0) ckt.tran.tstart = dv;
                            else if (pos == 1) ckt.tran.tmax = dv;
                            ++pos;
                        }
                    }
                } else if (cmd == ".four") {
                    if (toks.size() >= 3) {
                        ckt.four.enabled = true;
                        parseSpiceNumber(toks[1], ckt.params, ckt.four.freq);
                        std::string node = toLower(toks[2]);
                        // Accept V(out) or out
                        if (node.size() > 3 && node.rfind("v(", 0) == 0 && node.back() == ')') {
                            node = node.substr(2, node.size() - 3);
                        }
                        ckt.four.node_name = node;
                    }
                } else if (cmd == ".mc") {
                    ckt.mc.enabled = true;
                    for (size_t i = 1; i < toks.size(); ++i) {
                        std::string k, v;
                        if (splitKeyVal(toks[i], k, v)) {
                            if (k == "dist") {
                                ckt.mc.distribution = toLower(v);
                            } else {
                                double dv = 0.0;
                                if (parseSpiceNumber(v, ckt.params, dv)) {
                                    if (k == "runs") ckt.mc.runs = std::max(2, static_cast<int>(dv));
                                    else if (k == "seed") ckt.mc.seed = static_cast<unsigned int>(dv);
                                    else if (k == "threads") ckt.mc.threads = static_cast<int>(dv);
                                    else if (k == "rtol") ckt.mc.default_r_tol = dv;
                                    else if (k == "ctol") ckt.mc.default_c_tol = dv;
                                    else if (k == "ltol") ckt.mc.default_l_tol = dv;
                                }
                            }
                        } else {
                            double dv = 0.0;
                            if (parseSpiceNumber(toks[i], ckt.params, dv)) {
                                ckt.mc.runs = std::max(2, static_cast<int>(dv));
                            }
                        }
                    }
                } else if (cmd == ".ic") {
                    // Format: .ic V(n1)=5  (tokenized as "V", "(", "n1", ")", ... or "V(n1)=5")
                    size_t i = 1;
                    while (i < toks.size()) {
                        std::string k, v;
                        if (toLower(toks[i]) == "v" && i + 3 < toks.size() && toks[i + 1] == "(" &&
                            toks[i + 3].rfind(")=", 0) == 0) {
                            std::string nname = toLower(toks[i + 2]);
                            double val = 0.0;
                            if (parseSpiceNumber(toks[i + 3].substr(2), ckt.params, val)) {
                                ckt.initial_conditions[nname] = val;
                            }
                            i += 4;
                        } else if (toLower(toks[i]) == "v" && i + 4 < toks.size() && toks[i + 1] == "(" &&
                                   toks[i + 3] == ")") {
                            // handle V ( n1 )=5
                            std::string nname = toLower(toks[i + 2]);
                            std::string rest = toks[i + 4];
                            if (!rest.empty() && rest[0] == '=') rest = rest.substr(1);
                            double val = 0.0;
                            if (parseSpiceNumber(rest, ckt.params, val)) {
                                ckt.initial_conditions[nname] = val;
                            }
                            i += 5;
                        } else if (splitKeyVal(toks[i], k, v)) {
                            if (k.size() > 3 && k.rfind("v(", 0) == 0 && k.back() == ')') {
                                k = k.substr(2, k.size() - 3);
                            }
                            double val = 0.0;
                            if (parseSpiceNumber(v, ckt.params, val)) {
                                ckt.initial_conditions[k] = val;
                            }
                            ++i;
                        } else {
                            ++i;
                        }
                    }
                } else if (cmd == ".options" || cmd == ".option") {
                    for (size_t i = 1; i < toks.size(); ++i) {
                        std::string k, v;
                        if (splitKeyVal(toks[i], k, v)) {
                            double dv = 0.0;
                            if (parseSpiceNumber(v, ckt.params, dv)) {
                                if (k == "reltol") ckt.options.reltol = dv;
                                else if (k == "abstol") ckt.options.abstol = dv;
                                else if (k == "vntol") ckt.options.vntol = dv;
                                else if (k == "gmin") ckt.options.gmin = dv;
                                else if (k == "maxiter" || k == "itl1") ckt.options.max_nr_iter = static_cast<int>(dv);
                                else if (k == "temp") ckt.options.temp_c = dv;
                            }
                        }
                    }
                }
                // Ignore unsupported decorative directives like .plot, .print, .probe, .title
                continue;
            }

            try {
                parseComponentLine(line, "", empty_alias, ckt.params, subckts, ckt, 0);
            } catch (const std::exception& ex) {
                throw std::runtime_error("Line " + std::to_string(ln) + ": " + ex.what());
            }
        }

        ckt.finalizeIndices();

        if (ckt.components.empty()) {
            res.ok = false;
            res.error = "Netlist contains no circuit elements.";
            return res;
        }
        if (ckt.mna_size() <= 0) {
            res.ok = false;
            res.error = "Circuit has no non-ground nodes or branches.";
            return res;
        }

        // Validate cross-references
        for (const auto& c : ckt.components) {
            if ((c.type == ComponentType::CCCS || c.type == ComponentType::CCVS) && c.ref_idx1 < 0) {
                throw std::runtime_error("Component " + c.name + " references unknown source '" + c.ref_dev1 + "'");
            }
            if (c.type == ComponentType::MUTUAL_K) {
                if (c.ref_idx1 < 0 || c.ref_idx2 < 0 ||
                    ckt.components[c.ref_idx1].type != ComponentType::INDUCTOR ||
                    ckt.components[c.ref_idx2].type != ComponentType::INDUCTOR) {
                    throw std::runtime_error("Mutual coupling " + c.name + " must reference two inductors");
                }
            }
        }

        res.ok = true;
    } catch (const std::exception& ex) {
        res.ok = false;
        res.error = ex.what();
    }

    return res;
}

} // namespace pulsespice
