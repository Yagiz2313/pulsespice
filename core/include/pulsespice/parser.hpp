#pragma once

#include "pulsespice/types.hpp"
#include <string>

namespace pulsespice {

struct ParseResult {
    bool ok = false;
    std::string error;
    Circuit circuit;
};

// Parses a SPICE3 / LTspice-compatible netlist string into a flattened Circuit
ParseResult parseNetlist(const std::string& netlist_text,
                         const std::unordered_map<std::string, double>& param_overrides = {});

} // namespace pulsespice
