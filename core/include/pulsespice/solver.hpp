#pragma once

#include "pulsespice/types.hpp"
#include <vector>

namespace pulsespice {

// Runs all enabled analyses (.op, .dc, .ac, .tran + .four) on the parsed circuit
FullSimulationResult runCircuitAnalyses(const Circuit& ckt);

// Individual analysis entry points
OpResult solveOperatingPoint(const Circuit& ckt, std::vector<double>* raw_solution_out = nullptr);
DcResult solveDcSweep(const Circuit& ckt);
AcResult solveAcAnalysis(const Circuit& ckt);
TranResult solveTransient(const Circuit& ckt);

} // namespace pulsespice
