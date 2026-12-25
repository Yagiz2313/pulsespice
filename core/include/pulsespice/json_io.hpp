#pragma once

#include "pulsespice/linalg.hpp"
#include "pulsespice/montecarlo.hpp"
#include "pulsespice/types.hpp"

#include <string>
#include <vector>

namespace pulsespice {

std::string jsonEscape(const std::string& s);
std::string serializeCircuitTopology(const Circuit& ckt);
std::string serializeFullResult(const Circuit& ckt, const FullSimulationResult& res);
std::string serializeMcResult(const Circuit& ckt, const McResult& res);
std::string serializeBenchmarkResult(const std::vector<BenchmarkPoint>& pts);
std::string serializeTranCsv(const TranResult& res);
std::string serializeAcCsv(const AcResult& res);
std::string serializeDcCsv(const DcResult& res);

} // namespace pulsespice
