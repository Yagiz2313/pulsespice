#pragma once

#include "pulsespice/types.hpp"
#include <string>
#include <vector>

namespace pulsespice {

struct McHistogramBin {
    double lo = 0.0;
    double hi = 0.0;
    int count = 0;
};

struct McMetricStats {
    std::string name;
    std::string unit;
    double nominal = 0.0;
    double mean = 0.0;
    double stddev = 0.0;
    double min_val = 0.0;
    double max_val = 0.0;
    double p5 = 0.0;
    double p95 = 0.0;
    std::vector<double> samples;
    std::vector<McHistogramBin> histogram;
};

struct McEnvelope {
    std::vector<double> x; // frequency (AC) or resampled time (TRAN)
    std::vector<double> nominal;
    std::vector<double> mean;
    std::vector<double> minus1sigma;
    std::vector<double> plus1sigma;
    std::vector<double> min_band;
    std::vector<double> max_band;
    std::vector<std::vector<double>> ghost_traces; // subset of individual runs for UI plotting
};

struct McResult {
    bool ok = false;
    std::string error;
    std::string mode; // "ac", "tran", "op"
    std::string target_node;
    int runs_requested = 0;
    int runs_succeeded = 0;
    int threads_used = 1;
    double elapsed_ms = 0.0;
    McEnvelope envelope;
    std::vector<McMetricStats> metrics;
};

// Runs multi-threaded Monte Carlo tolerance simulation across CPU cores
McResult runMonteCarlo(const Circuit& base_ckt,
                       const std::string& target_node = "",
                       const std::string& mode_override = "");

} // namespace pulsespice
