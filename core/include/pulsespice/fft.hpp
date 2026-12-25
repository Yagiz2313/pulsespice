#pragma once

#include "pulsespice/types.hpp"
#include <string>
#include <vector>

namespace pulsespice {

// Computes uniform-grid resampled Radix-2 Cooley-Tukey FFT with Hann windowing
// and extracts Fundamental, Harmonics, THD %, SNR, SINAD, and ENOB.
FftResult computeTransientFFT(const std::vector<double>& time,
                              const std::vector<double>& signal,
                              const std::string& signal_name,
                              double forced_fundamental_hz = 0.0,
                              int requested_fft_size = 0);

} // namespace pulsespice
