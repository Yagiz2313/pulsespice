#include "pulsespice/fft.hpp"

#include <algorithm>
#include <cmath>
#include <complex>

namespace pulsespice {

namespace {

void fftRadix2(std::vector<std::complex<double>>& a) {
    const size_t n = a.size();
    if (n <= 1) return;

    // Bit-reversal permutation
    for (size_t i = 1, j = 0; i < n; ++i) {
        size_t bit = n >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) std::swap(a[i], a[j]);
    }

    // Iterative Cooley-Tukey butterflies
    for (size_t len = 2; len <= n; len <<= 1) {
        double ang = -kTwoPi / static_cast<double>(len);
        std::complex<double> wlen(std::cos(ang), std::sin(ang));
        for (size_t i = 0; i < n; i += len) {
            std::complex<double> w(1.0, 0.0);
            for (size_t j = 0; j < len / 2; ++j) {
                std::complex<double> u = a[i + j];
                std::complex<double> v = a[i + j + len / 2] * w;
                a[i + j] = u + v;
                a[i + j + len / 2] = u - v;
                w *= wlen;
            }
        }
    }
}

} // namespace

FftResult computeTransientFFT(const std::vector<double>& time,
                              const std::vector<double>& signal,
                              const std::string& signal_name,
                              double forced_fundamental_hz,
                              int requested_fft_size) {
    FftResult res;
    res.signal_name = signal_name;

    if (time.size() < 16 || time.size() != signal.size()) return res;

    // Use steady-state window: skip initial 20% only if we have plenty of points, else use all
    double t0 = time.front();
    double t1 = time.back();
    double span = t1 - t0;
    if (span <= 0.0) return res;

    // Pick power-of-2 FFT size
    int N = 1024;
    if (requested_fft_size >= 64) {
        N = 64;
        while (N < requested_fft_size && N < 16384) N <<= 1;
    } else {
        size_t target = std::min<size_t>(4096, std::max<size_t>(512, time.size()));
        N = 512;
        while (static_cast<size_t>(N) < target && N < 4096) N <<= 1;
    }

    // Uniform linear resampling across [t0, t1]
    std::vector<double> uniform(N, 0.0);
    double dt = span / static_cast<double>(N);
    double fs = 1.0 / dt;
    size_t idx = 0;
    double dc_mean = 0.0;
    for (int k = 0; k < N; ++k) {
        double tk = t0 + k * dt;
        while (idx + 1 < time.size() && time[idx + 1] < tk) ++idx;
        if (idx + 1 < time.size()) {
            double denom = time[idx + 1] - time[idx];
            double alpha = (denom > 0.0) ? ((tk - time[idx]) / denom) : 0.0;
            alpha = std::max(0.0, std::min(1.0, alpha));
            uniform[k] = signal[idx] + alpha * (signal[idx + 1] - signal[idx]);
        } else {
            uniform[k] = signal.back();
        }
        dc_mean += uniform[k];
    }
    dc_mean /= static_cast<double>(N);

    // Apply Hann window (coherent gain = 0.5) on AC-coupled signal for clean spectral estimation
    std::vector<std::complex<double>> buf(N);
    double win_sum = 0.0;
    for (int k = 0; k < N; ++k) {
        double w = 0.5 * (1.0 - std::cos(kTwoPi * k / static_cast<double>(N)));
        win_sum += w;
        buf[k] = std::complex<double>((uniform[k] - dc_mean) * w, 0.0);
    }

    fftRadix2(buf);

    int half = N / 2;
    res.valid = true;
    res.sample_rate_hz = fs;
    res.fft_size = N;
    res.frequencies.resize(half);
    res.mag_v.resize(half);
    res.mag_dbv.resize(half);

    double scale = 2.0 / win_sum; // single-sided peak amplitude correction
    int fund_bin = 1;
    double best_mag = -1.0;

    for (int k = 0; k < half; ++k) {
        res.frequencies[k] = k * fs / static_cast<double>(N);
        double mag = std::abs(buf[k]) * scale;
        if (k == 0) mag = std::fabs(dc_mean);
        res.mag_v[k] = mag;
        res.mag_dbv[k] = 20.0 * std::log10(std::max(mag, 1e-12));
        if (k >= 1 && mag > best_mag) {
            best_mag = mag;
            fund_bin = k;
        }
    }

    if (forced_fundamental_hz > 0.0) {
        int b = static_cast<int>(std::round(forced_fundamental_hz * N / fs));
        if (b >= 1 && b < half) {
            // Search small neighborhood (+/- 2 bins) around forced frequency
            int lo = std::max(1, b - 2);
            int hi = std::min(half - 1, b + 2);
            best_mag = -1.0;
            for (int k = lo; k <= hi; ++k) {
                if (res.mag_v[k] > best_mag) {
                    best_mag = res.mag_v[k];
                    fund_bin = k;
                }
            }
        }
    }

    // Parabolic interpolation around fundamental bin for sub-bin frequency accuracy
    double interp_bin = static_cast<double>(fund_bin);
    if (fund_bin > 1 && fund_bin + 1 < half) {
        double y0 = res.mag_v[fund_bin - 1];
        double y1 = res.mag_v[fund_bin];
        double y2 = res.mag_v[fund_bin + 1];
        double denom = (y0 - 2.0 * y1 + y2);
        if (std::fabs(denom) > 1e-18) {
            double delta = 0.5 * (y0 - y2) / denom;
            if (std::fabs(delta) < 1.0) interp_bin += delta;
        }
    }

    res.fundamental_hz = interp_bin * fs / static_cast<double>(N);

    // Integrate power across +/-2 Hann main-lobe bins around each harmonic
    auto bandPower = [&](int center_bin, std::vector<char>& used_mask) -> double {
        double pwr = 0.0;
        int lo = std::max(1, center_bin - 2);
        int hi = std::min(half - 1, center_bin + 2);
        for (int b = lo; b <= hi; ++b) {
            // Convert amplitude back to raw windowed power (Hann ENBW = 1.5 bins)
            double a = res.mag_v[b];
            pwr += a * a;
            if (b < static_cast<int>(used_mask.size())) used_mask[b] = 1;
        }
        return pwr / 1.5; // compensate Hann equivalent noise bandwidth
    };

    std::vector<char> used_bins(half, 0);
    used_bins[0] = 1; // DC
    double fund_pwr = bandPower(fund_bin, used_bins);
    res.fundamental_vpeak = std::sqrt(std::max(fund_pwr, 0.0));
    res.harmonics_dbv.push_back(std::make_pair(1, 20.0 * std::log10(std::max(res.fundamental_vpeak, 1e-12))));

    double harm_pwr = 0.0;
    for (int h = 2; h <= 10; ++h) {
        int hbin = static_cast<int>(std::round(interp_bin * h));
        if (hbin >= half - 2) break;
        double hp = bandPower(hbin, used_bins);
        harm_pwr += hp;
        res.harmonics_dbv.push_back(std::make_pair(h, 20.0 * std::log10(std::max(std::sqrt(hp), 1e-12))));
    }

    double noise_pwr = 0.0;
    for (int b = 1; b < half; ++b) {
        if (!used_bins[b]) {
            noise_pwr += (res.mag_v[b] * res.mag_v[b]) / 1.5;
        }
    }

    if (fund_pwr > 1e-24) {
        double thd_ratio = std::sqrt(harm_pwr / fund_pwr);
        res.thd_pct = thd_ratio * 100.0;
        res.thd_db = 20.0 * std::log10(std::max(thd_ratio, 1e-12));
        res.snr_db = 10.0 * std::log10(fund_pwr / std::max(noise_pwr, 1e-24));
        res.sinad_db = 10.0 * std::log10(fund_pwr / std::max(noise_pwr + harm_pwr, 1e-24));
        res.enob = (res.sinad_db - 1.76) / 6.02;
    }

    return res;
}

} // namespace pulsespice
