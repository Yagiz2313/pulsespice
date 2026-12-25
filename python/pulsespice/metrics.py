"""NumPy-accelerated EE signal & network measurements."""

from __future__ import annotations
from typing import Dict, Optional, Sequence
import numpy as np


def rms(time: Sequence[float], values: Sequence[float]) -> float:
    t = np.asarray(time, dtype=np.float64)
    y = np.asarray(values, dtype=np.float64)
    if len(t) < 2 or t[-1] <= t[0]:
        return float(np.sqrt(np.mean(y ** 2))) if len(y) else 0.0
    integral = np.trapezoid(y ** 2, t) if hasattr(np, "trapezoid") else np.trapz(y ** 2, t)
    return float(np.sqrt(max(0.0, integral / (t[-1] - t[0]))))


def mean_value(time: Sequence[float], values: Sequence[float], tail_frac: float = 1.0) -> float:
    t = np.asarray(time, dtype=np.float64)
    y = np.asarray(values, dtype=np.float64)
    if len(t) < 2:
        return float(y[-1]) if len(y) else 0.0
    if 0.0 < tail_frac < 1.0:
        t_cut = t[0] + (1.0 - tail_frac) * (t[-1] - t[0])
        mask = t >= t_cut
        if np.sum(mask) >= 2:
            t, y = t[mask], y[mask]
    integral = np.trapezoid(y, t) if hasattr(np, "trapezoid") else np.trapz(y, t)
    return float(integral / max(1e-18, t[-1] - t[0]))


def ripple_vpp(time: Sequence[float], values: Sequence[float], tail_frac: float = 0.3) -> float:
    t = np.asarray(time, dtype=np.float64)
    y = np.asarray(values, dtype=np.float64)
    if len(y) < 2:
        return 0.0
    t_cut = t[0] + (1.0 - tail_frac) * (t[-1] - t[0])
    seg = y[t >= t_cut]
    if len(seg) < 2:
        seg = y
    return float(np.max(seg) - np.min(seg))


def rise_time_10_90(time: Sequence[float], values: Sequence[float]) -> Optional[float]:
    t = np.asarray(time, dtype=np.float64)
    y = np.asarray(values, dtype=np.float64)
    if len(t) < 4:
        return None
    y_lo = y[0]
    y_hi = float(np.max(y))
    span = y_hi - y_lo
    if span <= 1e-9:
        return None
    v10 = y_lo + 0.1 * span
    v90 = y_lo + 0.9 * span

    def first_cross(level: float) -> Optional[float]:
        for i in range(1, len(y)):
            if y[i - 1] < level <= y[i]:
                alpha = (level - y[i - 1]) / max(1e-18, y[i] - y[i - 1])
                return float(t[i - 1] + alpha * (t[i] - t[i - 1]))
        return None

    t10 = first_cross(v10)
    t90 = first_cross(v90)
    if t10 is None or t90 is None or t90 <= t10:
        return None
    return t90 - t10


def overshoot_pct(values: Sequence[float], steady_ref: Optional[float] = None) -> float:
    y = np.asarray(values, dtype=np.float64)
    if len(y) < 4:
        return 0.0
    final_val = steady_ref if steady_ref is not None else float(np.mean(y[int(0.85 * len(y)):]))
    base = float(y[0])
    step = final_val - base
    if abs(step) <= 1e-9:
        return 0.0
    peak = float(np.max(y)) if step > 0 else float(np.min(y))
    over = (peak - final_val) / step * 100.0
    return float(max(0.0, over))


def cutoff_3db_hz(frequencies: Sequence[float], mag_db: Sequence[float]) -> Optional[float]:
    f = np.asarray(frequencies, dtype=np.float64)
    db = np.asarray(mag_db, dtype=np.float64)
    if len(f) < 2:
        return None
    ref = db[0]
    target = ref - 3.0103
    for i in range(1, len(db)):
        if db[i] <= target < db[i - 1]:
            alpha = (db[i - 1] - target) / max(1e-12, db[i - 1] - db[i])
            return float(f[i - 1] * (f[i] / f[i - 1]) ** alpha)
    # Try high-pass crossing
    ref = db[-1]
    target = ref - 3.0103
    for i in range(len(db) - 1, 0, -1):
        if db[i - 1] <= target < db[i]:
            alpha = (db[i] - target) / max(1e-12, db[i] - db[i - 1])
            return float(f[i] * (f[i - 1] / f[i]) ** alpha)
    return None


def summarize_transient(time: Sequence[float], values: Sequence[float]) -> Dict[str, Optional[float]]:
    y = np.asarray(values, dtype=np.float64)
    if len(y) == 0:
        return {}
    return {
        "min_v": float(np.min(y)),
        "max_v": float(np.max(y)),
        "vpp": float(np.max(y) - np.min(y)),
        "mean_v": mean_value(time, values),
        "rms_v": rms(time, values),
        "steady_mean_v": mean_value(time, values, tail_frac=0.3),
        "steady_ripple_vpp": ripple_vpp(time, values, tail_frac=0.3),
        "rise_time_s": rise_time_10_90(time, values),
        "overshoot_pct": overshoot_pct(values),
    }


def summarize_ac(frequencies: Sequence[float], mag_db: Sequence[float],
                 phase_deg: Sequence[float]) -> Dict[str, Optional[float]]:
    f = np.asarray(frequencies, dtype=np.float64)
    db = np.asarray(mag_db, dtype=np.float64)
    ph = np.asarray(phase_deg, dtype=np.float64)
    if len(f) == 0:
        return {}
    pk_idx = int(np.argmax(db))
    fc = cutoff_3db_hz(f, db)
    # Unity gain frequency (0 dB crossing) & phase margin
    ugf = None
    pm = None
    for i in range(1, len(db)):
        if (db[i - 1] >= 0.0 > db[i]) or (db[i - 1] <= 0.0 < db[i]):
            alpha = (0.0 - db[i - 1]) / (db[i] - db[i - 1])
            ugf = float(f[i - 1] * (f[i] / f[i - 1]) ** alpha)
            ph_ugf = float(ph[i - 1] + alpha * (ph[i] - ph[i - 1]))
            pm = 180.0 + ph_ugf
            break
    return {
        "dc_gain_db": float(db[0]),
        "peak_db": float(db[pk_idx]),
        "peak_freq_hz": float(f[pk_idx]),
        "cutoff_3db_hz": fc,
        "unity_gain_hz": ugf,
        "phase_margin_deg": pm,
    }
