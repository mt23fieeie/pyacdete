"""Single-tone THD from the backward recurrence published by Goertzel in 1958."""

import math
from numbers import Integral, Real

import numpy as np


def _goertzel_1958(samples, theta):
    """Return the cosine and sine sums for one angle, in radians per sample."""
    cosine = math.cos(theta)
    sine = math.sin(theta)
    coefficient = 2.0 * cosine
    u_next = u_after_next = 0.0

    for sample in samples[:0:-1]:
        u = float(sample) + coefficient * u_next - u_after_next
        u_after_next, u_next = u_next, u

    cosine_sum = float(samples[0]) + u_next * cosine - u_after_next
    sine_sum = u_next * sine
    return cosine_sum, sine_sum


def single_tone_thd_goertzel(mic_samples, fs, f0, max_order=3):
    """Measure THD in percent for one coherent, steady, real microphone segment.

    fs and f0 are in Hz. max_order is the highest included harmonic, with
    the fundamental counted as order 1. All requested frequencies must be
    strictly below Nyquist. The record must span a whole number of periods.
    Return thd_percent and amplitude_peak, a vector from H1 through Hmax_order.
    Raise ValueError for invalid inputs or a numerically unresolved fundamental.
    """
    samples = np.asarray(mic_samples)
    if samples.ndim != 1 or not samples.size or samples.dtype.kind not in "iuf":
        raise ValueError("mic_samples must be a nonempty 1-D array of real numbers.")
    samples = np.asarray(samples, dtype=np.float64)
    if not np.isfinite(samples).all():
        raise ValueError("mic_samples must be finite.")
    for name, value in (("fs", fs), ("f0", f0)):
        if isinstance(value, bool) or not isinstance(value, Real) or not math.isfinite(value) or value <= 0:
            raise ValueError(f"{name} must be a positive finite frequency in Hz.")
    if isinstance(max_order, bool) or not isinstance(max_order, Integral) or max_order < 2:
        raise ValueError("max_order must be an integer of at least 2.")
    max_order = int(max_order)
    fs, f0 = float(fs), float(f0)
    if f0 >= fs / 2:
        raise ValueError("The fundamental must be strictly below Nyquist (fs / 2).")

    sample_count = samples.size
    cycles = (f0 / fs) * sample_count
    fundamental_bin = round(cycles)
    eps = np.finfo(np.float64).eps
    if fundamental_bin < 1 or abs(cycles - fundamental_bin) > 32 * eps * max(1.0, cycles):
        raise ValueError("Choose a segment with a whole number of fundamental cycles.")
    if 2 * max_order * fundamental_bin >= sample_count:
        raise ValueError("Every requested harmonic must lie strictly below Nyquist (fs / 2).")

    # A common scale keeps the recurrence usable for very small or large sample units.
    scale = float(np.max(np.abs(samples)))
    if scale == 0.0:
        raise ValueError("THD is undefined for a silent recording.")
    normalized = samples / scale
    peaks = np.empty(max_order, dtype=np.float64)
    for order in range(1, max_order + 1):
        theta = 2 * math.pi * (order * fundamental_bin) / sample_count
        cosine_sum, sine_sum = _goertzel_1958(normalized, theta)
        coefficient = complex(cosine_sum, -sine_sum)
        peaks[order - 1] = 2 * abs(coefficient) / sample_count

    if peaks[0] <= 16 * eps * sample_count:
        raise ValueError("The fundamental is zero or too small to resolve in this recording.")
    return {
        "thd_percent": float(100 * np.linalg.norm(peaks[1:] / peaks[0])),
        "amplitude_peak": peaks * scale,
    }
