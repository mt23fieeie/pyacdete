"""Loudspeaker frequency response, harmonic distortion, delay, and SPL measurements."""
import csv
from pathlib import Path
import warnings

import matplotlib.pyplot as plt
import numpy as np
from scipy import signal

"""GCC-PHAT delay for a synchronized loopback and microphone pair."""

import math
from numbers import Real

import numpy as np
from scipy.fft import fftshift, irfft, rfft
from scipy.signal import correlation_lags


def _center_channel(samples, name):
    a = np.asarray(samples)
    if a.ndim != 1 or a.size < 2 or a.dtype.kind not in "iuf":
        raise ValueError(f"{name} must be a real 1-D signal with at least two samples.")
    a = a.astype(np.float64, copy=False)
    if not np.isfinite(a).all() or a.min() == a.max():
        raise ValueError(f"{name} must contain finite, varying samples.")
    with np.errstate(over="ignore", invalid="ignore"):
        a = a - a.mean()
    if not np.isfinite(a).all():
        raise ValueError(f"Rescale {name} before centering.")
    return a


def gcc_phat_delay(x, y, fs, *, return_correlation=False):
    """Estimate the delay of microphone y relative to loopback x in samples and seconds.

    Positive lag means y arrives later. Equal signed peaks use the smallest lag.
    Set return_correlation=True to include lags_samples and the PHAT curve.
    """
    if isinstance(fs, bool) or not isinstance(fs, Real):
        raise ValueError("fs must be a positive finite sampling rate in Hz.")
    try:
        fs = float(fs)
    except OverflowError as exc:
        raise ValueError("fs is too large.") from exc
    if not math.isfinite(fs) or fs <= 0:
        raise ValueError("fs must be a positive finite sampling rate in Hz.")
    if not isinstance(return_correlation, (bool, np.bool_)):
        raise ValueError("return_correlation must be a boolean.")

    x = _center_channel(x, "x")
    y = _center_channel(y, "y")
    if x.size != y.size:
        raise ValueError("x and y must have the same length.")

    n_fft = 2 * x.size - 1
    X = rfft(x, n=n_fft)
    Y = rfft(y, n=n_fft)
    with np.errstate(over="ignore", invalid="ignore"):
        G = Y * np.conj(X)
        magnitude = np.abs(G)
    if not np.isfinite(magnitude).all() or not magnitude.any():
        raise ValueError("Unusable cross-spectrum. Check the sample scale.")

    G_phat = G / np.maximum(magnitude, 1e-12)
    correlation = fftshift(irfft(G_phat, n=n_fft))
    if not np.isfinite(correlation).all() or np.ptp(correlation) == 0:
        raise ValueError("No resolvable GCC-PHAT peak.")

    lags = correlation_lags(y.size, x.size, mode="full")
    delay = int(lags[np.argmax(correlation)])
    seconds = delay / fs
    if not math.isfinite(seconds):
        raise ValueError("Delay in seconds is outside the floating-point range.")
    result = {"delay_samples": delay, "delay_seconds": seconds}
    if return_correlation:
        result.update(lags_samples=lags, correlation=correlation)
    return result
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
r"""Unweighted equivalent continuous sound pressure level from mono recordings.
单声道（mono）：每段录音只有一个音频通道。在本项目里：一个测量麦克风录到的波形。
未加权（unweighted）：计算时，各频率按录到的幅度计入。
等效连续声压级（\(L_{\mathrm{eq}}\)）：用一个恒定的声压级概括整段录音。
"""

from math import inf, log10

import numpy as np


def _rms(samples):
    x = np.asarray(samples, dtype=np.float64)
    if x.ndim != 1 or x.size == 0:
        raise ValueError("Expected a nonempty mono recording.")
    return float(np.sqrt(np.mean(x**2)))


def _amplitude_db(ratio):
    return -inf if ratio == 0 else 20 * log10(ratio)


def spl_leq(mic_samples, fs, *, calibration=None):
    """Measure a selected mono recording segment using Miyara's Eq. (7.7).

    Pass finite one-dimensional samples and the test sampling rate fs in Hz.
    For absolute SPL, pass calibration as (cal_samples, level_db_spl) from the same microphone chain.

    Returns duration_s, rms, and leq_db_spl.
    leq_db_spl is None when calibration is omitted.
    """
    test_rms = _rms(mic_samples)
    leq_db_spl = None
    if calibration is not None:
        cal_samples, level_db_spl = calibration
        cal_rms = _rms(cal_samples)
        if cal_rms <= 0 or not np.isfinite(cal_rms):
            raise ValueError("Calibration signal is invalid.")

        leq_db_spl = float(level_db_spl + _amplitude_db(test_rms / cal_rms))

    return {
        "duration_s": float(len(mic_samples) / fs),
        "rms": test_rms,
        "leq_db_spl": leq_db_spl,
    }

__all__ = ["h1_response", "single_tone_thd", "single_tone_thd_goertzel", "cross_correlation_delay", "gcc_phat_delay", "spl_leq"]


def h1_response(x, y, fs, *, mode="both", threshold=0.9,
                nperseg=None, save_path="response.csv"):
    """Estimate H1 magnitude/phase from synchronized reference x and output y.

    mode: "magnitude", "phase", or "both".
    threshold: minimum magnitude-squared coherence for displayed/exported data.
    nperseg: Welch segment length; None chooses a starting value automatically.
    save_path: CSV path, or None to skip saving.

    Uses the original magnitude_response_principle_1.py and
    phase_response_principle_1.py calculation steps, with user-supplied x/y.
    Returns frequency_hz, coherence, valid, nperseg, and the selected
    magnitude_db/phase_deg arrays in a dictionary. Rejected values are NaN
    in arrays, blank in CSV, and gaps in plots. Close the plot to return.
    Magnitude is transfer gain, not dB SPL. Phase retains measurement delay.
    """
    if mode not in ("magnitude", "phase", "both"):
        raise ValueError('mode must be "magnitude", "phase", or "both"')
    if isinstance(fs, (bool, np.bool_)) or not np.isscalar(fs) or not np.isreal(fs) or not np.isfinite(fs) or fs <= 0:
        raise ValueError("fs must be a positive finite sampling frequency")
    if not np.isscalar(threshold) or not np.isreal(threshold) or not np.isfinite(threshold) or not 0 <= threshold <= 1:
        raise ValueError("threshold must be between 0 and 1")
    x, y = np.asarray(x), np.asarray(y)
    if x.ndim != 1 or y.ndim != 1 or x.size != y.size or x.size == 0:
        raise ValueError("x and y must be nonempty, equal-length 1D signals")
    if x.dtype.kind not in "iuf" or y.dtype.kind not in "iuf":
        raise ValueError("x and y must contain real numeric samples")
    x, y = x.astype(float), y.astype(float)
    if not np.all(np.isfinite(x)) or not np.all(np.isfinite(y)):
        raise ValueError("x and y must contain only finite samples")

    # Target <=0.5 seconds, keeping >=8 complete, half-overlapped segments.
    if nperseg is None:
        limit = min(fs / 2, 2 * len(x) / 9)
        if limit < 4:
            raise ValueError("too little data for automatic Welch settings")
        nperseg = 2 ** int(np.floor(np.log2(limit)))
    if isinstance(nperseg, (bool, np.bool_)) or not isinstance(nperseg, (int, np.integer)) or nperseg < 4:
        raise ValueError("nperseg must be an integer >= 4, or None")
    noverlap = nperseg // 2
    if len(x) < nperseg + (nperseg - noverlap):
        raise ValueError("at least two complete Welch segments are required")
    segments = 1 + (len(x) - nperseg) // (nperseg - noverlap)
    if segments < 8:
        warnings.warn("Fewer than 8 Welch segments; coherence may be optimistic.", stacklevel=2)
    settings = dict(fs=float(fs), window="hann", nperseg=nperseg,
                    noverlap=noverlap, nfft=nperseg, detrend="constant")

    # Original demo core; x is the demo's input u.
    # SciPy csd(x, y) uses conj(X)*Y: delayed output has negative phase slope.
    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        f, Suu = signal.welch(x, **settings)
        _, Syu = signal.csd(x, y, **settings)
    if not np.all(np.isfinite(Suu)) or not np.all(np.isfinite(Syu)):
        raise ValueError("spectral estimates overflowed; check sample units")
    if Suu.max() <= 0:
        raise ValueError("x has no usable reference energy after detrending")
    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        H1 = Syu / Suu
    if not np.all(np.isfinite(H1)):
        raise ValueError("H1 is undefined; check for zero reference PSD or numerical overflow")

    # Original demo magnitude, phase, coherence, and masking order.
    magnitude = np.abs(H1)
    magnitude_db = 20 * np.log10(np.maximum(magnitude, 1e-12))
    phi_wrapped = np.angle(H1)
    phi = np.unwrap(phi_wrapped)
    phase_deg = np.degrees(phi)
    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        _, C = signal.coherence(x, y, **settings)
    valid = C >= threshold
    result = dict(frequency_hz=f, coherence=C, valid=valid, nperseg=int(nperseg))
    curves = {}
    if mode in ("magnitude", "both"):
        result["magnitude_db"] = np.where(valid, magnitude_db, np.nan)
        curves["magnitude_db"] = "Magnitude (dB re transfer gain 1)"
    if mode in ("phase", "both"):
        result["phase_deg"] = np.where(valid, phase_deg, np.nan)
        curves["phase_deg"] = "Unwrapped phase (degree)"
    if not np.any(valid):
        warnings.warn("No accepted response bins; inspect coherence and input data.", stacklevel=2)

    if save_path is not None:
        columns = ["frequency_hz", "coherence", *curves]
        with Path(save_path).open("w", newline="", encoding="utf-8") as stream:
            writer = csv.writer(stream)
            writer.writerow(columns)
            writer.writerows([float(v) if np.isfinite(v) else "" for v in row]
                             for row in zip(*(result[key] for key in columns)))

    fig, axes = plt.subplots(1 + len(curves), 1, sharex=True,
                              figsize=(10, 3 * (1 + len(curves))))
    axes[0].plot(f, C)
    axes[0].axhline(threshold, color="red", linestyle="--", label=f"Threshold = {threshold}")
    axes[0].set(ylabel="Coherence C", ylim=(0, 1.05), title="H1 response")
    axes[0].legend()
    for ax, (key, label) in zip(axes[1:], curves.items()):
        ax.plot(f, result[key])
        ax.set_ylabel(label)
    for ax in axes:
        ax.grid(True)
    axes[-1].set(xlabel="Frequency (Hz)", xlim=(0, float(fs) / 2))
    fig.tight_layout()
    plt.show()
    return result


def single_tone_thd(mic_samples, fs, f0, max_order=3):
    """Estimate THD and harmonic peak amplitudes from a steady recording.

    The recording must span a whole number of test-tone cycles. Compare
    THD through max_order and 3 * max_order, and warn if the second
    estimate is more than 10 percent higher.

    Return thd_percent and amplitude_peak, ordered from the fundamental
    through the highest harmonic used.
    """
    samples = np.asarray(mic_samples, dtype=float)
    sample_count = len(samples)
    fundamental_bin = round(f0 / fs * sample_count)
    max_order = int(max_order)
    extended_order = 3 * max_order
    harmonic_bins = fundamental_bin * np.arange(1, extended_order + 1)
    spectrum = np.fft.rfft(samples)
    peak_amplitudes = (2 / sample_count) * np.abs(spectrum[harmonic_bins])

    # Discard floating-point residue before comparing the two estimates.
    roundoff = 8 * np.finfo(float).eps * peak_amplitudes.max()
    peak_amplitudes[peak_amplitudes <= roundoff] = 0.0

    relative_amplitudes = peak_amplitudes[1:] / peak_amplitudes[0]
    thd_base = float(100 * np.linalg.norm(relative_amplitudes[:max_order - 1]))
    thd_extended = float(100 * np.linalg.norm(relative_amplitudes))
    small, big = sorted((thd_base, thd_extended))
    if big > 1.10 * small:
        warnings.warn(
            f"Higher-order harmonics increase THD from {thd_base:.6g}% to "
            f"{thd_extended:.6g}% and may indicate stronger nonlinear behavior "
            f"under these measurement conditions. Using orders 2 through {extended_order}.",
            RuntimeWarning,
            stacklevel=2,
        )
        return dict(thd_percent=thd_extended, amplitude_peak=peak_amplitudes)
    return dict(thd_percent=thd_base, amplitude_peak=peak_amplitudes[:max_order])


def cross_correlation_delay(x, y, fs, *, return_correlation=False):
    """Estimate the delay of a microphone recording relative to a loopback.

    Supply synchronized, equal-length mono signals and a common positive fs
    in Hz. A positive delay means y arrives after x. With return_correlation,
    also return the full lag axis in samples and the cross-correlation.
    """
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    x = x - x.mean()
    y = y - y.mean()

    correlation = signal.correlate(y, x, mode="full", method="auto")
    lags_samples = signal.correlation_lags(len(y), len(x), mode="full")
    delay_samples = int(lags_samples[np.argmax(correlation)])

    result = dict(delay_samples=delay_samples, delay_seconds=delay_samples / float(fs))
    if return_correlation:
        result.update(lags_samples=lags_samples, correlation=correlation)
    return result
