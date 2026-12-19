"""Synchronized swept-sine excitation and fundamental frequency response."""

import csv
import math
from numbers import Real
from pathlib import Path

import numpy as np
from scipy.fft import irfft, next_fast_len, rfft, rfftfreq


def _sss_scalar(value, name):
    if isinstance(value, bool) or not isinstance(value, Real):
        raise ValueError(f"{name} must be a finite real number.")
    try:
        value = float(value)
    except OverflowError as exc:
        raise ValueError(f"{name} is too large.") from exc
    if not math.isfinite(value):
        raise ValueError(f"{name} must be a finite real number.")
    return value


def _sss_bounds(pair, name):
    try:
        start, end = pair
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{name} needs two bounds.") from exc
    start, end = _sss_scalar(start, name), _sss_scalar(end, name)
    if start >= end:
        raise ValueError(f"{name} needs increasing bounds.")
    return start, end


def _sss_samples(samples, name):
    a = np.asarray(samples)
    if a.ndim != 1 or a.size < 2 or a.dtype.kind not in "iuf":
        raise ValueError(f"{name} must be a real mono signal with at least two samples.")
    a = a.astype(np.float64, copy=False)
    if not np.isfinite(a).all() or a.min() == a.max():
        raise ValueError(f"{name} must contain finite, varying samples.")
    return a


def synchronized_sweep(fs, *, f1=20, f2=20000, duration_s=8, peak=0.1, fade_s=0.01):
    """Return (x, L) for a zero-start-phase exponential sweep, with L in seconds.

    f1 and f2 are in Hz. Rounding f1*L to an integer adjusts the duration.
    Play x unchanged and use len(x)/fs for its actual duration.
    """
    fs = _sss_scalar(fs, "fs")
    f1, f2 = _sss_bounds((f1, f2), "sweep frequencies")
    duration_s = _sss_scalar(duration_s, "duration_s")
    peak = _sss_scalar(peak, "peak")
    fade_s = _sss_scalar(fade_s, "fade_s")
    if not 0 < f1 < f2 < fs / 2 or duration_s <= 0 or peak <= 0:
        raise ValueError("Require 0 < f1 < f2 < fs/2 and positive duration_s and peak.")
    span = np.log(f2 / f1)
    L = round(f1 * duration_s / span) / f1
    size = round(fs * L * span)
    if size < 2 or not 0 <= fade_s <= size / (2 * fs):
        raise ValueError("Check sweep duration and fade_s against the rounded length.")
    t = np.arange(size) / fs
    x = peak * np.sin(2 * np.pi * f1 * L * np.exp(t / L))
    nf = min(round(fade_s * fs), size // 2)
    if nf:
        ramp = np.sin(np.linspace(0, np.pi / 2, nf)) ** 2
        x[:nf] *= ramp
        x[-nf:] *= ramp[::-1]
    return x, L


def _sss_window(nfft, fs, gate_s, taper_s):
    start, end = _sss_bounds(gate_s, "gate_s")
    taper_s = _sss_scalar(taper_s, "taper_s")
    if start < -nfft / (2 * fs) or end > nfft / (2 * fs):
        raise ValueError("gate_s extends beyond the signed FFT interval.")
    if not 0 <= 2 * taper_s <= end - start:
        raise ValueError("taper_s must be between zero and half the gate width.")
    # Keep sample zero fixed. Late circular samples represent negative time.
    t = np.arange(nfft) / fs
    t[nfft // 2 + 1:] -= nfft / fs
    window = ((t >= start) & (t <= end)).astype(float)
    if taper_s:
        edge = np.minimum(t - start, end - t)
        window *= np.sin(np.pi / 2 * np.clip(edge / taper_s, 0, 1)) ** 2
    if not window.any():
        raise ValueError("The gate retains no samples.")
    return t, window


def _sss_phase(frf, valid):
    # A rejected band carries no information about the missing phase turns.
    phase = np.full(frf.size, np.nan)
    mask = valid & (frf != 0)
    edges = np.flatnonzero(np.diff(mask, prepend=False, append=False))
    for start, end in edges.reshape(-1, 2):
        phase[start:end] = np.degrees(np.unwrap(np.angle(frf[start:end])))
    return phase


def sss_response(x, y, fs, *, mode="both", band_hz=None, gate_s=(-0.05, 0.05),
                 taper_s=0.005, reg=1e-8, return_ir=False, save_path=None, plot=False):
    """Estimate the complex fundamental FRF of an ascending synchronized sweep.

    Supply the played sweep or loopback x and output y at a common sample
    rate fs (Hz) and time origin. Keep the response tail. Lengths may differ.
    Set gate_s to the start and end of the fundamental in signed seconds.
    Each gate edge has a sine-squared taper of duration taper_s. The default
    covers short paths near zero. Check the gate for your measurement.

    reg scales peak reference spectral power. Only positive frequencies in
    band_hz with relative input power >= 1000*reg are reported. None selects
    all supported positive frequencies. mode selects 'both', 'magnitude' or
    'phase'. CSV output and plotting are opt-in.

    Return frequency_hz, frf, input_power_ratio, valid, nfft and selected
    magnitude_db / phase_deg curves. Rejected responses are NaN. Phase is
    unwrapped per contiguous valid run and retains measurement delay.
    return_ir adds signed time_s, ir and gated_ir in increasing time order.
    """
    fs = _sss_scalar(fs, "fs")
    reg = _sss_scalar(reg, "reg")
    if fs <= 0 or not 0 < reg < 1e-3:
        raise ValueError("Require fs > 0 and 0 < reg < 1e-3 for the power screen.")
    if mode not in ("magnitude", "phase", "both"):
        raise ValueError("mode must be 'magnitude', 'phase' or 'both'.")
    if not all(isinstance(v, (bool, np.bool_)) for v in (return_ir, plot)):
        raise ValueError("return_ir and plot must be boolean.")
    lo, hi = (0, fs / 2) if band_hz is None else _sss_bounds(band_hz, "band_hz")
    if lo < 0 or hi > fs / 2:
        raise ValueError("band_hz must lie within [0, fs/2].")
    x, y = _sss_samples(x, "x"), _sss_samples(y, "y")
    nfft = next_fast_len(x.size + y.size - 1)
    t, window = _sss_window(nfft, fs, gate_s, taper_s)
    f = rfftfreq(nfft, 1 / fs)
    X, Y = rfft(x, nfft), rfft(y, nfft)
    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        power = np.abs(X) ** 2
        lam = reg * power.max()
        H_raw = Y * X.conj() / (power + lam)
    if not lam > 0 or not np.isfinite(H_raw).all() or not np.isfinite(lam):
        raise ValueError("Unusable spectra. Check the reference and sample scale.")
    h = irfft(H_raw, n=nfft)
    gated = h * window
    frf = rfft(gated, n=nfft)
    if not np.isfinite(frf).all() or not frf.any():
        raise ValueError("No usable response in the gate.")

    valid = (f > 0) & (f >= lo) & (f <= hi) & (power >= 1000 * lam)
    if not valid.any():
        raise ValueError("No supported frequencies. Check band_hz, x and reg.")
    frf[~valid] = complex(np.nan, np.nan)
    result = dict(frequency_hz=f, frf=frf, input_power_ratio=power / power.max(),
                  valid=valid, nfft=nfft)
    curves = {}
    if mode in ("magnitude", "both"):
        result["magnitude_db"] = 20 * np.log10(np.maximum(np.abs(frf), 1e-12))
        curves["magnitude_db"] = "Gain (dB re 1)"
    if mode in ("phase", "both"):
        result["phase_deg"] = _sss_phase(frf, valid)
        curves["phase_deg"] = "Unwrapped phase (deg)"
    if return_ir:
        shift = -(nfft // 2 + 1)
        result.update(time_s=np.roll(t, shift), ir=np.roll(h, shift),
                      gated_ir=np.roll(gated, shift))
    if save_path is not None:
        keys = ["frequency_hz", "input_power_ratio", "valid", *curves]
        with Path(save_path).open("w", newline="", encoding="utf-8") as stream:
            writer = csv.writer(stream)
            writer.writerow(keys)
            rows = zip(*(result[key] for key in keys))
            for freq, ratio, keep, *values in rows:
                writer.writerow([freq, ratio, int(keep)] +
                                [v if np.isfinite(v) else "" for v in values])
    if plot:
        import matplotlib.pyplot as plt

        fig, axes = plt.subplots(len(curves), 1, sharex=True, squeeze=False,
                                 figsize=(10, 3 * len(curves)))
        for ax, (key, label) in zip(axes[:, 0], curves.items()):
            ax.semilogx(f[1:], result[key][1:])
            ax.set_ylabel(label)
            ax.grid(True)
        axes[-1, 0].set_xlabel("Frequency (Hz)")
        fig.tight_layout()
        plt.show()
    return result
