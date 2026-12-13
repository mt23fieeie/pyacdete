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
