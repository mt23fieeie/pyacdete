"""Replay a public Genelec 8030C IR locally and check the estimated complex FRF.

Data: F. Stärz, A. Budnik and M. Blau, https://doi.org/10.5281/zenodo.21486919
CC BY 4.0. The adjacent NPZ contains the unmodified Data.IR[0, 1296, :] slice.
"""

import argparse
import hashlib
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.fft import rfft
from scipy.signal import fftconvolve

from pyacdete.loudspeaker import sss_response, synchronized_sweep


SOURCE = Path(__file__).with_name("genelec_directional.npz")
SHA256 = "a4ec82dc3150a9e93b6d17141ae10441ab4cce08f5345a2a47ca7373cfb43272"
BAND = (200, 18000)
SEED = 20261008101


def read_ir():
    if hashlib.sha256(SOURCE.read_bytes()).hexdigest() != SHA256:
        raise ValueError("Expected the Genelec IR supplied with this example.")
    with np.load(SOURCE, allow_pickle=False) as data:
        return data["ir"], float(data["fs"])


def error_pair(estimate, reference):
    # Circular phase difference is independent of the unwrap starting branch.
    ratio = estimate / reference
    return 20 * np.log10(abs(ratio)), np.angle(ratio, deg=True)


def draw(path, f, gain, phase, gain_ref, phase_ref, gain_err, phase_err):
    ink, muted, blue, orange = "#193550", "#49637a", "#1767a4", "#bc502c"
    fig, axes = plt.subplots(2, 2, figsize=(12, 8), sharex=True)
    fig.subplots_adjust(left=.09, bottom=.11, right=.97, top=.77, wspace=.23, hspace=.48)
    fig.text(.04, .93, "Genelec 8030C   /   Swept-sine response", color=ink,
             fontsize=20, weight="bold")
    fig.text(.04, .878, "Measured IR replay     ·     44.1 kHz     ·     40 dB output SNR"
             "     ·     600 frequencies from 200 Hz to 18 kHz", color=muted, fontsize=11)
    panels = [
        ("Magnitude", "Gain (dB re 1)", gain, gain_ref, gain_err, "dB"),
        ("Unwrapped phase", "Phase (degrees)", phase, phase_ref, phase_err, "°"),
    ]
    for i, (name, ylabel, estimate, target, err, unit) in enumerate(panels):
        upper, lower = axes[:, i]
        upper.set_title(name, loc="left", fontsize=13, weight="bold", color=ink, pad=12)
        upper.plot(f, target, lw=2.4, label="IR reference", color=blue)
        upper.plot(f, estimate, lw=1.1, ls="--", color=orange, label="SSS estimate")
        upper.set_ylabel(ylabel, color=muted)
        upper.margins(y=.1)
        lower.set_title("Signed error", loc="left", fontsize=12, weight="bold", color=ink, pad=12)
        p95 = np.percentile(abs(err), 95)
        lower.set_title(f"95th percentile of |error|   {p95:.4f} {unit}",
                        loc="right", color=muted, fontsize=10, pad=12)
        lower.axhline(0, color=muted, lw=.8)
        lower.plot(f, err, lw=1.1, color=blue if i == 0 else "#08776c")
        lower.set_ylabel("Gain error (dB)" if i == 0 else "Phase error (degrees)", color=muted)
        lower.set_xlabel("Frequency (Hz)", color=ink, labelpad=9)
    for ax in axes.flat:
        ax.set_xscale("log")
        ax.set_xticks([200, 500, 1000, 2000, 5000, 10000, 18000],
                      ["200", "500", "1k", "2k", "5k", "10k", "18k"])
        ax.set_xlim(*BAND)
        ax.grid(color="#dbe4ec", lw=.8)
        ax.set_axisbelow(True)
        ax.tick_params(which="both", length=0, colors=muted, labelsize=9, pad=6)
        ax.spines[:].set_visible(False)
    fig.legend(*axes[0, 0].get_legend_handles_labels(), loc="upper right",
               bbox_to_anchor=(.976, .963), ncol=2, frameon=False, fontsize=10)
    fig.savefig(path, dpi=160)
    plt.close(fig)


def main(out):
    h, fs = read_ir()
    x, L = synchronized_sweep(fs)
    clean = fftconvolve(x, h, mode="full")
    noise = np.random.default_rng(SEED).standard_normal(clean.size)
    y = clean + noise * (np.linalg.norm(clean) / np.linalg.norm(noise)) * 10**(-40 / 20)

    # Use a 10 ms guard on either side so both 5 ms tapers miss the stored IR.
    gate = (-0.01, len(h) / fs + 0.01)
    baseline = sss_response(x, clean, fs, gate_s=gate, band_hz=BAND)
    result = sss_response(x, y, fs, gate_s=gate, band_hz=BAND)
    valid = np.flatnonzero(result["valid"])
    f = result["frequency_hz"]
    if np.any(np.diff(valid) != 1):
        raise ValueError("Check reference support before comparing phase across gaps.")
    # Choose actual FFT bins. Unwrap on the dense grid before downsampling.
    bins = np.rint(np.geomspace(*BAND, 600) / f[1]).astype(int)
    bins = np.clip(bins, valid[0], valid[-1])
    reference = rfft(h, n=result["nfft"])
    phase_ref = np.degrees(np.unwrap(np.angle(reference[valid])))[bins - valid[0]]
    gain_ref = 20 * np.log10(abs(reference[bins]))
    gain = result["magnitude_db"][bins]
    phase = result["phase_deg"][bins]
    gain_err, phase_err = error_pair(result["frf"][bins], reference[bins])
    clean_gain, clean_phase = error_pair(baseline["frf"][bins], reference[bins])
    if np.max(abs(clean_gain)) > 0.002 or np.max(abs(clean_phase)) > 0.002:
        raise AssertionError("Clean replay failed the 0.002 dB / 0.002 degree check.")

    out.mkdir(parents=True, exist_ok=True)
    columns = np.column_stack((f[bins], gain_ref, gain, gain_err, phase_ref, phase, phase_err))
    np.savetxt(out / "genelec-sss.csv", columns, delimiter=",", comments="", fmt="%.12g",
               header="frequency_hz,reference_db,magnitude_db,error_db,"
                      "reference_deg,phase_deg,circular_error_deg")
    draw(out / "genelec-sss.png", f[bins], gain, phase, gain_ref, phase_ref, gain_err, phase_err)
    print(f"Genelec 8030C | {fs:.0f} Hz | {len(h)} IR samples | peak at {np.argmax(abs(h))}")
    print(f"Sweep: {len(x)} samples | {len(x)/fs:.6f} s | L = {L:.2f} s")
    print(f"FFT length: {result['nfft']} | accepted bins: {len(valid)} | report: {len(bins)} bins")
    print(f"Clean maximum absolute errors: {max(abs(clean_gain)):.8f} dB, "
          f"{max(abs(clean_phase)):.8f} deg")
    print(f"40 dB SNR, P95 absolute errors: {np.percentile(abs(gain_err), 95):.6f} dB, "
          f"{np.percentile(abs(phase_err), 95):.6f} deg")
    print(f"Saved {out / 'genelec-sss.csv'} and {out / 'genelec-sss.png'}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("results"))
    main(parser.parse_args().out)
