"""Compare GCC-PHAT and ordinary correlation on SMARD 2000, channels 8 and 24."""

import argparse
import csv
import hashlib
import io
from pathlib import Path
from zipfile import ZipFile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import soundfile as sf

from pyacdete.loudspeaker import cross_correlation_delay, gcc_phat_delay


URL = "https://shares01.portal.aau.dk/smard/data/2000.zip"
FOLDER = "2000_20140121-1125"
FILES = {
    "wgn_48kHz_ch8_DirLS.flac": "31a1b0626185760e783df48c20d442b8e90a42a6480441b030407381b5756e21",
    "wgn_48kHz_ch24_single_mic.flac": "262b4da48568e807bf235ade511979d545fea4c3496ffbcb8ac847ab31006d9c",
}


def read_smard(source=None):
    """Load the two original FLACs from AAU, a local 2000.zip, or a folder."""
    if source is None:
        from remotezip import RemoteZip
        with RemoteZip(URL, initial_buffer_size=131072, timeout=60) as archive:
            raw = [archive.read(f"{FOLDER}/{name}") for name in FILES]
    else:
        path = Path(source)
        if path.is_dir():
            root = path / FOLDER if (path / FOLDER).is_dir() else path
            raw = [(root / name).read_bytes() for name in FILES]
        else:
            with ZipFile(path) as archive:
                raw = [archive.read(f"{FOLDER}/{name}") for name in FILES]
    signals = []
    for (name, sha), data in zip(FILES.items(), raw):
        if hashlib.sha256(data).hexdigest() != sha:
            raise ValueError(f"Expected original SMARD 2000 file {name}.")
        samples, fs = sf.read(io.BytesIO(data), dtype="float64")
        if fs != 48000 or samples.shape != (576000,):
            raise ValueError(f"Unexpected sampling rate or length in {name}.")
        signals.append(samples)
    return signals[0], signals[1], fs


def measure(x, y, fs, curves=False):
    return [method(x, y, fs, return_correlation=curves)
            for method in (gcc_phat_delay, cross_correlation_delay)]


def analyze(x, y, fs, out):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    full = measure(x, y, fs, True)
    lags = full[0]["lags_samples"]
    ms = lags * 1000 / fs
    visible = (ms >= -5) & (ms <= 14)
    with (out / "delay_comparison.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["start_sample", "stop_sample_exclusive", "reference_rms_dbfs",
                         "gcc_phat_samples", "gcc_phat_ms", "cc_samples", "cc_ms"])
        for start, stop in [(0, len(x))] + [(i, i+fs) for i in range(0, len(x), fs)]:
            p, c = full if stop-start == len(x) else measure(x[start:stop], y[start:stop], fs)
            level = 10*np.log10(np.mean(x[start:stop]**2))
            writer.writerow([start, stop, level, p["delay_samples"], 1000*p["delay_seconds"],
                             c["delay_samples"], 1000*c["delay_seconds"]])
    with (out / "delay_curve.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["lag_samples", "lag_ms", "gcc_phat", "cross_correlation"])
        writer.writerows(zip(lags[visible], ms[visible], full[0]["correlation"][visible],
                             full[1]["correlation"][visible]))

    fig, axes = plt.subplots(2, 1, figsize=(10, 6.5), sharex=True)
    fig.subplots_adjust(top=.79, bottom=.105, left=.105, right=.97, hspace=.54)
    fig.text(.044, .938, "Loopback-to-microphone delay", fontsize=19, weight="bold", color="#183046")
    fig.text(.046, .881, "SMARD 2000    /    White noise    /    Ch 8 to Ch 24    /    48 kHz    /    12 s",
             fontsize=11, color="#476276")
    series = [("GCC-PHAT", "PHAT value", "#086c68"),
              ("Cross-correlation", "Raw sum", "#286499")]
    for ax, r, (name, label, color) in zip(axes, full, series):
        k = r["delay_samples"]
        t = 1000*r["delay_seconds"]
        peak = r["correlation"][np.argmax(r["correlation"])]
        ax.plot(ms[visible], r["correlation"][visible], color=color, lw=1.2)
        ax.set_title(name, loc="left", fontsize=13, weight="bold", color="#183046", pad=12)
        ax.set_title(f"Peak   {k:+d} samples   /   {t:+.3f} ms", loc="right",
                     fontsize=11, color="#b44720", pad=12)
        ax.axvline(t, color="#b44720", lw=1.3, ls="--")
        ax.scatter(t, peak, color="#b44720", edgecolors="white", zorder=3, s=45)
        ax.set_xlim(-5, 14)
        ax.set_xticks([-5, -2, 0, 2, 4, 6, 8, 9, 10, 12, 14])
        ax.set_ylabel(label, color="#476276", labelpad=10)
        ax.tick_params(length=0, colors="#476276", labelsize=9, pad=6)
        ax.set_axisbelow(True)
        ax.grid(color="#d8e1e6", lw=.7)
        ax.spines[["left", "right", "top"]].set_visible(False)
        ax.spines["bottom"].set_color("#afbec7")
        ax.margins(y=.09)
        print(f"{name}: {k:+d} samples, {t:+.3f} ms")
    axes[-1].set_xlabel("Lag (ms)", color="#183046", fontsize=11, labelpad=10)
    fig.savefig(out / "delay_comparison.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", nargs="?", help="Local archive or extracted recording folder")
    parser.add_argument("--out", type=Path, default=Path("results"))
    args = parser.parse_args()
    analyze(*read_smard(args.source), args.out)
