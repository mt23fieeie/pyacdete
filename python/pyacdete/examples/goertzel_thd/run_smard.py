"""Plot THD versus input frequency for the SMARD configuration 2000 stepped tone."""

import argparse
import csv
import hashlib
import io
from pathlib import Path
from zipfile import BadZipFile, ZipFile

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter, LogLocator, NullFormatter
import soundfile as sf

from pyacdete.loudspeaker import single_tone_thd_goertzel


ARCHIVE_URL = "https://shares01.portal.aau.dk/smard/data/2000.zip"
MIC_NAME = "sinus_tones_48kHz_ch24_single_mic.flac"
MEMBER = "2000_20140121-1125/" + MIC_NAME
MIC_SHA256 = "e3b7caf6ffcc8dcc847d44270aa493a113f29514323fdec1160522fb6615d06b"


def read_smard(source=None):
    """Read the mic from AAU, a local 2000.zip, or its extracted channel-24 FLAC."""
    if source is None:
        from remotezip import RemoteZip, RemoteZipError
        from requests.exceptions import RequestException

        try:
            with RemoteZip(ARCHIVE_URL, initial_buffer_size=131072, timeout=60) as archive:
                payload = archive.read(MEMBER)
        except (RemoteZipError, RequestException, OSError, BadZipFile, KeyError) as exc:
            raise ValueError(
                f"Could not read the microphone recording online. Download {ARCHIVE_URL} "
                "and run: python run_smard.py path/to/2000.zip"
            ) from exc
    else:
        path = Path(source)
        if path.suffix.lower() == ".zip":
            with ZipFile(path) as archive:
                payload = archive.read(MEMBER)
        else:
            payload = path.read_bytes()

    # The time-to-frequency map below belongs to this specific recording.
    if hashlib.sha256(payload).hexdigest() != MIC_SHA256:
        raise ValueError(f"Expected the original {MIC_NAME} from SMARD configuration 2000.")
    samples, fs = sf.read(io.BytesIO(payload), dtype="float64")
    return samples, fs


def analyze_steps(samples, fs):
    """Analyze the same half-second portion of each of the ten single-tone steps."""
    rows = []
    for step, f0 in enumerate(range(100, 1001, 100)):
        start = step * fs + fs // 5
        stop = start + fs // 2
        result = single_tone_thd_goertzel(samples[start:stop], fs, f0, max_order=3)
        a1, a2, a3 = result["amplitude_peak"]
        rows.append({
            "f0_hz": f0, "fs_hz": fs,
            "start_sample": start, "stop_sample_exclusive": stop,
            "a1_peak": a1, "a2_peak": a2, "a3_peak": a3,
            "thd_percent": result["thd_percent"],
        })
    return rows


def save_results(rows, out_dir):
    out_dir.mkdir(parents=True, exist_ok=True)
    csv_path = out_dir / "thd_vs_frequency.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    frequencies = [row["f0_hz"] for row in rows]
    percentages = [row["thd_percent"] for row in rows]
    fig, ax = plt.subplots(figsize=(8.2, 4.6), layout="constrained")
    ax.plot(frequencies, percentages, color="#116a72", linewidth=2.1,
            marker="o", markersize=7, markeredgecolor="white", markeredgewidth=1)
    ax.set_title("Single-tone THD versus input frequency", loc="left", pad=13, fontsize=15)
    ax.set_xlabel("Input fundamental frequency (Hz)")
    ax.set_ylabel("THD through H3 (%)")
    ax.set_xticks(frequencies)
    ax.set_yscale("log")
    ax.yaxis.set_major_locator(LogLocator(base=10, subs=(1, 2, 5)))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda value, _: f"{value:g}"))
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.grid(axis="y", color="#dae1e3", linewidth=0.8)
    ax.set_axisbelow(True)
    ax.spines[["top", "right"]].set_visible(False)
    ax.margins(x=0.045, y=0.16)
    ax.text(0.98, 0.95, "SMARD 2000  /  microphone channel 24",
            transform=ax.transAxes, va="top", ha="right", color="#47565b", fontsize=9)
    png_path = out_dir / "thd_vs_frequency.png"
    fig.savefig(png_path, dpi=200)
    plt.close(fig)
    return csv_path.resolve(), png_path.resolve()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", nargs="?", type=Path,
                        help="Optional local 2000.zip or its original single-mic FLAC. Default: read from AAU.")
    parser.add_argument("--out", type=Path, default=Path("results"),
                        help="Output directory, default: results")
    args = parser.parse_args()
    print("Reading SMARD 2000, single microphone (channel 24)...", flush=True)
    try:
        samples, fs = read_smard(args.source)
        rows = analyze_steps(samples, fs)
        csv_path, png_path = save_results(rows, args.out)
    except (OSError, ValueError, BadZipFile, KeyError) as exc:
        parser.exit(1, f"Error: {exc}\n")
    print("Input (Hz)   THD through H3 (%)")
    for row in rows:
        print(f"{row['f0_hz']:10d}   {row['thd_percent']:.6f}")
    print(f"CSV: {csv_path}\nPNG: {png_path}")


if __name__ == "__main__":
    main()
