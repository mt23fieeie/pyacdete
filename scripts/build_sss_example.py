"""Package the local Genelec replay with its data credit and tested wheel."""

from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo


root = Path(__file__).resolve().parents[1]
project = root / "python" / "pyacdete"
example = project / "examples" / "sss_response"
downloads = root / "docs" / "downloads"
wheel = downloads / "pyacdete-0.1.6.dev0-py3-none-any.whl"
files = (wheel, example / "run_genelec_sss.py", example / "genelec_directional.npz",
         example / "README.md")

with ZipFile(downloads / "genelec-sss-example.zip", "w") as archive:
    for source in files:
        entry = ZipInfo(source.name)
        entry.create_system = 3
        entry.external_attr = 0o644 << 16
        archive.writestr(entry, source.read_bytes(), compress_type=ZIP_DEFLATED)
