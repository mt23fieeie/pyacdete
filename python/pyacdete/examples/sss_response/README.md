# SSS response on a Genelec 8030C impulse response

This example uses one measured impulse response (IR) as a known filter. It generates a synchronized swept sine, runs a clean replay and a second replay with 40 dB output SNR, and compares the recovered complex response with the FFT of the measured IR. No audio hardware or network access is needed after installation.

## Run the extracted bundle

Use a fresh Python environment. Open a terminal in the extracted directory containing the wheel, script and NPZ. Python 3.12 was used to verify the example.

### Windows PowerShell

```powershell
py -3 -m venv .venv
.\.venv\Scripts\python.exe -m pip install .\pyacdete-0.1.6.dev0-py3-none-any.whl
.\.venv\Scripts\python.exe .\run_genelec_sss.py
```

### macOS or Linux

```sh
python3 -m venv .venv
.venv/bin/python -m pip install ./pyacdete-0.1.6.dev0-py3-none-any.whl
.venv/bin/python run_genelec_sss.py
```

Pip installs NumPy, SciPy and Matplotlib if needed. In a source checkout, install the package with `python -m pip install ./python/pyacdete` at the repository root and run `python python/pyacdete/examples/sss_response/run_genelec_sss.py`.

## Check the results

The output directory defaults to `results` under the current working directory. Use `--out other_folder` to change it. Repeating a run replaces the two outputs in that folder.

- `genelec-sss.png` compares magnitude and unwrapped phase with the FFT of the public IR and shows the residuals.
- `genelec-sss.csv` contains the reference, estimate and signed errors at 600 approximately logarithmic frequencies between 200 Hz and 18 kHz. The phase error is wrapped to ±180°.

The clean check requires maximum errors below 0.002 dB and 0.002° on this grid. The recorded noisy run gives 95th percentiles of about 0.02448 dB and 0.15507° for the absolute errors. Noise uses NumPy's default generator with seed `20261008101`. Results can differ slightly across numerical libraries.

The original measured IR already includes the measurement chain. This experiment checks software recovery of that fixed linear filter. It cannot establish absolute loudspeaker sensitivity, sound pressure level or the performance of a new recording setup.

## Data credit and changes

Felix Stärz, Armin Budnik and Matthias Blau, [Loudspeaker Directivity Dataset Genelec 8030C, v.1](https://doi.org/10.5281/zenodo.21486919), Jade Hochschule Oldenburg, 2026. The data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

`genelec_directional.npz` is a lossless extraction of `Data.IR[0, 1296, :]` and associated metadata from `Genelec_8030C_SourceDirectivity.sofa`. It contains 10,000 untrimmed samples at 44,100 Hz, without normalization, resampling or phase correction. The peak occurs at sample 189. The selected receiver index identifies the slice independently of coordinate conventions. The script verifies the subset's SHA-256 checksum before loading it with `allow_pickle=False`.

The authors describe a one-metre measurement in a chamber providing free-field conditions above about 160 Hz. The example uses 200 Hz as a conservative lower bound. Its new sweep and additive noise are generated locally.
