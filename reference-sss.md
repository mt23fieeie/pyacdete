# pyacdete.loudspeaker.sss_response

```python
sss_response(
    x, y, fs, *, mode="both",
    band_hz=None, gate_s=(-0.05, 0.05),
    taper_s=0.005, reg=1e-8,
    return_ir=False, save_path=None,
    plot=False,
)
```

Estimate the **complex frequency response function (FRF)** from one synchronized swept sine (SSS) and the corresponding output. The function deconvolves the recorded response, isolates the fundamental in time and returns its magnitude and phase with the original delay intact.

Use `sss_response` for an ascending synchronized sweep. For a stationary broadband recording with multiple Welch segments, see [`h1_response`](docs/index.html).

<p class="signature-note">Available in <code>pyacdete 0.1.6.dev0</code>. Arguments after <code>*</code> are keyword-only. The <a href="#examples">Genelec example</a> runs locally with a public measured impulse response.</p>

## Parameters

<dl class="api-fields">
<dt id="param-x"><code>x</code><span class="type">array_like, shape (N,)</span></dt>
<dd><p>Exact samples of the played sweep or a synchronized electrical loopback. Supply one finite, real, varying channel. Use <code>synchronized_sweep</code> below to generate a new excitation.</p></dd>
<dt id="param-y"><code>y</code><span class="type">array_like, shape (M,)</span></dt>
<dd><p>Corresponding microphone or system output, also finite, real and varying. Both signals must share a clock and time origin. Keep the response tail after playback ends. The two lengths may differ.</p></dd>
<dt id="param-fs"><code>fs</code><span class="type">float</span></dt>
<dd><p>Common positive, finite sampling frequency in Hz. The function preserves the original sample positions and channel gains.</p></dd>
<dt id="param-mode"><code>mode</code><span class="type">{'both', 'magnitude', 'phase'}, optional</span></dt>
<dd><p>Select the real-valued curves to return, plot and export. The default is <code>"both"</code>. The complex <code>frf</code> is available in every mode.</p></dd>
<dt id="param-band-hz"><code>band_hz</code><span class="type">pair of floats or None, optional</span></dt>
<dd><p>Inclusive reporting limits in Hz within <code>[0, fs/2]</code>. Use a band inside the sweep, such as <code>(200, 18000)</code> in the example. The default considers all positive frequencies. The input power check always applies.</p></dd>
<dt id="param-gate-s"><code>gate_s</code><span class="type">pair of floats, optional</span></dt>
<dd><p>Start and end of the fundamental window in seconds relative to the original time zero. The default <code>(-0.05, 0.05)</code> suits a short path near zero. Include the arrival and its relevant decay. Adjust the bounds for longer paths, reflections or nearby harmonic responses.</p></dd>
<dt id="param-taper-s"><code>taper_s</code><span class="type">float, optional</span></dt>
<dd><p>Duration of the sine-squared transition at each edge, in seconds. Default <code>0.005</code>. Use zero for a rectangular gate. Each taper can occupy at most half of the gate.</p></dd>
<dt id="param-reg"><code>reg</code><span class="type">float, optional</span></dt>
<dd><p>Regularization relative to the maximum reference spectral power. Default <code>1e-8</code>. Use <code>0 &lt; reg &lt; 1e-3</code>. Raising this value damps weak bins and increases the reporting threshold.</p></dd>
<dt id="param-return-ir"><code>return_ir</code><span class="type">bool, optional</span></dt>
<dd><p>Set to <code>True</code> to inspect the impulse response before and after the gate on a signed time axis. Default <code>False</code>.</p></dd>
<dt id="param-save-path"><code>save_path</code><span class="type">str, pathlib.Path or None, optional</span></dt>
<dd><p>Optional full-resolution CSV path. The default skips file output. The parent directory must exist. An existing file is replaced. Rows contain <code>frequency_hz</code>, <code>input_power_ratio</code>, <code>valid</code> (0 or 1) and the selected response curves. Rejected values are blank.</p></dd>
<dt id="param-plot"><code>plot</code><span class="type">bool, optional</span></dt>
<dd><p>Set <code>True</code> to display the selected curves on a logarithmic frequency axis. Default <code>False</code> for use in scripts and batch processing.</p></dd>
</dl>

## Returns

**result** is a dictionary. Frequency arrays contain `nfft // 2 + 1` elements. Rejected bins have `NaN` in the response arrays.

| Key | Type | Meaning |
|---|---|---|
| `frequency_hz` | float array | One-sided FFT frequency grid, including DC. |
| `frf` | complex array | Gated fundamental response in output units per input unit. |
| `input_power_ratio` | float array | Reference power at each bin divided by peak reference power. |
| `valid` | bool array | Positive frequencies in the reporting band with adequate reference power. |
| `nfft` | int | Transform length shared by the forward and inverse transforms. |
| `magnitude_db` | float array | Gain in dB relative to 1 for `"magnitude"` or `"both"`. |
| `phase_deg` | float array | Unwrapped phase in degrees for `"phase"` or `"both"`. Exact zeros have undefined phase. |
| `time_s`, `ir`, `gated_ir` | float arrays | With `return_ir=True`, the signed time axis in increasing order and both impulse responses. Each has `nfft` samples. |

Invalid inputs, a gate outside the signed transform interval, unusable spectra or a band with no supported bins raise `ValueError`. The function cannot detect clock drift or establish that a supplied recording used a synchronized sweep. Check these during acquisition.

## Principles and method details

### 1. Synchronize the exponential sweep

An ascending exponential sweep has instantaneous frequency $f_i(t)=f_1 e^{t/L}$. For a requested duration $\widetilde T$ choose the sweep constant $L$ so the starting phase is an integer number of cycles. [1, Eqs. (33), (35), (47)–(49)]

$$
\begin{aligned}
k&=\operatorname{round}\left(\frac{f_1\widetilde T}{\ln(f_2/f_1)}\right),\\
L&=\frac{k}{f_1},\qquad T=L\ln(f_2/f_1).
\end{aligned}
$$

$$
\phi(t)=2\pi f_1 L e^{t/L},\qquad x(t)=A\,a(t)\sin\phi(t).
$$

Here $a(t)$ applies a short fade at both ends. The phase obeys $\phi(t+L\ln m)=m\phi(t)$. Harmonic order $m$ therefore matches an earlier copy of the sweep in the region where their amplitudes overlap. After deconvolution the corresponding impulse response precedes the fundamental by

$$
\Delta t_m=L\ln m.
$$

For a sweep from 20 Hz to 20 kHz lasting approximately 8 s, $k=23$ and $L=1.15$ s. The second and third harmonics appear about 797 ms and 1,263 ms before the fundamental. Slower sweeps increase this separation. The responses must decay sufficiently between arrivals for a time window to isolate them. [1, Eq. (52)] [2]

### 2. Deconvolve the actual excitation

For a linear time-invariant path with additive output noise, $y=h*x+n$. Use a common FFT length at least $N+M-1$ to leave space for positive and negative lags. Write $X$ and $Y$ for the transforms of the zero-padded samples.

At each frequency, minimize the regularized squared error $|Y-HX|^2+\lambda|H|^2$. Differentiating with respect to $H^*$ gives $(|X|^2+\lambda)H=YX^*$. Thus

$$
\begin{aligned}
\widehat H_{\mathrm{raw}}[k]&=
\frac{Y[k]X^*[k]}{|X[k]|^2+\lambda},
\\
\lambda&=\mathrm{reg}\,\max_j|X[j]|^2.
\end{aligned}
$$

This implementation uses the sampled sweep, including its fades, in the frequency-domain division described in [1, Eq. (4)]. Novak et al. also derive an analytical inverse in Eq. (51). Using the supplied reference lets the estimator account for its actual spectral shape. [3, Fig. 6d]

In the noiseless linear case, regularization scales the raw response by $P/(P+\lambda)$, where $P=|X|^2$. The API reports bins satisfying $P\geq1000\lambda$. At this threshold the attenuation before gating is about 0.0087 dB. This screen measures excitation strength. Noise, a poor gate and nonlinear distortion can still bias accepted bins. A single sweep gives no independent averages for estimating magnitude-squared coherence.

### 3. Gate the fundamental without moving it

Compute $h_{\mathrm{all}}=\mathcal F^{-1}\{\widehat H_{\mathrm{raw}}\}$. Interpret samples after the midpoint of the circular record as negative times. Multiply by a window $w$ around the fundamental, keeping its samples at their original indices. [1, Eq. (46) and Appendix A.2.5]

$$
\begin{aligned}
h_{\mathrm{fund}}[n]&=w[n]h_{\mathrm{all}}[n],\\
\widehat H_{\mathrm{fund}}[k]&=\mathcal F\{h_{\mathrm{fund}}\}[k].
\end{aligned}
$$

Use `return_ir=True` to check both edges. A short window can remove a reflection while cutting off the bass decay. A longer window retains more low-frequency information but can admit reflections. Zero padding makes the frequency grid denser without restoring discarded samples.

**Level dependence.** For $y=x+0.3x^3$ and a sinusoid of peak amplitude $A$, the fundamental gain is $1+0.225A^2$. Gating out the third harmonic still leaves this change in the fundamental. Keep the drive level fixed when comparing measurements.

### 4. Recover magnitude and phase

$$
M[k]=20\log_{10}\!\left(\max(|\widehat H_{\mathrm{fund}}[k]|,10^{-12})\right),
$$

$$
\theta[k]=\frac{180}{\pi}\operatorname{unwrap}\!\left(\arg\widehat H_{\mathrm{fund}}[k]\right).
$$

Unwrap each continuous run of supported, nonzero bins separately. Phase across a gap can differ by an unknown multiple of 360°. A pure delay $\tau$ contributes $-360f\tau$ degrees. Preserving sample zero keeps this slope in the estimate. Digital gain is relative to unity. Physical sensitivity in Pa/V requires calibrated input and output channels.


## API function implementation

### Generate the measurement signal

```python
from pyacdete.loudspeaker import sss_response, synchronized_sweep

fs = 48000
x, L = synchronized_sweep(
    fs, f1=20, f2=20000, duration_s=8, peak=0.1, fade_s=0.01,
)
print(len(x), len(x) / fs, L)
```

The helper returns the mono sample array `x` and sweep constant `L` in seconds. The defaults give 381,308 samples at 48 kHz. Use the actual length for playback. Choose $0<f_1<f_2<f_s/2$ and a safe peak for the playback chain. For an existing recording, pass its original reference to `sss_response`.

### Follow the numerical core

The [Python source](docs/downloads/sss_response.py) includes the generator, gate, validation, phase handling and output options. The essential operations below use the same parameters as the function. The gate is applied before the reporting mask so that masked frequencies never enter the inverse FFT.

```python
from scipy.fft import irfft, next_fast_len, rfft, rfftfreq
import numpy as np

nfft = next_fast_len(x.size + y.size - 1)
f = rfftfreq(nfft, 1 / fs)
X, Y = rfft(x, nfft), rfft(y, nfft)
power = np.abs(X) ** 2
lam = reg * power.max()
H_raw = Y * X.conj() / (power + lam)

h = irfft(H_raw, n=nfft)
t = np.arange(nfft) / fs
t[nfft // 2 + 1:] -= nfft / fs
start, end = gate_s
window = ((t >= start) & (t <= end)).astype(float)
if taper_s:
    edge = np.minimum(t - start, end - t)
    window *= np.sin(np.pi / 2 * np.clip(edge / taper_s, 0, 1)) ** 2

frf = rfft(h * window, n=nfft)
lo, hi = (0, fs / 2) if band_hz is None else band_hz
valid = (f > 0) & (f >= lo) & (f <= hi) & (power >= 1000 * lam)
```

Specifying `n=nfft` preserves an odd transform length in `irfft`. The optional time-domain outputs are reordered only for inspection. The frequency response is computed before that reordering.

<details>
<summary>View the complete Python implementation</summary>

[Download the source module](docs/downloads/sss_response.py)

<!-- sss-source -->

</details>

### Check the sign with a known delay

At 48 kHz, 96 samples correspond to 2 ms. This path has gain 0.8, or about −1.9382 dB. At 1 kHz the expected unwrapped phase is −720° when the phase branch starts near 100 Hz. A phase check against the complex reference avoids ambiguity from full turns.

```python
import numpy as np
from pyacdete.loudspeaker import sss_response, synchronized_sweep

fs = 48000
x, _ = synchronized_sweep(fs)
y = np.pad(0.8 * x, (96, 0))
r = sss_response(x, y, fs, band_hz=(100, 18000), return_ir=True)
v = r["valid"]
f = r["frequency_hz"][v]
H_ref = 0.8 * np.exp(-2j * np.pi * f * 96 / fs)
error_deg = np.angle(r["frf"][v] / H_ref, deg=True)
print(r["time_s"][np.argmax(abs(r["gated_ir"]))])
print(f"{np.max(abs(error_deg)):.3e} deg")
```

```text
0.002
4.142e-07 deg
```

## Examples

### Run the public Genelec 8030C dataset locally

<div class="download-row"><a class="download" href="docs/downloads/genelec-sss-example.zip" download>Download example with data and wheel</a><a class="download secondary" href="docs/downloads/pyacdete-0.1.6.dev0-py3-none-any.whl" download>Python wheel</a><a class="download secondary" href="docs/downloads/run_genelec_sss.py" download>Example script</a></div>

The example uses one measured impulse response from the [Genelec 8030C directivity dataset](https://doi.org/10.5281/zenodo.21486919). The authors measured the loudspeaker at one metre in a chamber described as free field above about 160 Hz. We report 200 Hz to 18 kHz to leave margins at both ends. [4]

The ZIP includes `genelec_directional.npz`, the unmodified 10,000-sample slice `Data.IR[0, 1296, :]` of `Genelec_8030C_SourceDirectivity.sofa`. The original sampling rate is 44,100 Hz. No trimming, normalization, resampling or phase correction was applied. See the included README for attribution and provenance.

**What this verifies.** The dataset supplies a measured IR. We generate a fresh SSS in software, convolve it with the stored IR and recover the response using only the sweep and the resulting output. The FFT of the stored IR gives an independent numerical reference. This tests the estimator on a fixed linear path. It cannot establish hardware accuracy, absolute SPL or loudspeaker distortion.

### Install and run

Extract the ZIP and open a terminal in the folder containing the wheel, NPZ and script. The example uses NumPy, SciPy and Matplotlib. Pip may need internet access to install these dependencies. The script itself runs offline.

**Windows PowerShell**

```powershell
py -3 -m venv .venv
.\.venv\Scripts\python.exe -m pip install .\pyacdete-0.1.6.dev0-py3-none-any.whl
.\.venv\Scripts\python.exe .\run_genelec_sss.py
```

**macOS or Linux**

```sh
python3 -m venv .venv
.venv/bin/python -m pip install ./pyacdete-0.1.6.dev0-py3-none-any.whl
.venv/bin/python run_genelec_sss.py
```

### Inspect the clean replay

The following code runs in the extracted directory. The 10 ms margins put both 5 ms tapers outside the stored IR. With an unknown measured path, inspect `ir` against `time_s` before selecting these bounds.

```python
import numpy as np
from scipy.signal import fftconvolve
from pyacdete.loudspeaker import sss_response, synchronized_sweep

with np.load("genelec_directional.npz", allow_pickle=False) as data:
    h, fs = data["ir"], float(data["fs"])

x, L = synchronized_sweep(fs)
y = fftconvolve(x, h, mode="full")
result = sss_response(
    x, y, fs, mode="both", band_hz=(200, 18000),
    gate_s=(-0.01, len(h) / fs + 0.01), return_ir=True,
)
keep = result["valid"]
f = result["frequency_hz"][keep]
H = result["frf"][keep]
magnitude = result["magnitude_db"][keep]
phase = result["phase_deg"][keep]
```

For your own measurement, substitute the synchronized reference and recorded output for `x` and `y`. Pass `save_path="sss.csv"` for the full FFT grid or `plot=True` for an interactive plot.

### Recorded result

The bundled script first checks the clean replay, then adds Gaussian output noise scaled to exactly 40 dB time-domain SNR with seed `20261008101`. The following results were obtained with Python 3.12.14, NumPy 2.3.5, SciPy 1.17.0 and Matplotlib 3.10.8.

```text
Genelec 8030C | 44100 Hz | 10000 IR samples | peak at 189
Sweep: 350327 samples | 7.943923 s | L = 1.15 s
FFT length: 711480 | accepted bins: 287174 | report: 600 bins
Clean maximum absolute errors: 0.00009204 dB, 0.00002709 deg
40 dB SNR, P95 absolute errors: 0.024478 dB, 0.155068 deg
```

The script selects the nearest supported FFT bins to 600 logarithmically spaced frequencies after unwrapping on the dense grid. With $R=\widehat H_{\mathrm{fund}}/H_{\mathrm{ref}}$, the signed gain error is $20\log_{10}|R|$ and the circular phase error is $\arg R$ in degrees. P95 denotes the 95th percentile of the absolute errors over these 600 points for a single noisy replay.

<figure class="result-figure">
<a href="docs/assets/genelec-sss.png"><img src="docs/assets/genelec-sss.png" alt="Estimated gain and unwrapped phase closely overlay the Genelec impulse response reference. The lower plots show signed magnitude and circular phase errors at 40 dB SNR." width="1920" height="1280" loading="lazy"></a>
<figcaption>The measured IR sets the reference curves. The lower panels show small departures from that reference, most visible near the top of the sweep. Select the figure to enlarge it.</figcaption>
</figure>

<div class="download-row"><a class="download" href="docs/downloads/genelec-sss.csv" download>Download 600-point CSV</a><a class="download secondary" href="docs/assets/genelec-sss.png" download>Download figure</a></div>

The comparison CSV includes the reference values and signed errors. The API's optional full-resolution export includes the power ratio and validity mask for every bin instead.

## References

1. A. Novak, P. Lotton and L. Simon. [Synchronized Swept-Sine: Theory, Application, and Implementation](https://doi.org/10.17743/jaes.2015.0071). *Journal of the Audio Engineering Society*, 63(10), 786–798, 2015. See Eqs. (4), (33)–(35), (46)–(52) and Appendix A.2.
2. A. Farina. *Simultaneous Measurement of Impulse Response and Distortion with a Swept-Sine Technique*. 108th AES Convention, paper 5093, Paris, 2000. See Section 2 on harmonic separation.
3. S. Müller and P. Massarani. *Transfer-Function Measurement with Sweeps*. *Journal of the Audio Engineering Society*, 49(6), 443–471, 2001. See the extended version, Figs. 6d and 23–24.
4. F. Stärz, A. Budnik and M. Blau. [Loudspeaker Directivity Dataset Genelec 8030C, v.1](https://doi.org/10.5281/zenodo.21486919). Jade Hochschule Oldenburg, 2026. [Creative Commons Attribution 4.0](https://creativecommons.org/licenses/by/4.0/). The local example redistributes one lossless IR slice and its metadata.
