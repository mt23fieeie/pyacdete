# pyacdete.loudspeaker.single_tone_thd_goertzel

```python
single_tone_thd_goertzel(mic_samples, fs, f0, max_order=3)
```

Estimate the total harmonic distortion (THD) of a loudspeaker from a steady single-tone recording. Evaluate the fundamental and the requested harmonics using Goertzel's backward recurrence. [1]

Available in the `pyacdete 0.1.4.dev0` preview. The Windows example includes the package and its Python source.

## Parameters

<dl class="api-fields">
<dt id="param-mic-samples"><code>mic_samples</code><span class="type">array_like, shape (M,)</span></dt>
<dd><p>Finite, real-valued samples from one microphone channel. Select a steady segment containing a whole number of cycles of the test tone.</p></dd>
<dt id="param-fs"><code>fs</code><span class="type">float</span></dt>
<dd><p>Sampling rate of the recording in Hz. Must be positive and finite.</p></dd>
<dt id="param-f0"><code>f0</code><span class="type">float</span></dt>
<dd><p>Known frequency of the sinusoidal test tone in Hz. Must be positive and finite. The recorded fundamental must have nonzero amplitude.</p></dd>
<dt id="param-max-order"><code>max_order</code><span class="type">int, optional</span></dt>
<dd><p>Highest harmonic order to include, counting the fundamental as order 1. The default is <code>3</code>, so orders 2 and 3 contribute to THD. Use an integer of at least <code>2</code> and keep <code>max_order * f0</code> strictly below <code>fs / 2</code>.</p></dd>
</dl>

## Returns

**result : dict**

| Key | Type | Description |
|---|---|---|
| `thd_percent` | float | THD through order $K$, in percent of the measured fundamental, where $K$ is `max_order`. |
| `amplitude_peak` | ndarray of float, shape (K,) | Single-sided peak amplitudes in order of increasing frequency. Element 0 is the fundamental at $f_0$. Element $h-1$ is the harmonic at $h f_0$. |

Peak amplitudes have the same units as `mic_samples`. For a recording in pascals, the peaks are in pascals. A common gain applied to the whole recording cancels in the THD ratio. The Goertzel result uses exactly `max_order`. When comparing it with `single_tone_thd`, check the highest order returned by that FFT-based function because it can extend its cutoff.

## Notes

### 1. The original Goertzel recurrence

Suppose the coefficients are $a_0,\ldots,a_N$ and the angle $\theta$ is known. Goertzel's 1958 problem is to evaluate two finite trigonometric sums for the same angle. Here $N$ is the index of the **last coefficient**. [1]

$$C=\sum_{k=0}^{N}a_k\cos(k\theta),\qquad S=\sum_{k=0}^{N}a_k\sin(k\theta).$$

Compute $2\cos\theta$ once. Start with $U_{N+2}=U_{N+1}=0$, and work backward from $k=N$ to $k=1$. Only two recurrence states are needed. [1]

$$U_k=a_k+2\cos(\theta)U_{k+1}-U_{k+2}.$$

$$C=a_0+U_1\cos\theta-U_2,\qquad S=U_1\sin\theta.$$

For a hand calculation with $N=3$, there are four coefficients. Start with $U_5=U_4=0$. The three updates are $U_3=a_3$, $U_2=a_2+2\cos(\theta)U_3$, and $U_1=a_1+2\cos(\theta)U_2-U_3$. The coefficient $a_0$ enters in the final expression for $C$.

### 2. From the two sums to one DFT coefficient

Let $M$ be the **number of microphone samples**, $x[0],\ldots,x[M-1]$. Here $j^2=-1$. For DFT bin $m$, set $\theta_m=2\pi m/M$. Expanding the forward DFT using Euler's formula gives [1, 2]

$$X[m]=\sum_{n=0}^{M-1}x[n]e^{-jn\theta_m}
=\sum_{n=0}^{M-1}x[n]\cos(n\theta_m)
-j\sum_{n=0}^{M-1}x[n]\sin(n\theta_m)=C-jS.$$

Use $a_k=x[k]$, $N=M-1$, and $\theta=\theta_m$ in the recurrence. The minus sign in $C-jS$ follows from the negative exponent in the forward transform. Restart the recurrence for each harmonic. A real FFT of the same samples provides an independent check at the selected bins. [1, 2]

### 3. From frequency in hertz to bin number

The spacing of an $M$-sample DFT at sample rate $f_s$ is $\Delta f=f_s/M$. A tone at $f$ Hz has angular frequency $2\pi f/f_s$ radians per sample. Matching this angle to the DFT angle gives [2]

$$\frac{2\pi m}{M}=\frac{2\pi f}{f_s},\qquad m=\frac{fM}{f_s}.$$

For harmonic $h$, use $f=hf_0$. Select a steady segment with a whole number of fundamental cycles so that $m_1=f_0 M/f_s$ and its multiples are integer bins. At 48 kHz, a one-second record has 1 Hz bin spacing, so 1 kHz is bin 1000. The half-second records in the public example have 2 Hz bin spacing, so the same tone is bin 500. The function checks this condition before computing the amplitudes.

### 4. From harmonic peak amplitudes to THD

For a real signal, a positive frequency strictly below Nyquist has a matching negative-frequency component. The one-sided peak amplitude at the $h$-th harmonic is [2, 3]

$$A_h=\frac{2|X[m_h]|}{M},\qquad m_h=\frac{hf_0M}{f_s}.$$

For a unit-peak 1 kHz sine starting at phase zero, sampled for one second at 48 kHz, $X[1000]\approx-24000j$. Its recovered peak is $2(24000)/48000=1$. The divisor is the **sample count** $M$ for any duration.

With the default `max_order=3`, include the second and third harmonics in the numerator and the measured fundamental in the denominator. For any chosen highest order $K$, extend the sum through $K$. The peak-to-RMS factor cancels between numerator and denominator. [4]

$$\mathrm{THD}_3(\%)=100\frac{\sqrt{A_2^2+A_3^2}}{A_1},\qquad
\mathrm{THD}_K(\%)=100\frac{\sqrt{\sum_{h=2}^{K}A_h^2}}{A_1}.$$

For the one-second signal with peak amplitudes $1.00$, $0.02$, and $0.01$ at 1, 2, and 3 kHz, Goertzel and the real FFT both recover those three amplitudes. The ratio is $\sqrt{0.02^2+0.01^2}/1.00$, giving **2.2361% THD at a 1 kHz input**.

The API raises `ValueError` for an invalid input, an off-bin segment, a harmonic at or above Nyquist, or a silent or numerically unresolved fundamental. Internally it scales the samples by their largest absolute value. On that scale the fundamental must exceed $16M\epsilon$, where $\epsilon$ is double-precision machine epsilon. The returned peaks are restored to the input units.

### 5. Reading a THD-versus-frequency curve

Each point uses a **different input tone** and one microphone segment. For a 100 Hz input, measure 100, 200, and 300 Hz to obtain the point at 100 Hz. For a 200 Hz input, measure 200, 400, and 600 Hz in the next segment to obtain the point at 200 Hz. Keep the highest order fixed so each point covers the same set of harmonic orders.

Zheng et al. plot THD (%) against excitation frequency in Fig. 6c, e, and g, with separate curves for different drive voltages. The example below gives one curve for one recorded speaker–room–microphone setup. The markers identify measured frequencies. The connecting line helps the reader follow the measurements. [4, 5]

## References

1. Gerald Goertzel (1958). “An Algorithm for the Evaluation of Finite Trigonometric Series.” *The American Mathematical Monthly*, 65(1), 34–35. [DOI](https://doi.org/10.2307/2310304).
2. NumPy Developers. NumPy reference. [Discrete Fourier Transform](https://numpy.org/doc/stable/reference/routines.fft.html#implementation-details) and [numpy.fft.fftfreq](https://numpy.org/doc/stable/reference/generated/numpy.fft.fftfreq.html).
3. MathWorks. MATLAB reference, single-sided amplitude spectrum. [fft](https://www.mathworks.com/help/matlab/ref/fft.html).
4. Qincheng Zheng et al. (2025). “SPL and THD improvement of a cantilever-diaphragm piezoelectric MEMS loudspeaker with Double-S actuators.” *Microsystems & Nanoengineering*, 11, article 167. See Eq. (1) and Fig. 6. [DOI](https://doi.org/10.1038/s41378-025-01031-0).
5. J. K. Nielsen, J. R. Jensen, S. H. Jensen and M. G. Christensen (2014). “The Single- and Multichannel Audio Recordings Database (SMARD).” *IWAENC*, Table 3, signal 6. [Paper](https://shares01.portal.aau.dk/smard/paper/smardPaperIwaenc2014.pdf) and [official dataset](https://www.es.aau.dk/research/audio-analysis-lab/smard/download).

## Examples

### Measure THD from 100 to 1000 Hz with SMARD

Use Aalborg University's **SMARD configuration 2000**, the directional loudspeaker and single microphone on channel 24. Select signal 6, the stepped single sinusoid. The recording is `2000_20140121-1125/sinus_tones_48kHz_ch24_single_mic.flac` inside the [official configuration archive](https://shares01.portal.aau.dk/smard/data/2000.zip). [5]

The ten tone steps occupy the first ten seconds. Checking the source loopback on channel 8 gives 100, 200, …, 1000 Hz in order. For step $i=0,\ldots,9$, use microphone samples from $(i+0.20)$ s inclusive to $(i+0.70)$ s exclusive. Each segment contains 24,000 samples. For example, the 1 kHz segment is `samples[441600:465600]`. Trimming each step avoids its onset and decay. The loopback identifies the stimulus frequency. The microphone samples supply the harmonic amplitudes.

#### Run on Windows

Download and extract the [Windows example kit](downloads/goertzel-thd-windows.zip). It includes the package, runner, requirements, and Python source. The [runner](downloads/run_smard.py) and [package wheel](downloads/pyacdete-0.1.4.dev0-py3-none-any.whl) are also available separately.

With 64-bit Python 3 installed, open PowerShell in the extracted folder containing `requirements.txt` and run the following commands. [Python for Windows](https://www.python.org/downloads/windows/)

```powershell
py -3 -m venv .venv
.\.venv\Scripts\python.exe -m pip install --index-url https://pypi.org/simple --timeout 90 -r requirements.txt
.\.venv\Scripts\python.exe .\run_smard.py
Invoke-Item .\results\thd_vs_frequency.png
```

The default command reads only the required microphone recording and the ZIP directory from Aalborg University. To use a previously downloaded `2000.zip` or its extracted microphone FLAC, pass the local file to `run_smard.py` as shown below.

```powershell
.\.venv\Scripts\python.exe .\run_smard.py "$HOME\Downloads\2000.zip"
```

#### Call the function directly

Run this Python code from the example folder using the same environment. `read_smard()` returns the microphone sample array and its sample rate.

```python
from run_smard import read_smard
from pyacdete.loudspeaker import single_tone_thd_goertzel

samples, fs = read_smard()
for step, f0 in enumerate(range(100, 1001, 100)):
    start = step * fs + fs // 5
    stop = start + fs // 2
    result = single_tone_thd_goertzel(samples[start:stop], fs, f0, max_order=3)
    print(f"{f0:4d} Hz    {result['thd_percent']:.6f}%")
```

The runner saves `results/thd_vs_frequency.csv` and `results/thd_vs_frequency.png`. The CSV includes the input frequency, sample rate, start and exclusive stop indices, all three peak amplitudes in normalized digital units, and THD in percent. The plot uses a linear horizontal frequency axis and a logarithmic vertical axis labelled in percent.

#### Recorded result on Windows

Each marker shows the THD measured from one microphone segment, with the second and third harmonics referenced to the fundamental in that segment. The largest value among these ten measurements is **2.247724% at 100 Hz**. The smallest is **0.024057% at 700 Hz**. At the next measured frequency, 800 Hz, THD rises to **0.377484%**.

<figure class="result-figure">
<img src="assets/smard-goertzel-thd.png" alt="THD peaks at 2.247724% at 100 Hz and reaches its lowest measured value, 0.024057%, at 700 Hz.">
<figcaption>THD through the third harmonic for SMARD configuration 2000, microphone channel 24. Each marker represents a half-second measurement at the indicated input frequency. The vertical axis shows THD in percent on a logarithmic scale.</figcaption>
</figure>

| Input fundamental (Hz) | THD through H3 (%) |
|---:|---:|
| 100 | 2.247724 |
| 200 | 0.894971 |
| 300 | 0.167491 |
| 400 | 0.140424 |
| 500 | 0.143389 |
| 600 | 0.057655 |
| 700 | 0.024057 |
| 800 | 0.377484 |
| 900 | 0.078469 |
| 1000 | 0.106912 |

[Download these ten Windows measurements as CSV](downloads/smard-goertzel-thd.csv).
