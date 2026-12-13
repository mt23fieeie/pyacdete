# pyacdete.loudspeaker.gcc_phat_delay

```python
gcc_phat_delay(x, y, fs, *, return_correlation=False)
```

Estimate the **loopback-to-microphone delay** by generalized cross-correlation with the phase transform (GCC-PHAT). The function normalizes the cross-spectrum by its magnitude, transforms it back to the lag domain and locates the largest signed peak. A positive delay means the microphone signal arrives later. [1]

Available in the `pyacdete 0.1.5.dev0` preview. The [SMARD example](#examples) compares the result with [ordinary cross-correlation](cross-correlation-delay.html).

## Parameters

<dl class="api-fields">
<dt id="param-x"><code>x</code><span class="type">array_like, shape (N,)</span></dt>
<dd><p>Electrical loopback reference. Supply one real channel with at least two finite samples and some variation.</p></dd>
<dt id="param-y"><code>y</code><span class="type">array_like, shape (N,)</span></dt>
<dd><p>Microphone signal with the same length and sample rate as <code>x</code>. Use the same acquisition window for both channels so that sample zero represents the same instant. The samples must be real, finite and varying.</p></dd>
<dt id="param-fs"><code>fs</code><span class="type">float</span></dt>
<dd><p>Positive, finite sampling rate in Hz, shared by both recordings.</p></dd>
<dt id="param-return-correlation"><code>return_correlation</code><span class="type">bool, optional</span></dt>
<dd><p>Set to <code>True</code> to include the signed lag axis and GCC-PHAT curve. The default is <code>False</code>.</p></dd>
</dl>

## Returns

**result : dict**

| Key | Type | Description |
|---|---|---|
| `delay_samples` | int | Lag of the largest signed value. A negative lag means `y` arrives earlier than `x`. Ties use the smallest lag. |
| `delay_seconds` | float | `delay_samples / fs`, in seconds. |
| `lags_samples` | ndarray of int, shape (2N − 1,) | Lags from −(N − 1) to N − 1, returned when `return_correlation=True`. |
| `correlation` | ndarray of float, shape (2N − 1,) | PHAT-weighted correlation in the same order as `lags_samples`, returned when `return_correlation=True`. |

The function raises `ValueError` for invalid inputs, an unusable cross-spectrum or a flat correlation curve.

## Notes

### 1. Two filters and the delay model

Pass the two observed signals through linear time-invariant filters with frequency responses $H_1$ and $H_2$. Denote their outputs by $y_1$ and $y_2$. [1, Eqs. (5)–(6)]

$$
\begin{aligned}
x_1(t)&\longrightarrow\boxed{H_1(f)}\longrightarrow y_1(t)\\
x_2(t)&\longrightarrow\boxed{H_2(f)}\longrightarrow y_2(t)
\end{aligned}
$$

Use the lag convention $R_{uv}(\tau)=\mathbb E[u(t)v^*(t-\tau)]$. Write $G_{uv}$ for its Fourier transform with kernel $e^{-j2\pi f\tau}$. The star denotes complex conjugation. The second filter is conjugated because the second channel is conjugated in the cross-spectrum.

$$
\begin{aligned}
G_{y_1y_2}(f)
&=H_1(f)H_2^*(f)G_{x_1x_2}(f),\\
\psi_g(f)&=H_1(f)H_2^*(f).
\end{aligned}
$$

The generalized cross-correlation is the inverse transform of this weighted cross-spectrum.

$$
\begin{aligned}
R^{(g)}_{y_1y_2}(\tau)
&=\mathcal F^{-1}\{G_{y_1y_2}(f)\}(\tau)\\
&=\mathcal F^{-1}\{\psi_g(f)G_{x_1x_2}(f)\}(\tau).
\end{aligned}
$$

To see where the delay enters, use the two-channel model of Knapp and Carter with real gain $\alpha>0$ and $s_2(t)=s_1(t+D)$. [1, Eqs. (1), (2), (7)]

$$
\begin{aligned}
x_1(t)&=s_1(t)+n_1(t),\\
x_2(t)&=\alpha s_2(t)+n_2(t)\\
&=\alpha s_1(t+D)+n_2(t).
\end{aligned}
$$

**Channel order.** For $D>0$, $x_2$ leads $x_1$. In this API, the reference `x` corresponds to $x_2$ and the microphone `y` to $x_1$. The symbols $y_1,y_2$ above refer only to the filter outputs.

Assume zero-mean, jointly wide-sense stationary signals. The source is uncorrelated with each noise process at every lag, so the two signal–noise terms vanish. Substituting $x_2(t-\tau)$ gives $s_1(t-\tau+D)=s_1(t-(\tau-D))$ in the source term. Thus

$$
\begin{aligned}
R_{x_1x_2}(\tau)
&=\alpha\,\mathbb E[s_1(t)s_1^*(t-\tau+D)]+R_{n_1n_2}(\tau)\\
&=\alpha R_{s_1s_1}(\tau-D)+R_{n_1n_2}(\tau).
\end{aligned}
$$

### 2. Cross-spectrum and its magnitude

The Fourier shift theorem turns the shift $\tau-D$ into a **negative** phase slope. Substituting $u=\tau-D$ in the transform yields

$$
\begin{aligned}
\mathcal F\{R_{s_1s_1}(\tau-D)\}(f)
&=\int_{-\infty}^{\infty}R_{s_1s_1}(u)e^{-j2\pi f(u+D)}\,du\\
&=G_{s_1s_1}(f)e^{-j2\pi fD}.
\end{aligned}
$$

Transforming both terms of the input correlation gives [1, Eq. (8)]

$$
G_{x_1x_2}(f)=\alpha G_{s_1s_1}(f)e^{-j2\pi fD}+G_{n_1n_2}(f).
$$

Now assume the two noise processes are also mutually uncorrelated at every lag. Then $G_{n_1n_2}(f)=0$. Since the source power spectral density $G_{s_1s_1}(f)$ is real and nonnegative, $\alpha>0$ and $|e^{-j2\pi fD}|=1$, we obtain [1, Eq. (21)]

$$
\begin{aligned}
G_{x_1x_2}(f)&=\alpha G_{s_1s_1}(f)e^{-j2\pi fD},\\
|G_{x_1x_2}(f)|&=\alpha G_{s_1s_1}(f).
\end{aligned}
$$

### 3. PHAT normalization and the phase of the delay

PHAT chooses $\psi_p(f)=1/|G_{x_1x_2}(f)|$ wherever the cross-spectrum is nonzero. In the ideal case $\widehat G_{x_1x_2}(f)=G_{x_1x_2}(f)$. Substituting the two expressions from step 2 cancels the source spectrum and gain. [1, Eqs. (19)–(22)]

$$
\begin{aligned}
\frac{\widehat G_{x_1x_2}(f)}{|G_{x_1x_2}(f)|}
&=\frac{G_{x_1x_2}(f)}{\alpha G_{s_1s_1}(f)}\\[4pt]
&=\frac{\alpha G_{s_1s_1}(f)e^{-j2\pi fD}}
        {\alpha G_{s_1s_1}(f)}\\[4pt]
&=e^{-j2\pi fD}=e^{j\theta(f)}.
\end{aligned}
$$

The result has unit magnitude and phase $\theta(f)\equiv-2\pi fD\pmod{2\pi}$. At a frequency with zero cross-spectrum, the phase is undefined.

**Sign check.** Equation (22) on p. 322 of [1] prints a positive exponent. With the channel order in step 1, the negative exponent in Eq. (8) gives a peak at $+D$ under the inverse transform in Eq. (20). A positive exponent would place it at $-D$.

### 4. From the inverse transform to the delay peak

With the PHAT weight, the generalized correlation becomes $R^{(p)}_{y_1y_2}$. If the ideal phase ramp extends over the full frequency axis, its inverse transform is a shifted Dirac impulse. [1, Eqs. (20), (23)]

$$
\begin{aligned}
R^{(p)}_{y_1y_2}(\tau)
&=\mathcal F^{-1}\!\left\{\frac{G_{x_1x_2}(f)}{|G_{x_1x_2}(f)|}\right\}(\tau)\\[3pt]
&=\int_{-\infty}^{\infty}e^{-j2\pi fD}e^{j2\pi f\tau}\,df\\
&=\int_{-\infty}^{\infty}e^{j2\pi f(\tau-D)}\,df\\
&=\delta(\tau-D).
\end{aligned}
$$

The delay is the lag at which the phases align. At $\tau=D$ the two exponents cancel at every frequency. A finite recording has limited bandwidth and usually produces a peak of finite width. Reflections can create competing peaks, and the strongest arrival can occur after the direct sound.

#### How the function computes the lag

The implementation subtracts each channel's mean and zero-pads both signals to $L=2N-1$ samples. Let $X[k]$ and $Y[k]$ be the transforms of the centered reference and microphone samples. Their order follows `correlate(y, x)`. The denominator has a floor to avoid dividing by zero. [2, 3]

$$
\begin{aligned}
G[k]&=Y[k]X^*[k],\\
P[k]&=\frac{G[k]}{\max(|G[k]|,10^{-12})}.
\end{aligned}
$$

The code passes the odd length $L$ explicitly to `irfft`, then uses `fftshift` to put zero lag at index $N-1$. The resulting curve $r[\ell]$ is indexed here by signed lag. [4]

$$
\widehat{\ell}=\underset{-(N-1)\le\ell\le N-1}{\arg\max}\ r[\ell],
\qquad
\widehat D=\frac{\widehat{\ell}}{f_s}.
$$

The peak search uses the signed curve, without taking its absolute value. The estimate is an integer number of samples. It describes the measured path from loopback to microphone, which can include device latency and acoustic propagation.

## References

1. C. H. Knapp and G. C. Carter. [The generalized correlation method for estimation of time delay](https://doi.org/10.1109/TASSP.1976.1162830). *IEEE Transactions on Acoustics, Speech, and Signal Processing*, 24(4), 320–327, 1976. See pp. 320–322.
2. SciPy. [Cross-correlation and signed lags](https://docs.scipy.org/doc/scipy/reference/generated/scipy.signal.correlate.html).
3. SciPy. [Cross-spectral density and the conjugation convention](https://docs.scipy.org/doc/scipy/reference/generated/scipy.signal.csd.html).
4. SciPy. [Inverse real Fourier transform and odd output lengths](https://docs.scipy.org/doc/scipy/reference/generated/scipy.fft.irfft.html).
5. J. K. Nielsen, J. R. Jensen, S. H. Jensen and M. G. Christensen. [The Single- and Multichannel Audio Recordings Database (SMARD)](https://shares01.portal.aau.dk/smard/paper/smardPaperIwaenc2014.pdf). *IWAENC*, 2014. See [Aalborg University's recordings](https://www.es.aau.dk/research/audio-analysis-lab/smard/download).

## Examples

### Check the sign with a known delay

Delay a zero-mean pulse pair by three samples. At 48 kHz the expected delay is 62.5 microseconds. Swapping the channels reverses the sign.

```python
import numpy as np
from pyacdete.loudspeaker import gcc_phat_delay

x = np.zeros(32)
x[5:7] = [1, -1]
y = np.pad(x[:-3], (3, 0))
print(gcc_phat_delay(x, y, 48000))
print(gcc_phat_delay(y, x, 48000)["delay_samples"])
```

```text
{'delay_samples': 3, 'delay_seconds': 6.25e-05}
-3
```

### Compare both methods on SMARD configuration 2000

Use the simultaneous white Gaussian noise recordings in `2000_20140121-1125`. Channel 8 is the electrical loopback (`wgn_48kHz_ch8_DirLS.flac`) and channel 24 is the single microphone (`wgn_48kHz_ch24_single_mic.flac`). Each channel has 576,000 samples at 48 kHz. [5]

#### Run on Windows

Download the [package wheel](downloads/pyacdete-0.1.5.dev0-py3-none-any.whl) and [example script](downloads/run_smard_gcc_phat.py) to one folder. Open PowerShell there and use a 64-bit Python installation.

```powershell
py -3 -m venv .venv
.\.venv\Scripts\python.exe -m pip install ".\pyacdete-0.1.5.dev0-py3-none-any.whl[smard]" remotezip
.\.venv\Scripts\python.exe .\run_smard_gcc_phat.py
Invoke-Item .\results\delay_comparison.png
```

The script requests only the required files and ZIP directory from Aalborg University. To use a local copy of the [configuration 2000 archive](https://shares01.portal.aau.dk/smard/data/2000.zip), add the path to `2000.zip` or its extracted folder after the script name.

#### Recorded result

Both methods find the peak at $+432$ samples on the full 12-second record. The two vertical scales differ because only GCC-PHAT normalizes the cross-spectrum.

$$
\widehat D=\frac{432}{48000}\,\mathrm{s}=+9.000\,\mathrm{ms}.
$$

<figure class="result-figure">
<a href="assets/smard-gcc-phat-delay.png"><img src="assets/smard-gcc-phat-delay.png" alt="GCC-PHAT and ordinary cross-correlation both peak at positive 9 milliseconds on SMARD configuration 2000." width="1600" height="1040"></a>
<figcaption>Both searches use the full lag range. The plots show −5 to +14 ms around the peak.</figcaption>
</figure>

The [window results](downloads/smard-gcc-phat-delay.csv) include the full record and twelve one-second windows. The first eleven windows agree at +432 samples. During the last second the reference falls to about −101.2 dBFS. GCC-PHAT peaks at +1,212 samples and ordinary correlation at +15,390 samples. A peak alone cannot establish a reliable delay when the reference is this weak.
