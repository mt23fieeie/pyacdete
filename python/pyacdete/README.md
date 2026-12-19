# Python Acoustic Device Testing

Install from this directory with `python -m pip install '.[smard]'`.

```python
from pyacdete.loudspeaker import h1_response
result = h1_response(x, y, fs, mode="both", threshold=0.9)
```

`x` and `y` are synchronized real one-dimensional reference and microphone
signals. The function plots coherence and the requested magnitude/phase
responses, exports CSV, and returns a dictionary of arrays. Close the plot
window to return. Set `save_path=None` to skip CSV export.

The H1 calculation core is copied unchanged from Yang's demo-aligned
`h1_api.py`. The package adds the `pyacdete.loudspeaker` import namespace.
No delay removal, channel normalization, smoothing, or resampling is applied.

Run `examples/test_smard.py` with the working directory set to the folder
containing `wgn_48kHz_ch8_DirLS.flac` and
`wgn_48kHz_ch24_single_mic.flac`.

The SMARD example estimates the reference-to-microphone measurement path.
Digital transfer magnitude is not dB SPL or an absolute sensitivity calibration.

## Synchronized swept-sine response

Use the played sweep or synchronized loopback as `x` and the recorded output as `y`. Keep a common time origin. Choose the signed gate in seconds to retain the fundamental and its decay.

```python
from pyacdete.loudspeaker import sss_response

result = sss_response(x, y, fs, band_hz=(200, 18000), gate_s=(-0.01, 0.25))
valid = result["valid"]
f, H = result["frequency_hz"][valid], result["frf"][valid]
```

See the [local Genelec example](examples/sss_response/README.md) for a reproducible run with `synchronized_sweep`, the public IR subset and signed response errors. Run the test suite with `python -m unittest discover -s tests`.
