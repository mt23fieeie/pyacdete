"""Run with python -m unittest discover -s tests from python/pyacdete."""

import csv
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
from scipy.signal import fftconvolve

from pyacdete.loudspeaker import sss_response, synchronized_sweep
from pyacdete.sss_response import _sss_phase


class TestSSS(unittest.TestCase):
    def test_synchronization(self):
        x, L = synchronized_sweep(48000)
        self.assertEqual(L, 1.15)
        self.assertEqual(len(x), 381308)
        self.assertEqual(x[0], 0)
        self.assertEqual(x[-1], 0)
        self.assertLessEqual(np.max(abs(x)), 0.1)
        # The third harmonic of the phase has a constant advance L ln(3).
        t = 1.5
        phi = lambda s: 2 * np.pi * 20 * L * np.exp(s / L)
        self.assertAlmostEqual(3 * phi(t), phi(t + L * np.log(3)))
        self.assertAlmostEqual(x[72000], 0.1 * np.sin(phi(t)))

    def test_gain_delay_and_response_tail(self):
        fs = 48000
        x, _ = synchronized_sweep(fs, duration_s=2)
        y = np.pad(0.8 * x, (96, 0))
        r = sss_response(x, y, fs, band_hz=(100, 18000), return_ir=True)
        v = r["valid"]
        f = r["frequency_hz"][v]
        self.assertGreaterEqual(f[0], 100)
        self.assertLessEqual(f[-1], 18000)
        np.testing.assert_allclose(r["frf"][v], 0.8 * np.exp(-2j*np.pi*f*0.002),
                                   atol=2e-5)
        np.testing.assert_allclose(r["phase_deg"][v], -360 * f * 0.002, atol=0.002)
        np.testing.assert_allclose(r["magnitude_db"][v], 20*np.log10(0.8), atol=0.001)
        for key in ("frf", "phase_deg", "magnitude_db"):
            self.assertTrue(np.isnan(r[key][~v]).all())
        self.assertTrue(np.all(np.diff(r["time_s"]) > 0))
        self.assertAlmostEqual(r["time_s"][np.argmax(abs(r["gated_ir"]))], 0.002)

    def test_signed_time_odd_and_even_fft(self):
        for size in (5, 6):
            x = np.zeros(5)
            x[2] = 1
            y = np.zeros(size)
            y[0] = 0.5
            r = sss_response(x, y, 1000, gate_s=(-0.003, -0.001),
                             taper_s=0, return_ir=True, reg=1e-4)
            self.assertEqual(r["nfft"], size + 4)
            v = r["valid"]
            H = 0.5 * np.exp(2j*np.pi*r["frequency_hz"][v]*0.002) / (1 + 1e-4)
            np.testing.assert_allclose(r["frf"][v], H, atol=1e-13)
            self.assertAlmostEqual(r["time_s"][np.argmax(abs(r["gated_ir"]))], -0.002)

    def test_gate_rejects_reflection(self):
        fs = 16000
        x, _ = synchronized_sweep(fs, f2=7000, duration_s=1)
        h = np.zeros(353)
        h[[32, 352]] = (1, 0.45)
        y = fftconvolve(x, h)
        r = sss_response(x, y, fs, band_hz=(300, 6000),
                         gate_s=(-0.005, 0.015), taper_s=0.002)
        np.testing.assert_allclose(r["magnitude_db"][r["valid"]], 0, atol=0.01)

    def test_cubic_fundamental(self):
        x, L = synchronized_sweep(16000, f1=40, f2=2400, duration_s=2, peak=0.5)
        r = sss_response(x, x + 0.3*x**3, 16000, band_hz=(250, 2000),
                         gate_s=(-0.03, 0.03), return_ir=True)
        early = abs(r["time_s"] + L*np.log(3)) < 0.03
        self.assertGreater(abs(r["ir"][early]).max(), 1e-4)
        self.assertFalse(r["gated_ir"][early].any())
        expected = 20 * np.log10(1 + 0.3 * 0.75 * 0.5**2)
        np.testing.assert_allclose(r["magnitude_db"][r["valid"]], expected, atol=0.002)

    def test_phase_restarts_after_a_gap_or_zero(self):
        H = np.exp(1j*np.radians([170, -170, 0, -170, 170, 0, 20]))
        H[5] = 0
        valid = np.array([True, True, False, True, True, True, True])
        np.testing.assert_allclose(_sss_phase(H, valid),
                                   [170, 190, np.nan, -170, -190, np.nan, 20])

    def test_modes_support_and_csv(self):
        x = np.array([1., 1., 0., 0., 0.])
        y = np.pad(x, (0, 1))
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "sss.csv"
            for mode in ("phase", "magnitude", "both"):
                r = sss_response(x, y, 1000, mode=mode, gate_s=(-0.004, 0.004),
                                 taper_s=0, save_path=path)
                self.assertEqual("phase_deg" in r, mode != "magnitude")
                self.assertEqual("magnitude_db" in r, mode != "phase")
                self.assertNotIn("ir", r)
                self.assertFalse(r["valid"][-1])  # exact zero at Nyquist
                self.assertFalse(r["valid"][0])
                with path.open(newline="", encoding="utf-8") as stream:
                    rows = list(csv.DictReader(stream))
                self.assertEqual(len(rows), r["nfft"] // 2 + 1)
                self.assertEqual(rows[0]["valid"], "0")
                for key in ("phase_deg", "magnitude_db"):
                    self.assertEqual(key in rows[0], key in r)
                    if key in r:
                        self.assertEqual(rows[-1][key], "")
                        self.assertAlmostEqual(float(rows[1][key]), r[key][1])

    def test_optional_plot(self):
        import matplotlib.pyplot as plt
        x, _ = synchronized_sweep(8000, f2=3000, duration_s=1)
        with patch("matplotlib.pyplot.show") as show:
            sss_response(x, x, 8000, mode="phase")
            show.assert_not_called()
            sss_response(x, x, 8000, mode="phase", plot=True)
            show.assert_called_once()
            plt.close(plt.gcf())

    def test_bad_parameters(self):
        x, _ = synchronized_sweep(48000, duration_s=1)
        for bad in ([], [1], [1, 1], [0, np.nan], [0, np.inf], [1, 2j], [[1, 2]]):
            with self.assertRaises(ValueError):
                sss_response(bad, x, 48000)
            with self.assertRaises(ValueError):
                sss_response(x, bad, 48000)
        for fs in (0, -1, True, np.nan, np.inf, "48k", 10**400):
            with self.assertRaises(ValueError):
                sss_response(x, x, fs)
        for params in (dict(gate_s=(1, -1)), dict(gate_s=(0, 100)),
                       dict(gate_s=(0, 0.1, 1)), dict(taper_s=-1), dict(taper_s=0.1),
                       dict(reg=0), dict(reg=np.nan), dict(reg=0.001), dict(plot=1),
                       dict(mode="gain"), dict(band_hz=(20, 25000)),
                       dict(band_hz=(0, 0.001)), dict(return_ir="yes")):
            with self.subTest(params=params), self.assertRaises(ValueError):
                sss_response(x, x, 48000, **params)
        for params in (dict(f1=0), dict(f2=24000), dict(f2=10), dict(fade_s=-1),
                       dict(peak=0), dict(duration_s=0.001), dict(fade_s=8)):
            with self.assertRaises(ValueError):
                synchronized_sweep(48000, **params)


if __name__ == "__main__":
    unittest.main()
