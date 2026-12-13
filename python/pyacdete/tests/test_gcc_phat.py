"""Regression checks for the lag and phase conventions in the GCC-PHAT reference."""

import unittest
from unittest.mock import patch

import numpy as np

from pyacdete.loudspeaker import gcc_phat_delay


class TestGCCPHAT(unittest.TestCase):
    def test_direction_and_units(self):
        x = np.zeros(32)
        x[5:7] = [1, -1]
        y = np.pad(x[:-3], (3, 0))
        for a, b, lag in [(x, y, 3), (y, x, -3), (x, x, 0)]:
            with self.subTest(lag=lag):
                self.assertEqual(gcc_phat_delay(a, b, 48000),
                                 dict(delay_samples=lag, delay_seconds=lag/48000))

    def test_two_sided_transform(self):
        rng = np.random.default_rng(22)
        for size in (15, 16, 129):
            x, y = rng.standard_normal((2, size))
            L = 2*size - 1
            expected_lags = np.arange(1-size, size)
            # Use the full complex transform and index the inverse by signed lag.
            X = np.fft.fft(x-x.mean(), n=L)
            Y = np.fft.fft(y-y.mean(), n=L)
            G = Y*X.conj()
            r = np.fft.ifft(G/np.maximum(abs(G), 1e-12)).real[expected_lags]
            result = gcc_phat_delay(x, y, 48000, return_correlation=True)
            np.testing.assert_array_equal(result["lags_samples"], expected_lags)
            np.testing.assert_allclose(result["correlation"], r, atol=1e-12)
            self.assertEqual(result["delay_samples"], expected_lags[np.argmax(r)])

    def test_gain_and_constant_offset(self):
        x = np.zeros(512)
        x[:2] = [1, -1]
        y = np.pad(x[:-432], (432, 0))
        self.assertEqual(gcc_phat_delay(x+4, 0.5*y-3, 48000)["delay_samples"], 432)

    def test_signed_peak(self):
        # The dominant negative zero-lag peak is excluded by signed maximization.
        r = gcc_phat_delay([1, -1], [-1, 1], 48000, return_correlation=True)
        self.assertIn(r["delay_samples"], (-1, 1))
        self.assertEqual(np.argmax(abs(r["correlation"])), 1)

    def test_exact_tie(self):
        # Inject an exact tie. FFT roundoff can separate theoretical ties.
        with patch("pyacdete.gcc_phat.irfft", return_value=np.array([-0.5, 0.25, 0.25])):
            r = gcc_phat_delay([1, -1], [-1, 1], 48000)
        self.assertEqual(r["delay_samples"], -1)

    def test_invalid_inputs(self):
        x = [0, 1]
        for y in ([], [1], [1, 1], [0, 1, 2], [0, np.nan], [1, np.inf], [1, 2j], [[1, 2]]):
            with self.assertRaises(ValueError):
                gcc_phat_delay(x, y, 48000)
        for fs in (0, -1, True, "48000", np.nan, np.inf, 10**400):
            with self.assertRaises(ValueError):
                gcc_phat_delay(x, x, fs)
        with self.assertRaises(ValueError):
            gcc_phat_delay(x, x, 48000, return_correlation="False")


if __name__ == "__main__":
    unittest.main()
