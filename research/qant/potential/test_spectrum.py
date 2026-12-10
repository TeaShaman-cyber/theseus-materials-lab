import tempfile
import unittest
from pathlib import Path

import numpy as np
from spectrum import load_plot, spectrum_report


class SpectrumTests(unittest.TestCase):
    def test_native_plot_fortran_order_and_padding(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "plot.dat"
            p.write_text("test\n3 2 2 2 2 2 1 1\n0 1 0 0 0 0 0\n"
                         "1 0 0\n0 1 0\n0 0 1\n100 8 50 1\n"
                         "1  X  1.0\n1 0 0 0 1\n" +
                         " ".join(str(x) for x in range(12)) + "\n")
            a, info = load_plot(p)
            self.assertEqual(a.shape, (2, 2, 2))
            self.assertEqual(info["stored_shape"], [3, 2, 2])
            self.assertEqual(a[1, 0, 1], 7)
            self.assertEqual(a[0, 1, 0], 3)

    def test_sparse_exact_and_operator_bound(self):
        n = 8
        t = 2*np.pi*np.arange(n)/n
        v = 2 + np.cos(t[:, None, None]) + .25*np.sin(t[None, :, None]) + np.zeros((n,n,n))
        r = spectrum_report(v, [1, 3, 5])
        self.assertEqual(r["rows"][0]["retained"], 1)
        self.assertAlmostEqual(r["rows"][0]["max_error"], 1.25)
        self.assertLess(r["rows"][-1]["max_error"], 1e-14)
        for row in r["rows"]:
            self.assertLessEqual(row["max_error"], row["omitted_l1"] + 1e-13)
            self.assertLessEqual(row["operator_error_per_input_norm"], row["max_error"] + 1e-13)
            self.assertLess(row["imaginary_reconstruction_max"], 1e-14)

    def test_energy_fraction_can_hide_local_error(self):
        n = 32
        t = 2*np.pi*np.arange(n)/n
        v = 10*np.cos(t[:, None, None]) + np.zeros((n,)*3)
        v[0, 0, 0] += 1
        row = spectrum_report(v, [3])["rows"][0]
        self.assertGreater(row["retained_centered_energy"], .999999)
        self.assertGreater(row["max_error"], .99)
        self.assertLess(row["rms_error"], .006)
        c = np.fft.fftn(v)/v.size
        kept = np.zeros_like(c)
        for k in (0, 1, -1):
            kept[k, 0, 0] = c[k, 0, 0]
        delta = v - (np.fft.ifftn(kept)*v.size).real
        localized = np.zeros_like(v, dtype=complex)
        localized[np.unravel_index(np.argmax(np.abs(delta)), delta.shape)] = 1
        psi = np.fft.fftn(localized, norm="ortho")
        error = np.linalg.norm(np.fft.fftn(delta*np.fft.ifftn(psi, norm="ortho"), norm="ortho"))
        self.assertAlmostEqual(error, row["max_error"], places=12)


if __name__ == "__main__":
    unittest.main()
