import unittest

import numpy as np
from projected import apply_projected, crop_spectrum, difference_support, embed_spectrum


class ProjectedTests(unittest.TestCase):
    def test_crop_and_embed(self):
        a = np.arange(8**3).reshape((8,)*3)
        b = crop_spectrum(a, 6)
        self.assertEqual(b[5, 0, 0], a[7, 0, 0])
        self.assertEqual(b[3, 0, 0], a[5, 0, 0])
        c = embed_spectrum(b, 8)
        np.testing.assert_array_equal(crop_spectrum(c, 6), b)

    def test_difference_support(self):
        m = np.zeros((8,)*3, dtype=bool)
        m[0, 0, 0] = m[1, 0, 0] = m[7, 0, 0] = True
        support = difference_support(m)
        self.assertEqual(np.count_nonzero(support), 5)
        self.assertTrue(support[2, 0, 0])
        self.assertFalse(support[3, 0, 0])

    def test_projected_grid_equivalence(self):
        rng = np.random.default_rng(42)
        m = np.zeros((8,)*3, dtype=bool)
        for i in (0, 1, -1):
            m[i, 0, 0] = True
        v = rng.normal(size=m.shape)
        c = np.fft.fftn(v)/v.size
        x = (rng.normal(size=m.shape)+1j*rng.normal(size=m.shape))*m
        ref = apply_projected(x, v, m)
        small = crop_spectrum(c, 6)
        vs = (np.fft.ifftn(small)*small.size).real
        ms = crop_spectrum(m, 6)
        y = apply_projected(crop_spectrum(x, 6), vs, ms)
        np.testing.assert_allclose(embed_spectrum(y, 8), ref, atol=1e-14)


if __name__ == "__main__":
    unittest.main()
