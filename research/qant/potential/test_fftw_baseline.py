import unittest

import numpy as np
from fftw_baseline import PlannedLocal


class FFTWTests(unittest.TestCase):
    def test_projected_and_repeated(self):
        rng = np.random.default_rng(42)
        shape = (4,5,6)
        mask = rng.random(shape) > .5
        v = rng.normal(size=shape)
        with PlannedLocal(v,mask,threads=1) as op:
            for _ in range(3):
                x = rng.normal(size=mask.sum())+1j*rng.normal(size=mask.sum())
                grid = np.zeros(shape,dtype=complex)
                grid[mask] = x
                ref = np.fft.fftn(v*np.fft.ifftn(grid,norm="ortho"),norm="ortho")[mask]
                np.testing.assert_allclose(op(x),ref,atol=1e-13)
        with self.assertRaises(RuntimeError):
            op(x)

    def test_bad_shape(self):
        with self.assertRaises(ValueError):
            PlannedLocal(np.ones((4,4,4)),np.ones((4,4),dtype=bool),1)


if __name__ == "__main__":
    unittest.main()
