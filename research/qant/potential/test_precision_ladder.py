import unittest

import numpy as np
from precision_ladder import fp32_local


class PrecisionTests(unittest.TestCase):
    def test_dtype_and_reference(self):
        rng = np.random.default_rng(42)
        m = rng.random((4,5,6)) > .5
        v = rng.normal(size=m.shape)
        x = rng.normal(size=m.sum())+1j*rng.normal(size=m.sum())
        grid = np.zeros(m.shape,dtype=complex)
        grid[m] = x
        ref = np.fft.fftn(v*np.fft.ifftn(grid,norm="ortho"),norm="ortho")[m]
        y = fp32_local(x,v,m)
        self.assertEqual(y.dtype,np.complex64)
        np.testing.assert_allclose(y,ref,rtol=3e-6,atol=1e-6)

    def test_constant_and_zero(self):
        m = np.ones((4,4,4),dtype=bool)
        x = np.arange(m.sum(),dtype=float)+1j
        np.testing.assert_allclose(fp32_local(x,np.full(m.shape,2.),m),2*x,atol=2e-5)
        np.testing.assert_array_equal(fp32_local(np.zeros_like(x),np.ones(m.shape),m),0)


if __name__ == "__main__":
    unittest.main()
