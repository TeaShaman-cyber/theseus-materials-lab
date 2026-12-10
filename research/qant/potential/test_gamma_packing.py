import unittest

import numpy as np
from gamma_packing import balanced_pair, packed_operator, split_pair


class GammaTests(unittest.TestCase):
    def test_pair_identity(self):
        rng = np.random.default_rng(42)
        shape = (4,5,6)
        a,b = [np.fft.fftn(rng.normal(size=shape),norm="ortho") for _ in range(2)]
        v = rng.normal(size=shape)
        def op(x):
            return np.fft.fftn(v*np.fft.ifftn(x,norm="ortho"),norm="ortho")
        aa,bb = split_pair(op(a+1j*b))
        np.testing.assert_allclose(aa,op(a),atol=1e-14)
        np.testing.assert_allclose(bb,op(b),atol=1e-14)

    def test_balance_and_zero(self):
        rng = np.random.default_rng(44)
        x,y = [np.fft.fftn(rng.normal(size=(4,5,6))) for _ in range(2)]
        y *= .001
        a,b = balanced_pair(x,y,lambda z:2*z)
        np.testing.assert_allclose(a,2*x,atol=1e-13)
        np.testing.assert_allclose(b,2*y,atol=1e-13)
        a,b = balanced_pair(x,np.zeros_like(y),lambda z:2*z)
        np.testing.assert_array_equal(a,2*x)
        np.testing.assert_array_equal(b,0)

    def test_packed_rectangular_and_sign(self):
        rng = np.random.default_rng(43)
        x = rng.normal(size=(4,5,6))+1j*rng.normal(size=(4,5,6))
        v = rng.normal(size=x.shape)
        ref = np.fft.fftn(v*np.fft.ifftn(x,norm="ortho"),norm="ortho")
        y = packed_operator(x,v)
        self.assertEqual(y.shape,x.shape)
        self.assertLess(np.linalg.norm(y-ref)/np.linalg.norm(ref),.03)
        np.testing.assert_array_equal(packed_operator(x,np.zeros(x.shape)),0)


if __name__ == "__main__":
    unittest.main()
