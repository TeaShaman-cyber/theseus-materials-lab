import unittest
import numpy as np
from fftw_sticks import PlannedSticks


class FFTWStickTests(unittest.TestCase):
    def test_projected_and_reuse(self):
        rng=np.random.default_rng(49)
        shape=(8,10,12)
        m=np.zeros(shape,bool);m[:3,:4,:5]=True
        w=rng.normal(size=shape)
        with PlannedSticks(w,m,1) as op:
            self.assertEqual(op.line_counts,(20,40,80))
            for _ in range(3):
                x=rng.normal(size=m.sum())+1j*rng.normal(size=m.sum())
                z=np.zeros(shape,complex);z[m]=x
                ref=np.fft.fftn(w*np.fft.ifftn(z))[m]
                np.testing.assert_allclose(op(x),ref,atol=1e-12)
        with self.assertRaises(RuntimeError):
            op(x)

    def test_empty_support(self):
        with self.assertRaises(ValueError):
            PlannedSticks(np.ones((4,4,4)),np.zeros((4,4,4),bool),1)
