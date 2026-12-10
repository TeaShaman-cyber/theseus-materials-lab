import unittest
import numpy as np
from global_spectral import SpectralCorrection, low_modes


class GlobalSpectralTests(unittest.TestCase):
    def test_exact_rows_and_nonincrease(self):
        rng=np.random.default_rng(42)
        shape=(5,6,7)
        m=rng.random(shape)>.3
        v=rng.normal(size=shape)
        x=rng.normal(size=m.sum())+1j*rng.normal(size=m.sum())
        a=np.zeros(shape,complex); a[m]=x
        ref=np.fft.fftn(v*np.fft.ifftn(a))[m]
        idx=np.array([0,5,12,17])
        op=SpectralCorrection(v,m,idx)
        y=ref+(.1+.2j)
        got=op.correct(x,y)
        np.testing.assert_allclose(got[idx],ref[idx],atol=1e-12)
        np.testing.assert_array_equal(got[np.setdiff1d(np.arange(x.size),idx)],y[np.setdiff1d(np.arange(x.size),idx)])
        self.assertLess(np.linalg.norm(got-ref),np.linalg.norm(y-ref))

    def test_low_modes_preserve_reflection_and_budget(self):
        m=np.ones((5,5,5),bool)
        from gamma_packing import reflection_indices
        j=reflection_indices(m)
        t=np.arange(m.sum(),dtype=float)
        ids=low_modes(t,j,16)
        self.assertLessEqual(len(ids),16)
        self.assertEqual(set(ids),set(j[ids]))
        self.assertIn(0,ids)

    def test_empty_and_bad_indices(self):
        m=np.ones((3,3,3),bool)
        x=np.ones(m.sum(),complex)
        np.testing.assert_array_equal(SpectralCorrection(np.ones(m.shape),m,[]).correct(x,2*x),2*x)
        with self.assertRaises(ValueError):
            SpectralCorrection(np.ones(m.shape),m,[m.sum()])
