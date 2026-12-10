import unittest
import numpy as np
from dft90_native16 import DFT16, transform90
from preplanned_native16 import PrimePlan, PrunedPlan


class PreplannedTests(unittest.TestCase):
    def test_prime_plan_full_and_tail(self):
        rng=np.random.default_rng(50)
        for dtype,tol in [(np.complex64,3e-6),(np.complex128,1e-12)]:
            op=DFT16(np.fft.fft,digital_dtype=dtype)
            plan=PrimePlan(op,32)
            for n in (32,7,1,32):
                x=rng.normal(size=(n,90))+1j*rng.normal(size=(n,90))
                y=plan(x)
                self.assertEqual(y.dtype,dtype)
                np.testing.assert_allclose(y,transform90(x,op,'prime9'),atol=tol,rtol=tol)

    def test_compact_plan_repeat_and_reference(self):
        rng=np.random.default_rng(51)
        m=np.zeros((90,90),bool);m[:7,:9]=True
        w=rng.normal(size=m.shape)
        op=DFT16(np.fft.fft)
        plan=PrunedPlan(w,m,op,batch_rows=32)
        for _ in range(3):
            x=rng.normal(size=m.sum())+1j*rng.normal(size=m.sum())
            z=np.zeros(m.shape,complex);z[m]=x
            ref=np.fft.fftn(w*np.fft.ifftn(z,norm='ortho'),norm='ortho')[m]
            np.testing.assert_allclose(plan(x),ref,atol=1e-12)
        self.assertEqual(op.transforms,3*2*(9+90)*20)
        with self.assertRaises(ValueError):
            plan(np.ones(1))

    def test_compact_transitions_asymmetric_support(self):
        from preplanned_native16 import CompactPlan
        rng=np.random.default_rng(52)
        m=np.zeros((90,90,90),bool)
        m[1:4,2:7,3:9]=True
        m[15,20,30]=True
        w=rng.normal(size=m.shape)
        op=DFT16(np.fft.fft)
        plan=CompactPlan(w,m,op,batch_rows=128)
        for _ in range(2):
            x=rng.normal(size=m.sum())+1j*rng.normal(size=m.sum())
            z=np.zeros(m.shape,complex);z[m]=x
            ref=np.fft.fftn(w*np.fft.ifftn(z,norm='ortho'),norm='ortho')[m]
            np.testing.assert_allclose(plan(x),ref,atol=1e-12)
        self.assertEqual(op.transforms,2*2*sum(plan.line_counts)*20)
