import unittest
import numpy as np
from dft16_symmetry import shift_average, error_summary


class DFT16SymmetryTests(unittest.TestCase):
    def test_exact_dft_is_fixed_by_all_shift_averages(self):
        x=np.random.default_rng(42).normal(size=(7,16))+1j*np.arange(16)
        for k in (1,2,4,8,16):
            np.testing.assert_allclose(shift_average(x,np.fft.fft,k),np.fft.fft(x),atol=2e-13)

    def test_full_average_removes_offdiagonal_not_gain(self):
        rng=np.random.default_rng(43)
        c=np.eye(16,dtype=complex)*1.02
        c[2,5]=.3j
        c[1,9]=.1
        x=rng.normal(size=(8,16))+1j*rng.normal(size=(8,16))
        op=lambda z:np.fft.fft(z)@c.T
        y=shift_average(x,op,16)
        np.testing.assert_allclose(y,1.02*np.fft.fft(x),atol=1e-13)
        # Half-turn subgroup cancels odd differences, not even ones.
        expected=c.copy(); expected[2,5]=0
        np.testing.assert_allclose(shift_average(x,op,2),np.fft.fft(x)@expected.T,atol=1e-13)

    def test_error_metric_and_invalid_subgroup(self):
        x=np.ones((2,16))
        self.assertAlmostEqual(error_summary(2*x,x)['median'],1.)
        with self.assertRaises(ValueError):
            shift_average(x,np.fft.fft,3)

    def test_guarded_projection_exact_and_near_symmetry(self):
        from dft16_symmetry import guarded_parity
        rng=np.random.default_rng(44)
        z=rng.normal(size=(8,8))+1j*rng.normal(size=(8,8))
        x=np.concatenate((z,z),axis=-1)
        x[4:,8:]*=-1
        ref=np.fft.fft(x)
        noise=np.ones_like(ref)*.1
        y=ref+noise
        projected,accepted=guarded_parity(x,y)
        self.assertTrue(accepted.all())
        self.assertTrue(np.all(np.linalg.norm(projected-ref,axis=-1)<np.linalg.norm(y-ref,axis=-1)))
        # Near symmetry: a correct weak component must not be discarded.
        x+=1e-3*(rng.normal(size=x.shape)+1j*rng.normal(size=x.shape))
        ref=np.fft.fft(x)
        projected,accepted=guarded_parity(x,ref)
        self.assertFalse(accepted.any())
        np.testing.assert_array_equal(projected,ref)

    def test_guard_guarantees_nonincrease_for_arbitrary_outputs(self):
        from dft16_symmetry import guarded_parity
        rng=np.random.default_rng(45)
        x=rng.normal(size=(1024,16))+1j*rng.normal(size=(1024,16))
        ref=np.fft.fft(x)
        y=ref+10*(rng.normal(size=x.shape)+1j*rng.normal(size=x.shape))
        projected,accepted=guarded_parity(x,y)
        self.assertTrue(accepted.any())
        self.assertTrue(np.all(np.linalg.norm(projected-ref,axis=-1)<=np.linalg.norm(y-ref,axis=-1)+1e-12))

    def test_sector_clipping_guarantee_and_weak_component(self):
        from dft16_symmetry import clip_parity_norms
        rng=np.random.default_rng(46)
        z=rng.normal(size=(1024,8))+1j*rng.normal(size=(1024,8))
        x=np.concatenate((z,z),axis=-1)
        x+=1e-3*(rng.normal(size=x.shape)+1j*rng.normal(size=x.shape))
        ref=np.fft.fft(x)
        y=ref.copy(); y[:,1::2]*=1.5
        out,changed=clip_parity_norms(x,y)
        self.assertTrue(changed.all())
        np.testing.assert_allclose(out,ref,atol=1e-12)
        np.testing.assert_allclose(clip_parity_norms(x,ref)[0],ref,atol=1e-12)
        arbitrary=ref+10*(rng.normal(size=x.shape)+1j*rng.normal(size=x.shape))
        out,_=clip_parity_norms(x,arbitrary)
        self.assertTrue(np.all(np.linalg.norm(out-ref,axis=-1)<=np.linalg.norm(arbitrary-ref,axis=-1)+1e-12))
        zero=np.zeros((1,16),complex)
        np.testing.assert_array_equal(clip_parity_norms(zero,np.ones_like(zero))[0],zero)
