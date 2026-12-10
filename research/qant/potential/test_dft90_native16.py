import unittest
import numpy as np
from dft90_native16 import FFTPlan, DFT16, transform90


class DFT90Tests(unittest.TestCase):
    def test_native16_radix256(self):
        x=np.random.default_rng(42).normal(size=(3,256))+1j*np.arange(256)
        op=DFT16(np.fft.fft)
        np.testing.assert_allclose(FFTPlan(256,op).fft(x),np.fft.fft(x),rtol=1e-12,atol=1e-10)
        self.assertEqual(op.transforms,96)

    def test_decompositions_match_exact_reference(self):
        rng=np.random.default_rng(43)
        x=rng.normal(size=(7,90))+1j*rng.normal(size=(7,90))
        for method,count in [('bluestein',64),('hybrid6',30)]:
            op=DFT16(np.fft.fft)
            y=transform90(x,op,method)
            np.testing.assert_allclose(y,np.fft.fft(x),rtol=1e-12,atol=1e-10)
            self.assertEqual(op.transforms,count*len(x))

    def test_basis_and_inverse_identity(self):
        x=np.eye(90,dtype=complex)
        for method in ('bluestein','hybrid6'):
            op=DFT16(np.fft.fft,clip=True)
            y=transform90(x,op,method)
            np.testing.assert_allclose(y,np.fft.fft(x),atol=1e-11)
            np.testing.assert_allclose(transform90(y.conj(),op,method).conj()/90,x,atol=1e-11)

    def test_reject_invalid_primitive(self):
        with self.assertRaises(ValueError):
            DFT16(np.fft.fft)(np.ones((2,90)))

    def test_axis_batching_and_inverse(self):
        from dft90_native16 import transform_axis
        x=np.random.default_rng(44).normal(size=(3,90,5))+1j*np.arange(5)
        op=DFT16(np.fft.fft,clip=True)
        y=transform_axis(x,1,op,'hybrid6',batch_rows=4)
        np.testing.assert_allclose(y,np.fft.fft(x,axis=1,norm='ortho'),atol=1e-12)
        np.testing.assert_allclose(transform_axis(y,1,op,'hybrid6',inverse=True,batch_rows=7),x,atol=1e-12)
        self.assertEqual(op.transforms,2*15*30)

    def test_local_operator_preserves_grid_and_matches_fp64(self):
        from dft90_native16 import local_operator
        rng=np.random.default_rng(45)
        x=rng.normal(size=(90,90))+1j*rng.normal(size=(90,90))
        v=rng.normal(size=x.shape)
        op=DFT16(np.fft.fft)
        actual=local_operator(x,v,op,'hybrid6')
        expected=np.fft.fftn(v*np.fft.ifftn(x,norm='ortho'),norm='ortho')
        np.testing.assert_allclose(actual,expected,atol=1e-12)
        self.assertEqual(op.transforms,4*90*30)

    def test_bluestein9_folded_endpoint(self):
        from dft90_native16 import bluestein
        x=np.eye(9,dtype=complex)
        op=DFT16(np.fft.fft)
        np.testing.assert_allclose(bluestein(x,FFTPlan(16,op)),np.fft.fft(x),atol=1e-12)
        self.assertEqual(op.transforms,18)
        with self.assertRaises(ValueError):
            bluestein(np.ones((1,10)),FFTPlan(16,op))

    def test_prime_factor90(self):
        x=np.eye(90,dtype=complex)
        for method in ('hybrid9','prime9'):
            op=DFT16(np.fft.fft)
            y=transform90(x,op,method)
            np.testing.assert_allclose(y,np.fft.fft(x),atol=1e-12)
            self.assertEqual(op.transforms,1800)

    def test_pruned_projected_operator(self):
        from dft90_native16 import pruned_local_operator
        rng=np.random.default_rng(46)
        m=np.zeros((90,90),bool); m[:7,:9]=True
        x=np.zeros(m.shape,complex); x[m]=rng.normal(size=m.sum())+1j*rng.normal(size=m.sum())
        v=rng.normal(size=m.shape)
        op=DFT16(np.fft.fft)
        y=pruned_local_operator(x,v,m,op,'prime9')
        expected=np.fft.fftn(v*np.fft.ifftn(x,norm='ortho'),norm='ortho')*m
        np.testing.assert_allclose(y,expected,atol=1e-12)
        self.assertEqual(op.transforms,2*(9+90)*20)
        with self.assertRaises(ValueError):
            pruned_local_operator(x+1,v,m,op,'prime9')

    def test_fp32_pruned_pipeline(self):
        from dft90_native16 import pruned_local_operator
        rng=np.random.default_rng(47)
        x=np.zeros((90,90),complex); m=np.zeros(x.shape,bool); m[:7,:9]=True
        x[m]=rng.normal(size=m.sum())+1j*rng.normal(size=m.sum())
        v=rng.normal(size=x.shape)
        def native(z):
            self.assertEqual(z.dtype,np.complex64)
            return np.fft.fft(z)
        op=DFT16(native,digital_dtype=np.complex64)
        y=pruned_local_operator(x,v,m,op,'prime9')
        expected=np.fft.fftn(v*np.fft.ifftn(x,norm='ortho'),norm='ortho')*m
        self.assertEqual(y.dtype,np.complex64)
        self.assertLess(np.linalg.norm(y-expected)/np.linalg.norm(expected),2e-6)
        self.assertEqual(op.transforms,2*(9+90)*20)

    def test_digital_precision_contract(self):
        for dtype in (np.complex64,np.complex128):
            op=DFT16(np.fft.fft,digital_dtype=dtype)
            x=np.eye(90,dtype=complex)
            for method in ('hybrid6','hybrid9','prime9','bluestein'):
                y=transform90(x,op,method)
                self.assertEqual(y.dtype,dtype)
                np.testing.assert_allclose(y,np.fft.fft(x),atol=2e-6)
        with self.assertRaises(ValueError):
            DFT16(np.fft.fft,digital_dtype=np.float32)
