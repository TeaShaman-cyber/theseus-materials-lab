import unittest
import numpy as np
from dft90_native16 import DFT16
from qe_fft_contract import cft_1z90


class QEFFTContractTests(unittest.TestCase):
    def test_strided_forward_and_backward(self):
        rng=np.random.default_rng(48)
        nsl,ldz=7,96
        x=rng.normal(size=(nsl,ldz))+1j*rng.normal(size=(nsl,ldz))
        original=x.copy()
        for sign in (-1,1):
            out=np.full(x.shape,123+4j)
            op=DFT16(np.fft.fft)
            cft_1z90(x.ravel(),nsl,90,ldz,sign,out.ravel(),op)
            ref=np.fft.fft(x[:,:90],axis=1)/90 if sign<0 else np.fft.ifft(x[:,:90],axis=1)*90
            np.testing.assert_allclose(out[:,:90],ref,atol=1e-12)
            np.testing.assert_array_equal(out[:,90:],123+4j)
            np.testing.assert_array_equal(x,original)
            self.assertEqual(op.transforms,nsl*20)

    def test_empty_and_invalid(self):
        op=DFT16(np.fft.fft)
        cft_1z90(np.empty(0,complex),0,90,90,-2,np.empty(0,complex),op)
        self.assertEqual(op.transforms,0)
        with self.assertRaises(ValueError):
            cft_1z90(np.ones(90,complex),1,90,90,0,np.empty(90,complex),op)
        with self.assertRaises(ValueError):
            cft_1z90(np.ones(80,complex),1,80,80,1,np.empty(80,complex),op)
        x=np.ones(90,complex)
        with self.assertRaises(ValueError):
            cft_1z90(x,1,90,90,1,x,op)
