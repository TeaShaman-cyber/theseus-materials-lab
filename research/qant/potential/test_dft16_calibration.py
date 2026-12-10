import unittest
import numpy as np
from dft16_calibration import Calibration


class CalibrationTests(unittest.TestCase):
    def test_fixed_complex_gain_and_cross_talk(self):
        rng=np.random.default_rng(42)
        x=rng.normal(size=(32,16))+1j*rng.normal(size=(32,16))
        gain=1+.02*np.exp(2j*np.pi*np.arange(16)/16)
        def backend(z):
            y=np.fft.fft(z)
            return gain*y+.01*np.roll(y,1,axis=-1)
        c=Calibration(backend)
        ref=np.fft.fft(x)
        raw=backend(x)
        np.testing.assert_allclose(c.correct(raw,'full'),ref,atol=1e-12)
        self.assertLess(np.linalg.norm(c.correct(raw,'diagonal')-ref),np.linalg.norm(raw-ref))

    def test_singular_calibration_rejected(self):
        with self.assertRaises(ValueError):
            Calibration(lambda z:np.zeros_like(z))

    def test_identity(self):
        x=np.eye(16,dtype=complex)
        c=Calibration(np.fft.fft)
        for mode in ('diagonal','full'):
            np.testing.assert_allclose(c.correct(x,mode),x,atol=1e-13)
