"""Independent public API numerical tests; no raw driver or hardware probing."""
import json
import statistics
import unittest

import ml_dtypes as md
import numpy as np
from benchmark import relative_error, timed
from precision import product_reference
from qant_native_computing_toolkit import native


class Contracts(unittest.TestCase):
    def test_linear_sequential_rounding(self):
        rng = np.random.default_rng(3301)
        for b, n, m in ((2, 3, 5), (5, 120, 11), (8, 240, 13)):
            x = rng.normal(size=(b, n)).astype(md.bfloat16)
            w = rng.normal(size=(m, n)).astype(md.bfloat16)
            q = native.linear_fprop(x, w)
            np.testing.assert_array_equal(q.astype(np.float32),
                                          product_reference(x, w, md.bfloat16).astype(np.float32))

    def test_linear_cancellation(self):
        x = np.array([[256., 1., -256.], [1., 1., 1.]], dtype=md.bfloat16)
        w = np.array([[256., 1., 256.], [1., 1., 1.]], dtype=md.bfloat16)
        np.testing.assert_array_equal(native.linear_fprop(x, w).astype(np.float32),
                                      product_reference(x, w, md.bfloat16).astype(np.float32))

    def test_linear_shape_contract(self):
        with self.assertRaises(ValueError):
            native.linear_fprop(np.ones((2, 3), dtype=md.bfloat16), np.ones((2, 4), dtype=md.bfloat16))
        x = np.ones((2, 3, 5), dtype=md.bfloat16)
        w = np.ones((4, 5), dtype=md.bfloat16)
        result = native.linear_fprop(x, w)
        self.assertEqual(result.shape, (2, 3, 4))
        np.testing.assert_array_equal(result.astype(float), np.full((2, 3, 4), 5.))

    def test_dft_empty_and_scalar(self):
        x = np.empty((0, 8), dtype=md.bcomplex32)
        self.assertEqual(native.dft(x).shape, x.shape)
        with self.assertRaises(ValueError):
            native.dft(np.array(1+2j, dtype=md.bcomplex32))

    def test_dft_axes_and_rows(self):
        rng = np.random.default_rng(3302)
        for n in (3, 7, 120, 128, 256, 1024):
            x = (rng.normal(size=(2, 3, n)) + 1j*rng.normal(size=(2, 3, n))).astype(md.bcomplex32)
            x = x[..., ::-1]  # public DFT wrapper documents arbitrary leading batch dimensions
            a = native.dft(x).astype(np.complex128)
            r = np.fft.fft(x.astype(np.complex128), axis=-1)
            self.assertEqual(a.shape, x.shape)
            errors = [relative_error(u, v) for u, v in zip(a.reshape(-1,n), r.reshape(-1,n))]
            print(json.dumps({"dft_n":n,"row_l2":errors}), flush=True)
            self.assertTrue(all(e is not None and e < .02 for e in errors))


def matched_timing():
    rng = np.random.default_rng(33)
    for b,n,m in ((16,120,240),(64,240,240),(128,512,256)):
        x = rng.normal(size=(b,n)).astype(md.bfloat16)
        w = rng.normal(size=(m,n)).astype(md.bfloat16)
        ref, t_ref = timed(lambda x=x, w=w: product_reference(x,w,md.bfloat16), 7)
        sdk, t_sdk = timed(lambda x=x, w=w: native.linear_fprop(x,w), 7)
        np.testing.assert_array_equal(ref.astype(np.float32), sdk.astype(np.float32))
        print(json.dumps({"batch":b,"n":n,"m":m,"equal":True,"reference_s":t_ref,
                          "sdk_s":t_sdk,"reference_median_s":statistics.median(t_ref),
                          "sdk_median_s":statistics.median(t_sdk)}, allow_nan=False), flush=True)


if __name__ == "__main__":
    import sys
    if sys.argv[1:] == ["timing"]:
        matched_timing()
    else:
        unittest.main()
