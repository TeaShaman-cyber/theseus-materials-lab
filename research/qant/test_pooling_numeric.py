"""Finite-input pooling comparisons against independent window reductions."""
import importlib.metadata
import itertools
import json
import unittest

import ml_dtypes as md
import numpy as np
from qant_native_computing_toolkit import ai


def reference(x, kernel, stride, padding, mode, include=False):
    """Use clipped array slices rather than flat-index window traversal."""
    kh, kw = kernel
    h, w = x.shape[-2:]
    oh, ow = (h + 2 * padding - kh) // stride + 1, (w + 2 * padding - kw) // stride + 1
    y = np.empty((*x.shape[:-2], oh, ow), dtype=np.float64)
    for i, j in itertools.product(range(oh), range(ow)):
        a, b = i * stride - padding, j * stride - padding
        patch = x[..., max(a, 0):min(a + kh, h), max(b, 0):min(b + kw, w)]
        if mode == "max":
            y[..., i, j] = patch.max(axis=(-2, -1))
        else:
            denominator = kh * kw if include else patch.shape[-2] * patch.shape[-1]
            y[..., i, j] = patch.sum(axis=(-2, -1), dtype=np.int64) / denominator
    return y.astype(md.bfloat16).astype(float)


class PoolingNumerics(unittest.TestCase):
    def test_reference(self):
        x = np.array([[[-4, -2], [-3, -1]]])
        np.testing.assert_array_equal(reference(x, (2, 2), 1, 0, "max"), [[[-1]]])
        np.testing.assert_array_equal(reference(x, (2, 2), 1, 0, "avg"), [[[-2.5]]])
        self.assertEqual(reference(x, (2, 2), 1, 1, "avg", True)[0, 0, 0], -1)
        self.assertEqual(reference(x, (2, 2), 1, 1, "avg", False)[0, 0, 0], -4)

    def test_ordinary(self):
        rng = np.random.default_rng(3306)
        count = 0
        for shape, kernel, stride, padding, negative in itertools.product(
            [(2, 3, 5), (2, 2, 4, 5)],
            [(2, 2), (2, 3), (3, 2), (3, 3)],
            [1, 2], [0, 1], [True, False],
        ):
            x = rng.integers(-16, 0 if negative else 17, size=shape)
            xb = x.astype(md.bfloat16)
            opts = {"kernel_size": kernel, "stride": stride, "padding": padding, "device_id": 0}
            with self.subTest(shape=shape, kernel=kernel, stride=stride, padding=padding, negative=negative):
                np.testing.assert_array_equal(
                    ai.maxpool2d_fprop(xb, **opts).astype(float),
                    reference(x, kernel, stride, padding, "max"),
                )
                count += 1
                for include in (True, False):
                    np.testing.assert_array_equal(
                        ai.avgpool2d_fprop(xb, count_include_pad=include, **opts).astype(float),
                        reference(x, kernel, stride, padding, "avg", include),
                    )
                    count += 1
        print(json.dumps({"ordinary_comparisons": count}), flush=True)

    def test_adaptive(self):
        rng = np.random.default_rng(3307)
        count = 0
        for prefix, size, negative in itertools.product([(2,), (2, 3)], [2, 4, 6, 9], [True, False]):
            x = rng.integers(-16, 0 if negative else 17, size=(*prefix, size, size))
            xb = x.astype(md.bfloat16)
            for out in range(1, size + 1):
                if size % out:
                    continue
                k = size // out
                for mode, op in (("max", ai.adaptive_maxpool2d_fprop), ("avg", ai.adaptive_avgpool2d_fprop)):
                    with self.subTest(prefix=prefix, size=size, out=out, mode=mode, negative=negative):
                        np.testing.assert_array_equal(
                            op(xb, output_size=out, device_id=0).astype(float),
                            reference(x, (k, k), k, 0, mode),
                        )
                        count += 1
        print(json.dumps({"adaptive_comparisons": count}), flush=True)


if __name__ == "__main__":
    print(json.dumps({"sdk": importlib.metadata.version("qant-native-computing-toolkit")}), flush=True)
    unittest.main()
