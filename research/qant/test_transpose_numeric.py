"""Small exact-arithmetic CPU transpose-convolution reference cases."""
import importlib.metadata
import itertools
import json
import unittest

import ml_dtypes as md
import numpy as np
from qant_native_computing_toolkit import ai


def reference(x, w, padding, stride):
    """Scatter contributions from input coordinates, independent of im2row."""
    batches, channels, height, width = x.shape
    _, outputs, kh, kw = w.shape
    oh = (height - 1) * stride + kh - 2 * padding
    ow = (width - 1) * stride + kw - 2 * padding
    y = np.zeros((batches, outputs, oh, ow), dtype=np.int64)
    for b, c, iy, ix, o, ky, kx in itertools.product(
        range(batches), range(channels), range(height), range(width),
        range(outputs), range(kh), range(kw),
    ):
        oy = iy * stride + ky - padding
        ox = ix * stride + kx - padding
        if 0 <= oy < oh and 0 <= ox < ow:
            y[b, o, oy, ox] += int(x[b, c, iy, ix]) * int(w[c, o, ky, kx])
    return y


class TransposeNumerics(unittest.TestCase):
    def test_scatter_reference(self):
        x = np.array([[[[2, 3], [4, 5]]]])
        w = np.array([[[[1, 2], [3, 4]]]])
        np.testing.assert_array_equal(
            reference(x, w, 0, 1),
            [[[[2, 7, 6], [10, 30, 22], [12, 31, 20]]]],
        )

    def test_exact_grid(self):
        rng = np.random.default_rng(3305)
        cases = 0
        for shape, kernel, stride, padding in itertools.product(
            [(1, 1, 3, 4), (2, 2, 4, 5)],
            [(2, 2), (2, 3), (3, 2), (3, 3)],
            [1, 2, 3], [0, 1],
        ):
            with self.subTest(shape=shape, kernel=kernel, stride=stride, padding=padding):
                x = rng.integers(-2, 3, size=shape)
                w = rng.integers(-2, 3, size=(shape[1], 3, *kernel))
                y = reference(x, w, padding, stride)
                # All products and partial sums fit exactly into BF16 here:
                # at most 2 input channels * 9 terms * abs(product) <= 72.
                self.assertLessEqual(int(np.max(np.abs(y))), 72)
                xb, wb = x.astype(md.bfloat16), w.astype(md.bfloat16)
                attrs = {"padding": padding, "stride": stride, "dilation": 1, "output_padding": 0}
                direct = ai.conv_transpose_fprop(xb, wb, device_id=0, **attrs)
                handle = ai.upload_conv_transpose_weights(wb, device_id=0)
                cached = ai.conv_transpose_fprop_preloaded_weights(xb, handle, **attrs)
                singles = np.stack([
                    ai.conv_transpose_fprop(row, wb, device_id=0, **attrs)
                    for row in xb
                ])
                del handle
                for result in (direct, cached, singles):
                    np.testing.assert_array_equal(result.astype(float), y)
                cases += 1
        print(json.dumps({"sdk": importlib.metadata.version("qant-native-computing-toolkit"),
                          "cases_passed": cases, "api_checks": cases * 3}), flush=True)


if __name__ == "__main__":
    unittest.main()
