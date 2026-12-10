"""Independent sequential product-rounding oracle, vectorized across output cells."""
import numpy as np


def product_reference(features, weights, dtype):
    x = np.asarray(features, dtype=dtype)
    w = np.asarray(weights, dtype=dtype)
    if x.ndim != 2 or w.ndim != 2 or x.shape[1] != w.shape[1]:
        raise ValueError("two matrices with equal input dimension required")
    acc = np.zeros((x.shape[0], w.shape[0]), dtype=np.float32)
    for k in range(x.shape[1]):
        p = (x[:, k, None] * w[None, :, k]).astype(dtype).astype(np.float32)
        acc += p
    return acc.astype(dtype)
