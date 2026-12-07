"""Standalone complex FP64 screen for the dvanqq first contraction.

Synthetic inputs (not physical QE response data); one projector pair.
Requires NumPy; set OPENBLAS_NUM_THREADS=1 before execution.
"""
import json
import time

import numpy as np


def rows(sk, k):
    x, y, z = k
    return sk.conj()[None, :] * np.array([x, y, z, x*x, x*y, x*z, y*y, y*z, z*z])


def reference(sk, k, b, block=128):
    """Match the current per-(na,nb) tiled GEMV contraction."""
    na, ng = sk.shape
    nb = b.shape[1]
    result = np.zeros((na, 9, nb), dtype=np.complex128)
    for j in range(nb):
        for i in range(na):
            a = rows(sk[i], k)
            # Same mathematical contraction as the current 128-G blocks.
            for lo in range(0, ng, block):
                hi = min(lo + block, ng)
                result[i, :, j] += a[:, lo:hi] @ b[lo:hi, j]
    return result


def batched(sk, k, b, block=256):
    """Pack all moving atoms once per G tile and multiply all partner columns."""
    na, ng = sk.shape
    nb = b.shape[1]
    result = np.zeros((9 * na, nb), dtype=np.complex128)
    for lo in range(0, ng, block):
        hi = min(lo + block, ng)
        a = np.empty((9 * na, hi - lo), dtype=np.complex128, order="F")
        for i in range(na):
            a[9*i:9*i+9] = rows(sk[i, lo:hi], k[:, lo:hi])
        result += a @ np.asfortranarray(b[lo:hi])
    return result.reshape(na, 9, nb)


def postprocess(z, fact, tpiba=1.3, omega=2.1):
    """Preserve QE's fact/conjugation and its symmetric int5 layout."""
    first = z[:, :3, :].conj() * fact[:, None, :] * (-1j*tpiba*omega)
    six = z[:, 3:, :] * fact[:, None, :].conj() * tpiba**2 * omega
    second = six[:, [0, 1, 2, 1, 3, 4, 2, 4, 5], :]
    return first, second


def case(na, nb, ng, gamma, seed):
    rng = np.random.default_rng(seed)
    def c(shape):
        return rng.normal(size=shape) + 1j*rng.normal(size=shape)
    g = rng.normal(size=(3, ng))
    q = np.zeros((3, 1)) if gamma else rng.normal(size=(3, 1))
    # Nonzero complex phases, including an independently ordered atom subset.
    sk = c((na, ng))
    b = c((ng, nb))
    fact = np.exp(1j*rng.normal(size=(na, nb)))
    start = time.perf_counter()
    a = reference(sk, g + q, b)
    t0 = time.perf_counter()-start
    start = time.perf_counter()
    v = batched(sk, g + q, b)
    t1 = time.perf_counter()-start
    rel = np.linalg.norm(a-v)/max(np.linalg.norm(a), 1e-300)
    assert rel < 1e-12
    for x, y in zip(postprocess(a, fact), postprocess(v, fact), strict=True):
        assert np.allclose(x, y, rtol=1e-11, atol=1e-10)
    return {"na": na, "nb": nb, "ng": ng, "gamma": gamma, "reference_s": t0,
                "batched_s": t1, "relative_l2": float(rel),
                "ratio": t0/max(t1, 1e-12)}


if __name__ == "__main__":
    for shape in [(1, 1, 1, True), (5, 3, 129, False),
                  (7, 4, 513, True), (80, 48, 2049, False)]:
        print(json.dumps(case(*shape, seed=17)), flush=True)
