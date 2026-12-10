"""Numerical and timing pilot. SDK CPU timings are not photonic hardware timings."""
import argparse
import json
import statistics
import time

import numpy as np


def relative_error(actual, reference):
    a, b = np.asarray(actual), np.asarray(reference)
    if a.shape != b.shape or not np.isfinite(a).all() or not np.isfinite(b).all():
        raise ValueError("invalid shape or nonfinite result")
    delta = float(np.linalg.norm((a-b).ravel()))
    norm = float(np.linalg.norm(b.ravel()))
    return delta / norm if norm else (0.0 if delta == 0 else None)


def timed(fn, repeats):
    if repeats < 1:
        raise ValueError("positive repetitions required")
    result = fn()
    samples = []
    for _ in range(repeats):
        start = time.perf_counter_ns()
        result = fn()
        samples.append((time.perf_counter_ns() - start) / 1e9)
    return result, samples


def linear_reference(x, w):
    return x @ w.T


def emit(case, arm, result, full_reference, quant_reference, samples):
    print(json.dumps({"case": case, "arm": arm, "relative_l2": relative_error(result, full_reference),
                          "quantized_input_l2": relative_error(result, quant_reference),
                          "seconds": samples, "median_s": statistics.median(samples)},
                     allow_nan=False), flush=True)


def dft_cases(native, dtype, rng):
    # Analytic impulse and constant controls, independent of FFT library.
    x = np.zeros((2, 8), dtype=np.complex128)
    x[0, 0] = 1
    x[1] = 1
    expected = np.array([[1]*8, [8]+[0]*7])
    np.testing.assert_array_equal(native.dft(x.astype(dtype)).astype(np.complex128), expected)
    for n, batch in ((4, 1), (120, 1), (120, 64), (128, 64), (256, 64), (1024, 64), (4096, 32)):
        x = rng.normal(size=(batch, n)) + 1j*rng.normal(size=(batch, n))
        q = x.astype(dtype)
        q64 = q.astype(np.complex128)
        ref = np.fft.fft(x)
        qr = np.fft.fft(q64)
        case = {"n": n, "batch": batch, "seed": 33}
        arms = (
            ("cpu_fp64", lambda x=x: np.fft.fft(x)),
            ("cpu_quantized_io", lambda q=q: np.fft.fft(q.astype(np.complex128)).astype(dtype).astype(np.complex128)),
            ("sdk_prepacked", lambda q=q: native.dft(q).astype(np.complex128)),
            ("sdk_with_pack", lambda x=x: native.dft(x.astype(dtype)).astype(np.complex128)),
        )
        for name, fn in arms:
            result, samples = timed(fn, 7)
            emit(case, name, result, ref, qr, samples)


def linear_cases(native, dtype, rng):
    x = np.array([[1., 2.], [3., 4.]])
    w = np.array([[2., 1.], [1., -1.], [0., 2.]])
    np.testing.assert_array_equal(native.linear_fprop(x.astype(dtype), w.astype(dtype)).astype(float),
                                  linear_reference(x, w))
    for batch, n, m in ((1, 16, 16), (16, 120, 240), (64, 240, 240), (128, 512, 256)):
        x = rng.normal(size=(batch, n))
        w = rng.normal(size=(m, n))
        qx, qw = x.astype(dtype), w.astype(dtype)
        ref = linear_reference(x, w)
        qr = linear_reference(qx.astype(float), qw.astype(float))
        case = {"batch": batch, "n": n, "m": m, "seed": 33}
        arms = (
            ("cpu_fp64", lambda x=x, w=w: linear_reference(x, w)),
            ("cpu_quantized_io", lambda qx=qx, qw=qw: linear_reference(qx.astype(np.float32), qw.astype(np.float32)).astype(dtype).astype(float)),
            ("sdk_prepacked", lambda qx=qx, qw=qw: native.linear_fprop(qx, qw).astype(float)),
            ("sdk_with_pack", lambda x=x, w=w: native.linear_fprop(x.astype(dtype), w.astype(dtype)).astype(float)),
        )
        for name, fn in arms:
            result, samples = timed(fn, 7)
            emit(case, name, result, ref, qr, samples)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("operation", choices=("dft", "linear"))
    args = parser.parse_args()
    import ml_dtypes
    import qant_native_computing_toolkit as sdk
    from qant_native_computing_toolkit import generic, native
    devices = generic.get_available_npus()
    print(json.dumps({"sdk": sdk.__version__, "devices": devices, "numpy": np.__version__,
                      "ml_dtypes": ml_dtypes.__version__}), flush=True)
    if not devices or not all("cpu_backend" in s for _, s in devices):
        raise RuntimeError("standalone CPU backend not verified")
    rng = np.random.default_rng(33)
    if args.operation == "dft":
        dft_cases(native, ml_dtypes.bcomplex32, rng)
    else:
        linear_cases(native, ml_dtypes.bfloat16, rng)


if __name__ == "__main__":
    main()
