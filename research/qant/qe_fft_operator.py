"""Synthetic local-potential operator on measured QE grid dimensions, CPU only."""
import argparse
import json
import time

import ml_dtypes as md
import numpy as np
from qant_native_computing_toolkit import __version__, generic, native


def quant(x):
    return np.ascontiguousarray(x).astype(md.bcomplex32).astype(np.complex128)


def transform_axis(x, axis, inverse, mode):
    n = x.shape[axis]
    if mode == "fp64":
        return (np.fft.ifft if inverse else np.fft.fft)(x, axis=axis, norm="ortho")
    rows = np.ascontiguousarray(np.moveaxis(x, axis, -1))
    if inverse:
        rows = rows.conj()
    packed = rows.astype(md.bcomplex32)
    if mode == "sdk":
        transformed = native.dft(packed).astype(np.complex128)
    elif mode == "quantized_io":
        transformed = quant(np.fft.fft(packed.astype(np.complex128), axis=-1))
    else:
        raise ValueError(mode)
    if inverse:
        transformed = transformed.conj()
    return np.moveaxis(transformed / np.sqrt(n), -1, axis)


def operator(x, potential, modes):
    z = x
    for axis, mode in enumerate(modes):
        z = transform_axis(z, axis, True, mode)
    z = z * potential
    for axis in reversed(range(len(modes))):
        z = transform_axis(z, axis, False, modes[axis])
    return z


def sparse_potential_reference(x):
    """Exact algebraic stencil for the chosen three-harmonic potential only."""
    return (
        x
        + .1 * (np.roll(x, 1, axis=0) + np.roll(x, -1, axis=0))
        + .15 * (np.roll(x, 1, axis=1) + np.roll(x, -1, axis=1))
        + .05j * (np.roll(x, 1, axis=2) - np.roll(x, -1, axis=2))
    )


def relative(y, ref):
    if y.shape != ref.shape or not np.isfinite(y).all():
        raise ValueError("invalid result")
    return float(np.linalg.norm((y - ref).ravel()) / np.linalg.norm(ref.ravel()))


def checks():
    # A single reciprocal-space impulse has constant real-space magnitude.
    x = np.zeros((4, 5, 6), dtype=np.complex128)
    x[1, 2, 3] = 1
    v = np.ones(x.shape)
    modes = ("fp64",) * 3
    np.testing.assert_allclose(operator(x, v, modes), x, atol=1e-14)
    # Independent NumPy n-D transform validates sign, normalization and axis order.
    rng = np.random.default_rng(42)
    x = rng.normal(size=x.shape) + 1j * rng.normal(size=x.shape)
    v = rng.normal(size=x.shape)
    ref = np.fft.fftn(v * np.fft.ifftn(x, norm="ortho"), norm="ortho")
    np.testing.assert_allclose(operator(x, v, modes), ref, atol=1e-13)
    # Constant potential must act as a scalar multiplier.
    np.testing.assert_allclose(operator(x, 2, modes), 2*x, atol=1e-13)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--size", type=int, choices=[90, 128], required=True)
    args = parser.parse_args()
    checks()
    devices = generic.get_available_npus()
    if not devices or not all("cpu_backend" in s for _, s in devices):
        raise RuntimeError("standalone CPU backend not verified")
    n = args.size
    rng = np.random.default_rng(3310 + n)
    x = rng.normal(size=(n, n, n)) + 1j*rng.normal(size=(n, n, n))
    t = np.arange(n) * (2*np.pi/n)
    v = 1 + .2*np.cos(t[:, None, None]) + .3*np.cos(t[None, :, None]) - .1*np.sin(t[None, None, :])
    print(json.dumps({"sdk": __version__, "devices": devices, "numpy": np.__version__,
                      "ml_dtypes": md.__version__, "grid": [n]*3, "seed": 3310+n,
                      "potential_range": [float(v.min()), float(v.max())],
                      "source": "synthetic input; QE log dimensions only"}), flush=True)
    ref = np.fft.fftn(v * np.fft.ifftn(x, norm="ortho"), norm="ortho")
    start = time.perf_counter()
    sparse = sparse_potential_reference(x)
    elapsed = time.perf_counter() - start
    sparse_error = relative(sparse, ref)
    if sparse_error > 2e-14:
        raise AssertionError(f"sparse Fourier identity mismatch: {sparse_error}")
    print(json.dumps({"arm": "fp64_sparse_potential_reference", "relative_l2": sparse_error,
                      "seconds_single_sample": elapsed}), flush=True)
    controls = {
        "fp64_separable": ("fp64",)*3,
        "quantized_io_all": ("quantized_io",)*3,
        "sdk_all": ("sdk",)*3,
        "sdk_one_axis": ("fp64", "fp64", "sdk"),
    }
    for name, modes in controls.items():
        start = time.perf_counter()
        y = operator(x, v, modes)
        duration = time.perf_counter() - start
        # Hermitian positive local potential: Rayleigh quotient real, between min/max.
        rq = np.vdot(x, y) / np.vdot(x, x)
        print(json.dumps({"arm": name, "relative_l2": relative(y, ref),
                          "max_abs_error": float(np.max(np.abs(y-ref))),
                          "rayleigh_real": float(rq.real), "rayleigh_imag": float(rq.imag),
                          "seconds_single_sample": duration}), flush=True)
    for name, modes in (("roundtrip_quantized", controls["quantized_io_all"]),
                        ("roundtrip_sdk", controls["sdk_all"])):
        y = operator(x, 1, modes)
        print(json.dumps({"arm": name, "relative_l2": relative(y, x)}), flush=True)


if __name__ == "__main__":
    main()
