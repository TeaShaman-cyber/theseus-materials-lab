"""Projected local operator on the actual YAG exported potential, synthetic states."""
import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from spectrum import load_plot

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))


def indices(source, target):
    return (np.fft.fftfreq(target)*target).round().astype(int) % source


def crop_spectrum(a, n):
    i = indices(a.shape[0], n)
    return a[np.ix_(i, i, i)]


def embed_spectrum(a, n):
    i = indices(n, a.shape[0])
    result = np.zeros((n,)*3, dtype=a.dtype)
    result[np.ix_(i, i, i)] = a
    return result


def difference_support(mask):
    f = np.fft.fftn(mask)
    ac = np.fft.ifftn(np.abs(f)**2).real
    if np.max(np.abs(ac-np.rint(ac))) > 1e-6:
        raise ValueError("noninteger autocorrelation")
    return ac > .5


def apply_projected(x, v, mask):
    return np.fft.fftn(v*np.fft.ifftn(x, norm="ortho"), norm="ortho")*mask


def basis(shape, cell, cutoff):
    b = 2*np.pi*0.529177210903*np.linalg.inv(cell).T
    g = np.meshgrid(*[np.fft.fftfreq(n)*n for n in shape], indexing="ij", sparse=True)
    g2 = sum(sum(g[i]*b[i,j] for i in range(3))**2 for j in range(3))
    return g2 <= cutoff


def main():
    import ml_dtypes as md
    from qant_native_computing_toolkit import __version__, generic
    from qe_fft_operator import operator, relative
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("plot", type=Path)
    p.add_argument("scf", type=Path)
    p.add_argument("--output", type=Path, required=True)
    a = p.parse_args()
    v, info = load_plot(a.plot)
    if v.shape != (128,)*3 or info["nat"] != 80 or info["ecutwfc"] != 50:
        raise ValueError("unexpected YAG calculation")
    cell = np.array([list(map(float, s.split())) for s in
                     a.scf.read_text().split("CELL_PARAMETERS angstrom\n")[1].splitlines()[:3]])
    mask = basis(v.shape, cell, 50)
    devices = generic.get_available_npus()
    if not devices or not all("cpu_backend" in name for _, name in devices):
        raise ValueError("standalone CPU backend not verified")
    active = np.nonzero(mask)
    spans = [int(np.ptp(np.fft.fftfreq(n)[i]*n).round()) for i,n in zip(active, v.shape)]
    if any(2*span >= 90 for span in spans):
        raise ValueError("difference frequencies may alias on smooth grid")
    support = difference_support(mask)
    c = np.fft.fftn(v)/v.size
    ms = crop_spectrum(mask, 90)
    cs = crop_spectrum(c, 90)
    if np.any(support & ~embed_spectrum(np.ones(ms.shape,dtype=bool),128)):
        raise ValueError("difference support outside smooth grid")
    vs = (np.fft.ifftn(cs)*cs.size).real
    # Match all coefficients used by the projected operator, not the full potential.
    exact = (np.fft.ifftn(np.where(support,c,0))*v.size).real
    rng = np.random.default_rng(3333)
    x = (rng.normal(size=v.shape)+1j*rng.normal(size=v.shape))*mask
    x /= np.linalg.norm(x.ravel())
    ref = apply_projected(x, v, mask)
    xs = crop_spectrum(x,90)
    results = {"sdk_version": __version__, "devices": devices, "numpy": np.__version__,
               "ml_dtypes": md.__version__, "seed": 3333,
               "potential_sha256": hashlib.sha256(a.plot.read_bytes()).hexdigest(),
               "scf_sha256": hashlib.sha256(a.scf.read_bytes()).hexdigest(),
               "basis_index_spans": spans, "basis_count": int(mask.sum()), "difference_support_count": int(support.sum()),
               "smooth_count_at_200Ry": int(basis(v.shape,cell,200).sum()),
               "dense_count_at_400Ry": int(basis(v.shape,cell,400).sum()),
               "full_reference_norm": float(np.linalg.norm(ref.ravel())),
               "exact_difference_support_error": relative(apply_projected(x,exact,mask),ref),
               "smooth_projection_error": relative(embed_spectrum(apply_projected(xs,vs,ms),128),ref)}
    if max(results["exact_difference_support_error"],results["smooth_projection_error"]) > 1e-13:
        raise AssertionError("projected equivalence failed")
    # Keep conjugate pairs on the difference support; compare on the same state.
    order = np.argsort(-np.abs(c).ravel(),kind="stable")
    chosen = np.zeros(v.size,dtype=bool)
    chosen[0] = True
    count, cursor = 1,0
    rows = []
    for k in (127,511,2047,8191,32767,131071):
        while count < k and cursor < v.size:
            i = order[cursor]
            cursor += 1
            if chosen[i] or not support.ravel()[i]:
                continue
            j = np.ravel_multi_index(tuple((-g)%n for g,n in zip(
                np.unravel_index(i,v.shape),v.shape)),v.shape)
            chosen[[i,j]] = True
            count += 1 if i == j else 2
        vk = (np.fft.ifftn(np.where(chosen.reshape(v.shape),c,0))*v.size).real
        err = apply_projected(x,v-vk,mask)
        rows.append({"retained":count,"relative_l2":float(np.linalg.norm(err.ravel())/np.linalg.norm(ref.ravel())),
                     "full_grid_bound":float(np.max(np.abs(v-vk)))})
    results["truncation"] = rows
    # Actual potential on smooth grid, synthetic normalized plane-wave state.
    ref_s = apply_projected(xs,vs,ms)
    results["sdk"] = {}
    for name,modes in (("quantized_io",("quantized_io",)*3),("one_axis",("fp64","fp64","sdk")),("all",("sdk",)*3)):
        y = operator(xs,vs,modes)*ms
        results["sdk"][name] = relative(y,ref_s)
    a.output.write_text(json.dumps(results,indent=2,allow_nan=False)+"\n")
    print(json.dumps(results,allow_nan=False))


if __name__ == "__main__":
    main()
