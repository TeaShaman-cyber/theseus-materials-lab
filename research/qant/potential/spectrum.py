"""QE native plot_io scalar field spectrum; error bounds on the exported grid."""
import argparse
import json
from pathlib import Path

import numpy as np


def load_plot(path):
    with path.open() as f:
        title = f.readline().strip()
        nx, ny, nz, x, y, z, nat, ntyp = map(int, f.readline().split())
        ibrav = int(f.readline().split()[0])
        if ibrav == 0:
            for _ in range(3):
                f.readline()
        gcut, dual, ecut, plot = f.readline().split()
        if int(plot) != 1 or min(x, y, z) < 1 or nx < x or ny < y or nz < z:
            raise ValueError("unexpected scalar potential grid")
        for _ in range(nat + ntyp):
            f.readline()
        data = np.fromstring(f.read(), sep=" ", dtype=np.float64)
    if data.size != nx*ny*z or not np.isfinite(data).all():
        raise ValueError("invalid scalar field")
    arr = data.reshape((nx, ny, z), order="F")[:x, :y, :z].copy()
    return arr, {"title": title, "stored_shape": [nx, ny, nz], "shape": [x, y, z],
                 "nat": nat, "ntyp": ntyp, "plot_num": int(plot), "gcutm": float(gcut),
                 "dual": float(dual), "ecutwfc": float(ecut)}


def spectrum_report(v, budgets):
    n = v.size
    c = np.fft.fftn(v) / n
    # Always retain DC; add conjugate pairs together, including Nyquist self-pairs.
    order = np.argsort(-np.abs(c).ravel(), kind="stable")
    partner = np.ravel_multi_index(tuple((-i) % k for i,k in zip(
        np.unravel_index(np.arange(n), v.shape), v.shape)), v.shape)
    chosen = np.zeros(n, dtype=bool)
    chosen[0] = True
    count, cursor = 1, 0
    rng = np.random.default_rng(3332)
    psi = rng.normal(size=v.shape) + 1j*rng.normal(size=v.shape)
    denom = np.linalg.norm(psi.ravel())
    reference = np.fft.fftn(v * np.fft.ifftn(psi, norm="ortho"), norm="ortho")
    total = np.sum(np.abs(c.ravel()[1:])**2)
    rows = []
    for budget in sorted(set(budgets)):
        if budget < 1 or budget > n:
            raise ValueError("invalid budget")
        while count < budget and cursor < n:
            i = order[cursor]
            cursor += 1
            if chosen[i]:
                continue
            j = partner[i]
            cost = 1 if i == j else 2
            # At most one extra coefficient to preserve real potential.
            chosen[[i, j]] = True
            count += cost
        coeff = np.where(chosen.reshape(v.shape), c, 0)
        recon = np.fft.ifftn(coeff)*n
        delta = v - recon.real
        error = float(np.max(np.abs(delta)))
        l1 = float(np.sum(np.abs(c.ravel()[~chosen])))
        op = np.fft.fftn(recon.real * np.fft.ifftn(psi, norm="ortho"), norm="ortho")
        obs = float(np.linalg.norm((op-reference).ravel())/denom)
        if error > l1 + 1e-10*max(1., float(np.max(np.abs(v)))) or obs > error + 1e-10:
            raise AssertionError("numerical bound violation")
        rows.append({"budget": budget, "retained": count,
                     "fraction": count/n, "max_error": error,
                     "rms_error": float(np.sqrt(np.mean(delta**2))),
                     "omitted_l1": l1,
                     "retained_centered_energy": float(np.sum(np.abs(coeff.ravel()[1:])**2)/total) if total else 1.,
                     "operator_error_per_input_norm": obs,
                     "imaginary_reconstruction_max": float(np.max(np.abs(recon.imag)))})
    return {"shape": list(v.shape), "mean": float(v.mean()), "minimum": float(v.min()),
            "maximum": float(v.max()), "rows": rows}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("plot", type=Path)
    p.add_argument("--output", type=Path, required=True)
    a = p.parse_args()
    v, info = load_plot(a.plot)
    if v.shape != (128,)*3 or info["nat"] != 80 or info["ecutwfc"] != 50:
        raise ValueError("unexpected YAG calculation")
    report = spectrum_report(v, [1, 7, 31, 127, 511, 2047, 8191, 32767, 131071])
    a.output.write_text(json.dumps({"header": info, **report}, indent=2, allow_nan=False)+"\n")
    print(json.dumps(report, allow_nan=False))


if __name__ == "__main__":
    main()
