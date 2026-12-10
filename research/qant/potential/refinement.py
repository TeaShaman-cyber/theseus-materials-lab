"""Safeguarded residual correction for a shifted, projected YAG model."""
import argparse
import hashlib
import json
import time
from pathlib import Path

import numpy as np
from projected import apply_projected, basis, crop_spectrum
from spectrum import load_plot


def norm(v):
    return float(np.linalg.norm(v.ravel()))


def refine(b, apply, direction, diagonal, tol, maxiter):
    x = np.zeros_like(b)
    r = b.copy()
    scale = norm(b)
    if scale == 0:
        return x, {"converged": True, "iterations": 0, "fallbacks": 0,
                   "exact_calls": 0, "history": [0.]}
    history = [1.]
    fallbacks = 0
    exact_calls = 0
    for _ in range(maxiter):
        # Minimize the true residual along the proposed direction, using FP64.
        def trial(z, r=r, x=x):
            nonlocal exact_calls
            az = apply(z)
            exact_calls += 1
            az2 = np.vdot(az, az).real
            if not np.isfinite(az2) or az2 <= 0:
                return None
            alpha = np.vdot(az, r).real / az2
            y = x + alpha*z
            residual = b - apply(y)
            exact_calls += 1
            q = norm(residual)/scale
            return y, residual, q

        z = direction(r)
        candidate = trial(z) if np.isfinite(z).all() and norm(z)>0 else None
        if candidate is None or not np.isfinite(candidate[2]) or candidate[2] >= .999*history[-1]:
            fallbacks += 1
            candidate = trial(r/diagonal)
        if candidate is None or not np.isfinite(candidate[2]) or candidate[2] >= history[-1]:
            break
        x, r, value = candidate
        history.append(value)
        if value <= tol:
            break
    return x, {"converged": history[-1] <= tol, "iterations": len(history)-1,
               "fallbacks": fallbacks, "exact_calls": exact_calls, "history": history}


def pcg_steps(b, d, tol, maxiter, recompute_each=False):
    """Yield FP64 operator requests; return the independent PCG result."""
    x = np.zeros_like(b)
    r = b.copy()
    p = r/d
    rho = np.vdot(r,p).real
    scale = norm(b)
    if scale == 0:
        return x, {"converged": True, "iterations": 0, "exact_calls": 0, "history": [0.]}
    history = [1.]
    calls = 0
    for _ in range(maxiter):
        ap = yield p
        calls += 1
        alpha = rho/np.vdot(p,ap).real
        x += alpha*p
        r -= alpha*ap
        restart = False
        if recompute_each or norm(r)/scale <= tol:
            r = b-(yield x)
            calls += 1
            if norm(r)/scale > tol and not recompute_each:
                restart = True
        history.append(norm(r)/scale)
        if history[-1] <= tol:
            break
        z = r/d
        new_rho = np.vdot(r,z).real
        p = z if restart else z+(new_rho/rho)*p
        rho = new_rho
    return x, {"converged": history[-1]<=tol, "iterations": len(history)-1,
               "exact_calls": calls, "history": history}


def pcg(b, apply, d, tol, maxiter, recompute_each=False):
    steps = pcg_steps(b,d,tol,maxiter,recompute_each)
    try:
        v = next(steps)
    except StopIteration as done:
        return done.value
    while True:
        av = apply(v)
        try:
            v = steps.send(av)
        except StopIteration as done:
            return done.value


def main():
    from qant_native_computing_toolkit import __version__, generic
    from qe_fft_operator import operator
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("plot", type=Path)
    parser.add_argument("scf", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--reuse", action="store_true")
    parser.add_argument("--compare-degree", type=int, choices=[3,5,9])
    parser.add_argument("--asymmetric", action="store_true")
    args = parser.parse_args()
    v, info = load_plot(args.plot)
    if v.shape != (128,)*3 or info["nat"] != 80 or info["ecutwfc"] != 50:
        raise ValueError("unexpected YAG calculation")
    cell = np.array([list(map(float,s.split())) for s in
                     args.scf.read_text().split("CELL_PARAMETERS angstrom\n")[1].splitlines()[:3]])
    m = basis((90,)*3,cell,50)
    bvec = 2*np.pi*0.529177210903*np.linalg.inv(cell).T
    g = np.meshgrid(*[np.fft.fftfreq(90)*90]*3,indexing="ij",sparse=True)
    t = sum(sum(g[i]*bvec[i,j] for i in range(3))**2 for j in range(3))[m]
    if int(m.sum()) != 34881:
        raise ValueError("basis mismatch")
    c = crop_spectrum(np.fft.fftn(v)/v.size,90)
    vs = (np.fft.ifftn(c)*c.size).real
    mean = float(vs.mean())
    shift = 20.
    lower = shift+float(vs.min())
    d = t+shift+mean
    w = vs-mean
    bound = float(np.max(np.abs(w))/d.min())
    if lower <= 0 or bound >= 1:
        raise ValueError("positive definite / exact inner contraction assumption failed")
    devices = generic.get_available_npus()
    if not devices or not all("cpu_backend" in name for _,name in devices):
        raise ValueError("CPU only")
    def lift(x):
        y = np.zeros(m.shape,dtype=complex)
        y[m] = x
        return y

    def apply(x):
        return d*x + apply_projected(lift(x),w,m)[m]

    rng = np.random.default_rng(3334)
    exact = (rng.normal(size=d.size)+1j*rng.normal(size=d.size))/(1+t)
    exact /= norm(exact)
    b = apply(exact)
    tol = 1e-10
    report = {"potential_sha256": hashlib.sha256(args.plot.read_bytes()).hexdigest(),
              "sdk_version": __version__, "devices": devices, "seed": 3334,
              "basis": int(m.sum()), "shift_Ry": shift, "lower_bound_Ry": lower,
              "exact_inner_contraction_bound": bound, "tol": tol, "arms": {}}
    arms = ("diagonal_pcg","diagonal_pcg_recompute","fp64_inner","quantized_inner","sdk_inner","sdk_inner_5","sdk_inner_9")
    if args.reuse:
        arms = ("diagonal_pcg", "fp64_inner", "quantized_inner", "sdk_inner", "sdk_inner_5", "sdk_inner_9")
    if args.compare_degree:
        if not args.reuse:
            parser.error("--compare-degree requires --reuse")
        arms = ("diagonal_pcg", "fp64_inner", "quantized_inner", "sdk_inner",
                "fp64_inner_cheb", "quantized_inner_cheb", "sdk_inner_cheb")
    upper = float(t.max()+shift+np.max(np.abs(vs)))
    report["operator_norm_upper_estimate"] = upper
    report["residual_reuse"] = args.reuse
    report["compare_degree"] = args.compare_degree
    lo = 1+min(0.,float(w.min()))/float(d.min())
    hi = 1+max(0.,float(w.max()))/float(d.min())
    center = (lo+hi)/2 if args.asymmetric else 1.
    q_cheb = (hi-lo)/(hi+lo) if args.asymmetric else bound
    report["chebyshev_interval"] = [center*(1-q_cheb),center*(1+q_cheb)]
    report["chebyshev_q"] = q_cheb
    if args.asymmetric:
        if not args.compare_degree:
            parser.error("--asymmetric requires --compare-degree")
        arms = ("fp64_inner_cheb","quantized_inner_cheb","sdk_inner_cheb")
    for name in arms:
        count = [0]
        ranges = []
        def direction(r, name=name, count=count, ranges=ranges):
            degree = args.compare_degree or (5 if name.endswith("_5") else 9 if name.endswith("_9") else 3)
            initial_norm = norm(r/d)
            def eval_w(z):
                count[0] += 1
                scale = norm(z)
                if initial_norm:
                    ranges.append(scale/initial_norm)
                if name.startswith("fp64_inner"):
                    return apply_projected(lift(z),w,m)[m]
                modes = ("sdk",)*3 if name.startswith("sdk_inner") else ("quantized_io",)*3
                return operator(lift(z/scale),w,modes)[m]*scale if scale else np.zeros_like(z)
            if name.endswith("_cheb"):
                from chebyshev import chebyshev_direction
                return chebyshev_direction(r,d,eval_w,degree,q_cheb,center=center)
            z = r/d
            for _ in range(degree-1):
                z = (r-eval_w(z))/d
            return z

        start = time.perf_counter()
        if name.startswith("diagonal_pcg"):
            x, row = pcg(b,apply,d,tol,40,recompute_each=name.endswith("recompute"))
        elif args.reuse:
            from residual_reuse import refine_reuse
            x, row = refine_reuse(b,apply,direction,d,tol,25,upper)
        else:
            x, row = refine(b,apply,direction,d,tol,25)
        row["seconds_single_sample"] = time.perf_counter()-start
        row["inner_operator_calls"] = count[0]
        row["max_inner_input_norm_over_initial"] = max(ranges) if ranges else None
        residual = norm(b-apply(x))
        row["postcheck_exact_calls"] = 1
        row["verified_relative_residual"] = residual/norm(b)
        row["relative_solution_error"] = norm(x-exact)/norm(exact)
        row["a_posteriori_error_bound"] = residual/lower/norm(exact)
        if row["relative_solution_error"] > row["a_posteriori_error_bound"]+1e-13:
            raise AssertionError("error bound")
        if row["converged"] != (row["verified_relative_residual"]<=tol):
            raise AssertionError("false convergence")
        report["arms"][name] = row
        print(name,json.dumps(row),flush=True)
    args.output.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print("summary",json.dumps({k:v for k,v in report.items() if k!="arms"}),flush=True)


if __name__ == "__main__":
    main()
