"""Fixed-degree mixed-precision robustness on shifted projected YAG models."""
import argparse
import hashlib
import json
import time
from pathlib import Path

import numpy as np
from projected import apply_projected, basis, crop_spectrum
from refinement import norm, pcg
from residual_reuse import refine_reuse
from spectrum import load_plot


def bounds(t, v, shift):
    d = t+shift+float(v.mean())
    lower = float(shift+v.min())
    upper = float(t.max()+shift+np.max(np.abs(v)))
    if lower <= 0 or d.min() <= 0:
        raise ValueError("available SPD lower bound is not positive")
    q = float(np.max(np.abs(v-v.mean()))/d.min())
    return d,lower,upper,q


def make_state(name,m,t,v,seed):
    rng = np.random.default_rng(seed)
    if name == "localized":
        x = np.zeros(m.shape,dtype=complex)
        x[np.unravel_index(np.argmin(v),v.shape)] = 1
        z = np.fft.fftn(x,norm="ortho")[m]
    elif name in ("flat","decaying"):
        z = rng.normal(size=t.size)+1j*rng.normal(size=t.size)
        if name == "decaying":
            z /= 1+t
    else:
        raise ValueError(name)
    return z/norm(z)


def main():
    from qant_native_computing_toolkit import __version__, generic
    from qe_fft_operator import operator
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("plot",type=Path)
    p.add_argument("scf",type=Path)
    p.add_argument("--shift",type=float,required=True)
    p.add_argument("--output",type=Path,required=True)
    args = p.parse_args()
    v,info = load_plot(args.plot)
    if v.shape != (128,)*3 or info["nat"] != 80 or info["ecutwfc"] != 50:
        raise ValueError("unexpected YAG calculation")
    cell = np.array([list(map(float,s.split())) for s in
                    args.scf.read_text().split("CELL_PARAMETERS angstrom\n")[1].splitlines()[:3]])
    m = basis((90,)*3,cell,50)
    bvec = 2*np.pi*0.529177210903*np.linalg.inv(cell).T
    g = np.meshgrid(*[np.fft.fftfreq(90)*90]*3,indexing="ij",sparse=True)
    t = sum(sum(g[i]*bvec[i,j] for i in range(3))**2 for j in range(3))[m]
    if m.sum() != 34881:
        raise ValueError("basis mismatch")
    c = crop_spectrum(np.fft.fftn(v)/v.size,90)
    vs = (np.fft.ifftn(c)*c.size).real
    d,lower,upper,q = bounds(t,vs,args.shift)
    w = vs-vs.mean()
    devices = generic.get_available_npus()
    if not devices or not all("cpu_backend" in name for _,name in devices):
        raise ValueError("CPU only")

    def lift(x):
        y = np.zeros(m.shape,dtype=complex)
        y[m] = x
        return y

    def apply(x):
        return d*x+apply_projected(lift(x),w,m)[m]

    tol = 1e-10
    result = {"shift_Ry":args.shift,"lower_Ry":lower,"upper_Ry":upper,
              "condition_upper_estimate":upper/lower,"q":q,"basis":int(m.sum()),
              "sdk_version":__version__,"devices":devices,"numpy":np.__version__,
              "potential_sha256":hashlib.sha256(args.plot.read_bytes()).hexdigest(),
              "seed":3334,"tol":tol,"states":{}}
    for state in ("decaying","flat","localized"):
        exact = make_state(state,m,t,vs,3334)
        b = apply(exact)
        rows = {}
        for arm in ("pcg","sdk3","sdk5"):
            count = [0]
            def direction(r,arm=arm,count=count):
                z = r/d
                for _ in range(2 if arm=="sdk3" else 4):
                    scale = norm(z)
                    if scale:
                        count[0] += 1
                        wz = operator(lift(z/scale),w,("sdk",)*3)[m]*scale
                    else:
                        wz = np.zeros_like(z)
                    z = (r-wz)/d
                return z

            start = time.perf_counter()
            if arm == "pcg":
                x,row = pcg(b,apply,d,tol,100)
            else:
                x,row = refine_reuse(b,apply,direction,d,tol,50,upper)
            row["seconds_single_sample"] = time.perf_counter()-start
            rr = norm(b-apply(x))
            row["verified_relative_residual"] = rr/norm(b)
            row["relative_solution_error"] = norm(x-exact)
            row["a_posteriori_error_bound"] = rr/lower
            row["inner_operator_calls"] = count[0]
            row["postcheck_exact_calls"] = 1
            if row["relative_solution_error"] > row["a_posteriori_error_bound"]+1e-13:
                raise AssertionError("error bound")
            if row["converged"] != (row["verified_relative_residual"]<=tol):
                raise AssertionError("false convergence")
            rows[arm] = row
        for arm,row in rows.items():
            n = rows["pcg"]["exact_calls"]-row["exact_calls"]
            row["optimistic_break_even_speed_ratio"] = row["inner_operator_calls"]/n if n>0 and row["converged"] and rows["pcg"]["converged"] else None
            print(state,arm,row["converged"],row["exact_calls"],row["inner_operator_calls"],
                  row["verified_relative_residual"],row["optimistic_break_even_speed_ratio"],flush=True)
        result["states"][state] = rows
    args.output.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("shift",args.shift,"lower",lower,"q",q,flush=True)


if __name__ == "__main__":
    main()
