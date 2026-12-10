"""FP32 intermediate control on the previously measured projected YAG model."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from conditioning import bounds, make_state
from fftw_baseline import samples
from projected import apply_projected, basis, crop_spectrum
from refinement import norm, pcg
from residual_reuse import refine_reuse
from spectrum import load_plot


def fp32_local(x,v,m):
    grid = np.zeros(m.shape,dtype=np.complex64)
    grid[m] = x
    z = np.fft.ifftn(grid,norm="ortho")
    if z.dtype != np.complex64:
        raise RuntimeError("FFT precision not FP32")
    z *= np.asarray(v,dtype=np.float32)
    y = np.fft.fftn(z,norm="ortho")
    if y.dtype != np.complex64:
        raise RuntimeError("FFT precision not FP32")
    return y[m]


def main():
    from qant_native_computing_toolkit import __version__, generic
    from qe_fft_operator import operator
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("plot",type=Path)
    p.add_argument("scf",type=Path)
    p.add_argument("--output",type=Path,required=True)
    a = p.parse_args()
    v,info = load_plot(a.plot)
    if v.shape != (128,)*3 or info["nat"] != 80 or info["ecutwfc"] != 50:
        raise ValueError("unexpected YAG calculation")
    cell = np.array([list(map(float,s.split())) for s in
                    a.scf.read_text().split("CELL_PARAMETERS angstrom\n")[1].splitlines()[:3]])
    m = basis((90,)*3,cell,50)
    bvec = 2*np.pi*0.529177210903*np.linalg.inv(cell).T
    g = np.meshgrid(*[np.fft.fftfreq(90)*90]*3,indexing="ij",sparse=True)
    t = sum(sum(g[i]*bvec[i,j] for i in range(3))**2 for j in range(3))[m]
    if m.sum() != 34881:
        raise ValueError("basis mismatch")
    c = crop_spectrum(np.fft.fftn(v)/v.size,90)
    vs = (np.fft.ifftn(c)*c.size).real
    w = vs-vs.mean()
    w32 = w.astype(np.float32)
    devices = generic.get_available_npus()
    if not devices or not all("cpu_backend" in name for _,name in devices):
        raise ValueError("CPU only")
    def lift(x):
        y = np.zeros(m.shape,dtype=complex)
        y[m] = x
        return y

    def dp(x):
        return apply_projected(lift(x),w,m)[m]

    def sp(x):
        s = norm(x)
        return fp32_local(x/s,w32,m).astype(np.complex128)*s if s else np.zeros_like(x)

    def reduced(x,mode):
        s = norm(x)
        return operator(lift(x/s),w,(mode,)*3)[m]*s if s else np.zeros_like(x)

    result = {"numpy":np.__version__,"sdk":__version__,"devices":devices,"seed":3334,
              "potential_sha256":hashlib.sha256(a.plot.read_bytes()).hexdigest(),
              "operator_errors":{},"solves":[]}
    for state in ("decaying","flat","localized"):
        x = make_state(state,m,t,vs,3334)
        ref = dp(x)
        row = {}
        for mode,fn in (("fp32",sp),("bf16_io",lambda z:reduced(z,"quantized_io")),
                        ("sdk",lambda z:reduced(z,"sdk"))):
            row[mode] = norm(fn(x)-ref)/norm(ref)
        result["operator_errors"][state] = row
        print(state,row,flush=True)
    x = make_state("decaying",m,t,vs,3334)
    result["numpy_timing"] = {"fp64":samples(dp,x,11),"fp32":samples(sp,x,11)}
    for shift in (16.,20.,40.):
        d,lower,upper,_q = bounds(t,vs,shift)
        def apply(z,d=d):
            return d*z+dp(z)
        for state in ("decaying","flat","localized"):
            exact = make_state(state,m,t,vs,3334)
            b = apply(exact)
            _,base = pcg(b,apply,d,1e-10,100)
            for degree in (3,5):
                count = [0]
                def direction(r,d=d,degree=degree,count=count):
                    z = r/d
                    for _ in range(degree-1):
                        count[0] += 1
                        z = (r-sp(z))/d
                    return z
                y,row = refine_reuse(b,apply,direction,d,1e-10,50,upper)
                rr = norm(b-apply(y))
                row.update(shift=shift,state=state,degree=degree,pcg_exact_calls=base["exact_calls"],
                           inner_calls=count[0],true_residual=rr/norm(b),solution_error=norm(y-exact),
                           error_bound=rr/lower)
                if not base["converged"] or not row["converged"] or row["true_residual"]>1e-10:
                    raise AssertionError("solver acceptance")
                if row["solution_error"]>row["error_bound"]+1e-13:
                    raise AssertionError("solution error")
                result["solves"].append(row)
                print(shift,state,degree,base["exact_calls"],row["exact_calls"],count[0],row["true_residual"],flush=True)
    a.output.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
