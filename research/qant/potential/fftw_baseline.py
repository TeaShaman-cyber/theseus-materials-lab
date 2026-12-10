"""Reused native FFTW plans and CPU SDK comparison; no physical NPU."""
import argparse
import ctypes as ct
import ctypes.util
import hashlib
import json
import statistics
import time
from pathlib import Path

import numpy as np
from conditioning import bounds, make_state
from projected import apply_projected, basis, crop_spectrum
from refinement import norm, pcg
from residual_reuse import refine_reuse
from spectrum import load_plot


class PlannedLocal:
    """Sequential, fixed-buffer in-place FFTW plans, FFTW_MEASURE."""
    def __init__(self,v,mask,threads):
        if v.ndim != 3 or v.shape != mask.shape or mask.dtype != bool or threads < 1:
            raise ValueError("invalid shape or thread count")
        self.lib = ct.CDLL(ct.util.find_library("fftw3"))
        self.th = ct.CDLL(ct.util.find_library("fftw3_threads"))
        self.th.fftw_init_threads.argtypes = []
        self.th.fftw_init_threads.restype = ct.c_int
        self.th.fftw_plan_with_nthreads.argtypes = [ct.c_int]
        self.th.fftw_plan_with_nthreads.restype = None
        self.lib.fftw_plan_dft_3d.argtypes = [ct.c_int]*3+[ct.c_void_p]*2+[ct.c_int,ct.c_uint]
        self.lib.fftw_plan_dft_3d.restype = ct.c_void_p
        self.lib.fftw_execute.argtypes = [ct.c_void_p]
        self.lib.fftw_execute.restype = None
        self.lib.fftw_destroy_plan.argtypes = [ct.c_void_p]
        self.lib.fftw_destroy_plan.restype = None
        if not self.th.fftw_init_threads():
            raise RuntimeError("FFTW thread initialization failed")
        self.th.fftw_plan_with_nthreads(threads)
        self.buf = np.empty(v.shape,dtype=np.complex128)
        self.mask = mask.copy()
        self.v = np.asarray(v,dtype=np.float64)/v.size
        self.plans = []
        start = time.perf_counter()
        for sign in (1,-1):
            ptr = self.buf.ctypes.data
            p = self.lib.fftw_plan_dft_3d(*v.shape,ptr,ptr,sign,0)
            if not p:
                self.close()
                raise RuntimeError("FFTW plan failure")
            self.plans.append(p)
        self.planning_seconds = time.perf_counter()-start

    def __call__(self,x):
        if not self.plans:
            raise RuntimeError("plan closed")
        self.buf.fill(0)
        self.buf[self.mask] = x
        self.lib.fftw_execute(self.plans[0])
        self.buf *= self.v
        self.lib.fftw_execute(self.plans[1])
        return self.buf[self.mask]

    def close(self):
        for p in self.plans:
            self.lib.fftw_destroy_plan(p)
        self.plans.clear()

    def __enter__(self):
        return self

    def __exit__(self,*args):
        self.close()


def samples(fn,x,n):
    fn(x)
    out = []
    for _ in range(n):
        start = time.perf_counter()
        fn(x)
        out.append(time.perf_counter()-start)
    return {"median":statistics.median(out),"min":min(out),"max":max(out),"samples":out}


def main():
    import ml_dtypes as md
    from qant_native_computing_toolkit import __version__, generic, native
    from qe_fft_operator import operator
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("plot",type=Path)
    p.add_argument("scf",type=Path)
    p.add_argument("--threads",type=int,choices=[1,2],required=True)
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
    d,_lower,upper,q = bounds(t,vs,20.)
    w = vs-vs.mean()
    devices = generic.get_available_npus()
    if not devices or not all("cpu_backend" in name for _,name in devices):
        raise ValueError("CPU only")

    def lift(x):
        y = np.zeros(m.shape,dtype=complex)
        y[m] = x
        return y

    def numpy_local(x):
        return apply_projected(lift(x),w,m)[m]

    def sdk_local(x):
        s = norm(x)
        return operator(lift(x/s),w,("sdk",)*3)[m]*s if s else np.zeros_like(x)

    def timed_sdk(x):
        # Same six axis transforms, measure packing, native call and other work.
        pieces = {"pack":0.,"native_dft":0.,"decode_and_scale":0.}
        s = norm(x)
        z = lift(x/s)
        for inverse,axes in ((True,range(3)),(False,reversed(range(3)))):
            for axis in axes:
                start = time.perf_counter()
                rows = np.ascontiguousarray(np.moveaxis(z,axis,-1))
                if inverse:
                    rows = rows.conj()
                packed = rows.astype(md.bcomplex32)
                pieces["pack"] += time.perf_counter()-start
                start = time.perf_counter()
                transformed = native.dft(packed)
                pieces["native_dft"] += time.perf_counter()-start
                start = time.perf_counter()
                transformed = transformed.astype(np.complex128)
                if inverse:
                    transformed = transformed.conj()
                z = np.moveaxis(transformed/np.sqrt(rows.shape[-1]),-1,axis)
                pieces["decode_and_scale"] += time.perf_counter()-start
            if inverse:
                z = z*w
        return z[m]*s,pieces

    x = make_state("decaying",m,t,vs,3334)
    reference = numpy_local(x)
    sdk_ref = sdk_local(x)
    result = {"threads":args.threads,"sdk_version":__version__,"devices":devices,
              "potential_sha256":hashlib.sha256(args.plot.read_bytes()).hexdigest(),
              "seed":3334,"grid":[90]*3,"basis":int(m.sum()),"shift_Ry":20.,"q":q,
              "numpy_seconds":samples(numpy_local,x,11),"sdk_seconds":samples(sdk_local,x,7)}
    with PlannedLocal(w,m,args.threads) as local:
        result["planning_seconds"] = local.planning_seconds
        result["fftw_relative_error"] = norm(local(x)-reference)/norm(reference)
        result["sdk_relative_error"] = norm(sdk_ref-reference)/norm(reference)
        if result["fftw_relative_error"]>1e-13:
            raise AssertionError("FFTW reference mismatch")
        result["fftw_seconds"] = samples(local,x,11)
        breakdown = []
        for _ in range(5):
            start = time.perf_counter()
            actual,row = timed_sdk(x)
            row["total"] = time.perf_counter()-start
            row["other"] = row["total"]-sum(row[k] for k in ("pack","native_dft","decode_and_scale"))
            np.testing.assert_array_equal(actual,sdk_ref)
            breakdown.append(row)
        result["sdk_breakdown_seconds"] = {k:statistics.median(r[k] for r in breakdown) for k in breakdown[0]}
        result["sdk_breakdown_samples"] = breakdown

        def apply(z):
            return d*z+local(z)

        b = d*x+reference
        result["solves"] = {"pcg":[],"sdk3":[]}
        for rep in range(3):
            for arm in (("pcg","sdk3") if rep%2==0 else ("sdk3","pcg")):
                sdk_times = []
                def direction(r,sdk_times=sdk_times):
                    z = r/d
                    for _ in range(2):
                        start = time.perf_counter()
                        wz = sdk_local(z)
                        sdk_times.append(time.perf_counter()-start)
                        z = (r-wz)/d
                    return z
                start = time.perf_counter()
                if arm=="pcg":
                    y,row = pcg(b,apply,d,1e-10,100)
                else:
                    y,row = refine_reuse(b,apply,direction,d,1e-10,50,upper)
                row["elapsed"] = time.perf_counter()-start
                row["sdk_seconds"] = sum(sdk_times)
                row["sdk_calls"] = len(sdk_times)
                row["independent_numpy_residual"] = norm(b-d*y-numpy_local(y))/norm(b)
                row["solution_error"] = norm(y-x)
                if not row["converged"] or row["independent_numpy_residual"]>1e-10:
                    raise AssertionError("solver acceptance")
                result["solves"][arm].append(row)
        btime = statistics.median(r["elapsed"] for r in result["solves"]["pcg"])
        overhead = statistics.median(r["elapsed"]-r["sdk_seconds"] for r in result["solves"]["sdk3"])
        available = btime-overhead
        result["pcg_median_seconds"] = btime
        result["hybrid_non_sdk_median_seconds"] = overhead
        result["hybrid_sdk_budget_seconds"] = available
        result["max_sdk_seconds_per_call"] = available/14 if available>0 else None
    args.output.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print(json.dumps({k:v for k,v in result.items() if k not in ("solves","sdk_breakdown_samples")}),flush=True)


if __name__ == "__main__":
    main()
