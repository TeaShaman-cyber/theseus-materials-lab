"""Gamma pair packing and host-packed Q.ANT axis chain (CPU SDK only)."""
import argparse
import hashlib
import json
from pathlib import Path

import ml_dtypes as md
import numpy as np
from conditioning import bounds
from fftw_baseline import PlannedLocal, samples
from projected import apply_projected, basis, crop_spectrum
from refinement import norm
from spectrum import load_plot


def split_pair(z):
    reflected = z[np.ix_(*[(-np.arange(n))%n for n in z.shape])].conj()
    return (z+reflected)/2, (z-reflected)/(2j)


def balanced_pair(x,y,op):
    a,b = norm(x),norm(y)
    if a == 0 or b == 0:
        return (op(x) if a else np.zeros_like(x),
                op(y) if b else np.zeros_like(y))
    u,v = split_pair(op(x/a+1j*y/b))
    return u*a,v*b


def reflection_indices(mask):
    """Index of -G in compact Boolean-mask order; require reflection closure."""
    if mask.dtype != bool or not mask.ndim:
        raise ValueError('Boolean non-scalar mask required')
    ids = np.flatnonzero(mask)
    coords = np.unravel_index(ids,mask.shape)
    reflected = np.ravel_multi_index(tuple((-c)%n for c,n in zip(coords,mask.shape)),mask.shape)
    index = np.searchsorted(ids,reflected)
    if np.any(index>=ids.size) or not np.array_equal(ids[index],reflected):
        raise ValueError('basis is not closed under conjugate reflection')
    return index


def project_gamma(z,index):
    """Orthogonal projection onto the real Gamma subspace."""
    return (z+z[index].conj())/2


def compact_split_pair(z,index):
    reflected = z[index].conj()
    return (z+reflected)/2,(z-reflected)/(2j)


def compact_balanced_pair(x,y,op,index):
    a,b = norm(x),norm(y)
    if a==0 or b==0:
        return (op(x/a)*a if a else np.zeros_like(x),
                op(y/b)*b if b else np.zeros_like(y))
    u,v = compact_split_pair(op(x/a+1j*y/b),index)
    return u*a,v*b


def packed_operator(x,v):
    from qant_native_computing_toolkit import native
    # F is the unnormalized negative-exponent DFT.
    # F(V conj(F(conj(x)))) / N, with 1/N absorbed into V.
    z = np.ascontiguousarray(x.conj()).astype(md.bcomplex32)
    for axis in range(3):
        rows = np.ascontiguousarray(np.moveaxis(z,axis,-1))
        z = np.moveaxis(native.dft(rows),-1,axis)
    z = (z.astype(np.complex64).conj()*np.asarray(v/x.size,dtype=np.float32)).astype(md.bcomplex32)
    for axis in reversed(range(3)):
        rows = np.ascontiguousarray(np.moveaxis(z,axis,-1))
        z = np.moveaxis(native.dft(rows),-1,axis)
    return z.astype(np.complex128)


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
    _,_,_,q = bounds(t,vs,20.)
    w = vs-vs.mean()
    devices = generic.get_available_npus()
    if not devices or not all("cpu_backend" in name for _,name in devices):
        raise ValueError("CPU only")
    rng = np.random.default_rng(3335)
    def state():
        z = np.fft.fftn(rng.normal(size=m.shape),norm="ortho")*m
        z[m] /= 1+t
        return z/norm(z)
    x,y = state(),state()
    def exact(z):
        return apply_projected(z,w,m)
    def old(z):
        s = norm(z)
        return operator(z/s,w,("sdk",)*3)*m*s
    def new(z):
        s = norm(z)
        return packed_operator(z/s,w)*m*s
    def pair(z,op):
        return split_pair(op(z[0]+1j*z[1]))
    def separate(z,op):
        return tuple(op(a) for a in z)
    result = {"sdk":__version__,"devices":devices,"numpy":np.__version__,"ml_dtypes":md.__version__,
              "potential_sha256":hashlib.sha256(a.plot.read_bytes()).hexdigest(),
              "seed":3335,"basis":int(m.sum()),"q":q,"errors":[]}
    for ratio in (1.,.1,.01,.001):
        inp = (x,y*ratio)
        ref = separate(inp,exact)
        row = {"ratio":ratio}
        for name,fn in (("fp64_pair",lambda z:pair(z,exact)),
                        ("sdk_separate",lambda z:separate(z,old)),
                        ("sdk_pair",lambda z:pair(z,old)),
                        ("packed_separate",lambda z:separate(z,new)),
                        ("packed_pair",lambda z:pair(z,new)),
                        ("balanced_packed_pair",lambda z:balanced_pair(*z,new))):
            vals = fn(inp)
            row[name] = [norm(a-b)/norm(b) for a,b in zip(vals,ref)]
        if max(row["fp64_pair"])>1e-12:
            raise AssertionError("Gamma identity")
        result["errors"].append(row)
        print(row,flush=True)
    # Normalize each band independently before pairing as a leakage control.
    result["timing"] = {}
    inp = (x,y)
    for name,fn in (("sdk_separate",lambda z:separate(z,old)),
                    ("sdk_pair",lambda z:pair(z,old)),
                    ("packed_separate",lambda z:separate(z,new)),
                    ("packed_pair",lambda z:pair(z,new)),
                    ("balanced_packed_pair",lambda z:balanced_pair(*z,new))):
        result["timing"][name] = samples(fn,inp,7)
    with PlannedLocal(w,m,2) as fftw:
        def fftw_grid(z):
            out = np.zeros(m.shape,dtype=complex)
            out[m] = fftw(z[m])
            return out
        result["timing"]["fftw_pair"] = samples(lambda z:pair(z,fftw_grid),inp,11)
        result["fftw_pair_errors"] = [norm(a-b)/norm(b) for a,b in zip(pair(inp,fftw_grid),separate(inp,exact))]
    a.output.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("timing", {k:v["median"] for k,v in result["timing"].items()},flush=True)


if __name__ == "__main__":
    main()
