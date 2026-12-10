"""Matched packed operator benchmark, with QE log cross-check of PW sticks."""
import argparse
import hashlib
import json
import re
import statistics
import time
from pathlib import Path

import ml_dtypes as md
import numpy as np
from dft90_native16 import DFT16, pruned_local_operator
from fftw_baseline import PlannedLocal
from fftw_sticks import PlannedSticks
from gamma_packing import compact_balanced_pair, reflection_indices
from projected import apply_projected, basis, crop_spectrum
from refinement import norm
from spectrum import load_plot


def main():
    from qant_native_computing_toolkit import __version__, generic, native
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('plot',type=Path)
    p.add_argument('scf',type=Path)
    p.add_argument('qe_log',type=Path)
    p.add_argument('--output',type=Path,required=True)
    args=p.parse_args()
    v,info=load_plot(args.plot)
    if v.shape!=(128,)*3 or info['nat']!=80 or info['ecutwfc']!=50:
        raise ValueError('unexpected YAG')
    cell=np.array([list(map(float,s.split())) for s in args.scf.read_text().split('CELL_PARAMETERS angstrom\n')[1].splitlines()[:3]])
    m=basis((90,)*3,cell,50)
    j=reflection_indices(m)
    bvec=2*np.pi*0.529177210903*np.linalg.inv(cell).T
    g=np.meshgrid(*[np.fft.fftfreq(90)*90]*3,indexing='ij',sparse=True)
    t=sum(sum(g[i]*bvec[i,k] for i in range(3))**2 for k in range(3))[m]
    c=crop_spectrum(np.fft.fftn(v)/v.size,90)
    w=(np.fft.ifftn(c)*c.size).real
    w-=w.mean()
    log=args.qe_log.read_text()
    count=re.search(r'^\s*Sum\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)',log,re.M)
    if not count or 'Using Slab Decomposition' not in log:
        raise ValueError('expected QE slab log')
    counts=list(map(int,count.groups()))
    if counts[2]!=int(m.any(axis=2).sum()) or counts[5]!=int(m.sum()):
        raise AssertionError('QE logged support mismatch')
    rng=np.random.default_rng(3335)
    def state(decay):
        x=np.fft.fftn(rng.normal(size=m.shape),norm='ortho')[m]
        if decay:
            x/=1+t
        return x/norm(x)
    x,y=state(True),state(False)*1e-3
    def lift(z):
        a=np.zeros(m.shape,complex);a[m]=z
        return a
    refs=[apply_projected(lift(z),w,m)[m] for z in (x,y)]
    devices=generic.get_available_npus()
    if not devices or not all('cpu_backend' in name for _,name in devices):
        raise ValueError('CPU only')
    timings={'pack':0.,'native':0.,'decode':0.}
    def backend(a):
        start=time.perf_counter()
        packed=np.ascontiguousarray(a,dtype=md.bcomplex32)
        mid=time.perf_counter()
        result=native.dft(packed)
        done=time.perf_counter()
        out=result.astype(np.complex64)
        timings['pack']+=mid-start
        timings['native']+=done-mid
        timings['decode']+=time.perf_counter()-done
        return out
    op=DFT16(backend,digital_dtype=np.complex64)
    def sdk(z):
        return pruned_local_operator(lift(z),w,m,op,'prime9')[m]
    result={'sdk':__version__,'devices':devices,'seed':3335,'qe_log_sha256':hashlib.sha256(args.qe_log.read_bytes()).hexdigest(),'potential_sha256':hashlib.sha256(args.plot.read_bytes()).hexdigest(),'qe_logged_counts':counts,'basis':int(m.sum()),'threads':2,'results':{}}
    with PlannedLocal(w,m,2) as dense, PlannedSticks(w,m,2) as sticks:
        result['stick_counts']=sticks.line_counts
        result['planning_seconds']={'dense':dense.planning_seconds,'sticks':sticks.planning_seconds}
        arms={'dense_fftw':dense,'stick_fftw':sticks,'native16_fp32':sdk}
        for name,f in arms.items():
            a,b=compact_balanced_pair(x,y,f,j)
            err=[norm(z-r)/norm(r) for z,r in zip((a,b),refs)]
            if name!='native16_fp32' and max(err)>1e-12:
                raise AssertionError('exact baseline mismatch')
            result['results'][name]={'errors':err,'samples':[]}
        result['sdk_breakdown']=[]
        for rep in range(9):
            names=list(arms)
            for name in names[rep%3:]+names[:rep%3]:
                if name=='native16_fp32':
                    for key in timings:
                        timings[key]=0.
                start=time.perf_counter()
                compact_balanced_pair(x,y,arms[name],j)
                elapsed=time.perf_counter()-start
                result['results'][name]['samples'].append(elapsed)
                if name=='native16_fp32':
                    result['sdk_breakdown'].append({**timings,'other':elapsed-sum(timings.values()),'total':elapsed})
        for name,row in result['results'].items():
            row['median']=statistics.median(row['samples'])
            row['min']=min(row['samples']);row['max']=max(row['samples'])
        result['sdk_breakdown_median']={k:statistics.median(r[k] for r in result['sdk_breakdown']) for k in result['sdk_breakdown'][0]}
        result['native16_per_operator']=op.transforms//10
        result['native_batches_per_operator']=op.batches//10
    args.output.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print(json.dumps(result,indent=2),flush=True)


if __name__=='__main__':
    main()
