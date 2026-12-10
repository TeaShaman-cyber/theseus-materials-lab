"""Compare local circulant preconditioning with same residual guard and FP64 PCG."""
import argparse
import hashlib
import json
import time
from pathlib import Path

import ml_dtypes as md
import numpy as np
from block_preconditioner import BlockPlan
from conditioning import bounds
from fftw_baseline import PlannedLocal
from gamma_packing import compact_balanced_pair, project_gamma, reflection_indices
from paired_solver import solve_hybrid_pair, solve_pcg_pair
from projected import apply_projected, basis, crop_spectrum
from refinement import norm
from spectrum import load_plot


def main():
    from qant_native_computing_toolkit import __version__, generic, native
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('plot',type=Path)
    p.add_argument('scf',type=Path)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--strong-mode',action='store_true')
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
    vs=(np.fft.ifftn(c)*c.size).real
    w=vs-vs.mean()
    wc=np.fft.fftn(w)/w.size
    wc[0,0,0]=0
    top=np.array(np.unravel_index(np.argmax(np.abs(wc)),wc.shape))
    step=tuple(int(x) for x in (top+45)%90-45) if args.strong_mode else None
    axis_energy=sum(np.sum(np.abs(wc[tuple(slice(None) if j==i else 0 for j in range(3))])**2) for i in range(3))/np.sum(np.abs(wc)**2)
    devices=generic.get_available_npus()
    if m.sum()!=34881 or not devices or not all('cpu_backend' in name for _,name in devices):
        raise ValueError('unexpected basis or non-CPU device')
    def lift(x):
        a=np.zeros(m.shape,complex);a[m]=x
        return a
    def sdk(a):
        return native.dft(np.ascontiguousarray(a,dtype=md.bcomplex32)).astype(complex)
    result={'sdk':__version__,'devices':devices,'seed':3335,'potential_sha256':hashlib.sha256(args.plot.read_bytes()).hexdigest(),'basis':int(m.sum()),'axis_energy_fraction':float(axis_energy),'displacement':step,'cases':{}}
    with PlannedLocal(w,m,2) as fftw:
        for case in ('equal','imbalanced'):
            shifts=[20.,20.] if case=='equal' else [20.,40.]
            d,lower,upper,_=zip(*(bounds(t,vs,s) for s in shifts))
            rng=np.random.default_rng(3335)
            def state(decay):
                x=np.fft.fftn(rng.normal(size=m.shape),norm='ortho')[m]
                if decay:
                    x/=1+t
                return x/norm(x)
            targets=[state(True),state(case=='equal')*(1. if case=='equal' else 1e-3)]
            def exact(i,x):
                return d[i]*x+apply_projected(lift(x),w,m)[m]
            b=[exact(i,x) for i,x in enumerate(targets)]
            def exact_batch(active):
                if len(active)==2:
                    a,z=compact_balanced_pair(active[0],active[1],fftw,j)
                    local={0:a,1:z}
                else:
                    local={i:fftw(x) for i,x in active.items()}
                return {i:d[i]*x+local[i] for i,x in active.items()}
            start=time.perf_counter()
            plans=[BlockPlan(w,m,d[i],2,displacement=step) for i in range(2)]
            setup=time.perf_counter()-start
            res={'setup_seconds':setup,'blocks':[p.blocks for p in plans],'min_block_eigenvalue':[p.min_eigenvalue for p in plans],'spectral_range':[[float(p.spectral.min()),float(p.spectral.max())] for p in plans],'arms':{}}
            def check(rows):
                out=[]
                for i,(x,row) in enumerate(rows):
                    value=norm(b[i]-exact(i,x))/norm(b[i])
                    if row['converged']!=(value<=1e-10):
                        raise AssertionError('false convergence')
                    out.append({**row,'independent_residual':value,'solution_error':norm(x-targets[i])/norm(targets[i])})
                return out
            start=time.perf_counter()
            rows,calls=solve_pcg_pair(b,d,exact_batch,1e-10,100)
            res['arms']['pcg']={'seconds':time.perf_counter()-start,'exact':calls,'bands':check(rows)}
            for method in ('diagonal','block','circulant','sdk','digital_poly2'):
                for plan in plans:
                    plan.count=0
                direction_seconds=[0.]
                def direction(active):
                    start=time.perf_counter()
                    out={}
                    for i,r in active.items():
                        if method=='diagonal':
                            z=r/d[i]
                        elif method=='digital_poly2':
                            z=r/d[i]
                            for _ in range(2):
                                grid=lift(z).astype(np.complex64)
                                wz=np.fft.fftn(w.astype(np.float32)*np.fft.ifftn(grid,norm='ortho'),norm='ortho')[m]
                                z=(r-wz)/d[i]
                        else:
                            s=norm(r)
                            z=plans[i].apply(r/s,'block' if method=='block' else 'circulant',sdk if method=='sdk' else np.fft.fft)*s if s else r.copy()
                        out[i]=project_gamma(z,j)
                    direction_seconds[0]+=time.perf_counter()-start
                    return out
                start=time.perf_counter()
                rows,schedule=solve_hybrid_pair(b,d,direction,exact_batch,1e-10,100,upper)
                seconds=time.perf_counter()-start
                res['arms'][method]={'seconds':seconds,'direction_seconds':direction_seconds[0],'schedule':schedule,'native_transforms':sum(p.count for p in plans) if method=='sdk' else 0,'bands':check(rows)}
                print(case,method,seconds,schedule,[(r['iterations'],r['independent_residual']) for r in res['arms'][method]['bands']],flush=True)
            result['cases'][case]=res
    args.output.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
