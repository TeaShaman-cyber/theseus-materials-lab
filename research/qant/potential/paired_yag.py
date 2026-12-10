"""Gamma-paired mixed-precision correction, real YAG potential, CPU SDK only."""
import argparse
import hashlib
import json
import time
from pathlib import Path

import numpy as np
from conditioning import bounds
from fftw_baseline import PlannedLocal
from gamma_packing import (balanced_pair, compact_balanced_pair, compact_split_pair,
                           packed_operator, project_gamma, reflection_indices, split_pair)
from paired_solver import solve_hybrid_pair, solve_pair, solve_pcg_pair
from projected import apply_projected, basis, crop_spectrum
from refinement import norm, pcg
from spectrum import load_plot


def main():
    from qant_native_computing_toolkit import __version__, generic
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('plot',type=Path)
    p.add_argument('scf',type=Path)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--case',choices=['equal','imbalanced'],required=True)
    p.add_argument('--compact',action='store_true')
    p.add_argument('--project-single',action='store_true')
    p.add_argument('--pair-fp64',action='store_true')
    p.add_argument('--native16',action='store_true')
    p.add_argument('--native-method',choices=('hybrid6','hybrid9','prime9','pruned9'),default='hybrid6')
    p.add_argument('--digital-fp32',action='store_true')
    args = p.parse_args()
    if args.digital_fp32 and not args.native16:
        p.error('--digital-fp32 requires --native16')
    if args.native16 and not (args.compact and args.project_single and args.pair_fp64):
        p.error('--native16 requires compact projected paired FP64 mode')
    if args.pair_fp64 and not (args.compact and args.project_single):
        p.error('--pair-fp64 requires --compact --project-single')
    if args.project_single and not args.compact:
        p.error('--project-single requires --compact')
    v,info = load_plot(args.plot)
    if v.shape != (128,)*3 or info['nat'] != 80 or info['ecutwfc'] != 50:
        raise ValueError('unexpected YAG calculation')
    cell=np.array([list(map(float,s.split())) for s in args.scf.read_text().split('CELL_PARAMETERS angstrom\n')[1].splitlines()[:3]])
    m=basis((90,)*3,cell,50)
    bvec=2*np.pi*0.529177210903*np.linalg.inv(cell).T
    g=np.meshgrid(*[np.fft.fftfreq(90)*90]*3,indexing='ij',sparse=True)
    t=sum(sum(g[i]*bvec[i,j] for i in range(3))**2 for j in range(3))[m]
    if m.sum()!=34881:
        raise ValueError('basis mismatch')
    reflection=reflection_indices(m)
    c=crop_spectrum(np.fft.fftn(v)/v.size,90)
    vs=(np.fft.ifftn(c)*c.size).real
    w=vs-vs.mean()
    devices=generic.get_available_npus()
    if not devices or not all('cpu_backend' in name for _,name in devices):
        raise ValueError('CPU only')
    shifts=[20.,20.] if args.case=='equal' else [20.,40.]
    ratio=1. if args.case=='equal' else 1e-3
    d,lower,upper,q=zip(*(bounds(t,vs,s) for s in shifts))
    rng=np.random.default_rng(3335)
    def lift(x):
        y=np.zeros(m.shape,dtype=complex)
        y[m]=x
        return y
    def state(decay):
        z=np.fft.fftn(rng.normal(size=m.shape),norm='ortho')[m]
        if decay:
            z/=1+t
        return z/norm(z)
    targets=[state(True),state(args.case=='equal')*ratio]
    def exact(i,x):
        return d[i]*x+apply_projected(lift(x),w,m)[m]
    b=[exact(i,x) for i,x in enumerate(targets)]
    tol=1e-10
    results={}
    def checked(i,x,row):
        rr=norm(b[i]-exact(i,x))
        row['independent_residual']=rr/norm(b[i])
        row['relative_solution_gamma_defect']=norm(x-x[reflection].conj())/norm(x) if norm(x) else 0.
        row['relative_solution_error']=norm(x-targets[i])/norm(targets[i])
        row['solution_bound']=rr/(lower[i]*norm(targets[i]))
        if row['relative_solution_error']>row['solution_bound']+1e-12:
            raise AssertionError('lower gain')
        if row['converged']!=(row['independent_residual']<=tol):
            raise AssertionError('false convergence')
        return row
    with PlannedLocal(w,m,2) as fftw:
        apply=[lambda x,i=i:d[i]*x+fftw(x) for i in range(2)]
        start=time.perf_counter()
        rows=[pcg(b[i],apply[i],d[i],tol,100) for i in range(2)]
        results['pcg']={'seconds':time.perf_counter()-start,'bands':[checked(i,x,r) for i,(x,r) in enumerate(rows)]}
        def exact_batch(active):
            if len(active)==2:
                if args.compact:
                    x,y=compact_balanced_pair(active[0],active[1],fftw,reflection)
                    local={0:x,1:y}
                else:
                    x,y=balanced_pair(lift(active[0]),lift(active[1]),lambda z:lift(fftw(z[m])))
                    local={0:x[m],1:y[m]}
            else:
                local={i:fftw(z) for i,z in active.items()}
            return {i:d[i]*z+local[i] for i,z in active.items()}
        start=time.perf_counter()
        rows,counts=solve_pcg_pair(b,d,exact_batch,tol,100)
        results['pcg_paired']={'seconds':time.perf_counter()-start,'operator_calls':counts,
                               'bands':[checked(i,x,r) for i,(x,r) in enumerate(rows)]}
        print('pcg_paired',results['pcg_paired']['seconds'],counts,flush=True)
        native_op=None
        if args.native16:
            import ml_dtypes as md
            from qant_native_computing_toolkit import native
            from dft90_native16 import DFT16, local_operator, pruned_local_operator
            native_op=DFT16(lambda a:native.dft(np.ascontiguousarray(a,dtype=md.bcomplex32)).astype(np.complex64 if args.digital_fp32 else np.complex128),digital_dtype=np.complex64 if args.digital_fp32 else np.complex128)
        def raw(z):
            if args.native16:
                return (pruned_local_operator(lift(z),w,m,native_op,'prime9') if args.native_method=='pruned9' else local_operator(lift(z),w,native_op,args.native_method))[m]
            if args.compact:
                return packed_operator(lift(z),w)[m]
            return packed_operator(z,w)*m
        def normalized_raw(x):
            s=norm(x)
            return raw(x/s)*s if s else np.zeros_like(x)
        for arm in (('balanced',) if args.native16 else ('separate','balanced','unbalanced')):
            if arm=='unbalanced' and args.case=='equal':
                continue
            calls={1:0,2:0}
            ratios=[]
            defects=[]
            raw_defects=[]
            def single(x):
                y=normalized_raw(x)
                if args.compact and norm(y)>0:
                    raw_defects.append(norm(y-y[reflection].conj())/norm(y))
                return project_gamma(y,reflection) if args.project_single else y
            started=time.perf_counter()
            def direction(active):
                z={i:r/d[i] for i,r in active.items()}
                for _ in range(2):
                    grid=z if args.compact else {i:lift(x) for i,x in z.items()}
                    if len(grid)==2 and arm!='separate' and all(norm(x)>0 for x in grid.values()):
                        a,bn=map(norm,grid.values())
                        ratios.append(min(a,bn)/max(a,bn))
                        calls[2]+=1
                        if arm=='balanced':
                            if args.compact:
                                wx,wy=compact_balanced_pair(grid[0],grid[1],raw,reflection)
                            else:
                                wx,wy=balanced_pair(grid[0],grid[1],raw)
                        else:
                            mixed=normalized_raw(grid[0]+1j*grid[1])
                            wx,wy=compact_split_pair(mixed,reflection) if args.compact else split_pair(mixed)
                        wz={0:wx,1:wy}
                    else:
                        calls[1]+=sum(norm(x)>0 for x in grid.values())
                        wz={i:single(x) for i,x in grid.items()}
                    if not args.compact:
                        wz={i:x[m] for i,x in wz.items()}
                    defects.extend(norm(x-x[reflection].conj())/norm(x) for x in wz.values() if norm(x)>0)
                    z={i:(r-wz[i])/d[i] for i,r in active.items()}
                return z
            exact_counts=None
            if args.pair_fp64 and arm=='balanced':
                rows,schedule=solve_hybrid_pair(b,d,direction,exact_batch,tol,50,upper)
                rounds,exact_counts=schedule['direction'],schedule['exact']
            else:
                rows,rounds=solve_pair(b,apply,d,direction,tol,50,upper)
            seconds=time.perf_counter()-started
            results[arm]={'seconds':seconds,'operator_calls':calls,'outer_rounds':rounds,'exact_batch_calls':exact_counts,'norm_ratios':ratios,'max_relative_gamma_defect':max(defects,default=0.),'max_single_raw_gamma_defect':max(raw_defects,default=0.),
                          'bands':[checked(i,x,r) for i,(x,r) in enumerate(rows)],'native16_transforms':native_op.transforms if native_op else None,'native16_batches':native_op.batches if native_op else None}
            print(arm,seconds,calls,[(r['iterations'],r['independent_residual'],r['fallbacks']) for r in results[arm]['bands']],flush=True)
    report={'case':args.case,'compact':args.compact,'project_single':args.project_single,'pair_fp64':args.pair_fp64,'native16':args.native16,'native_method':args.native_method,'digital_fp32':args.digital_fp32,'ratio':ratio,'shifts':shifts,'lower':lower,'upper':upper,'q':q,'basis':int(m.sum()),'tol':tol,
            'sdk':__version__,'devices':devices,'numpy':np.__version__,'seed':3335,'potential_sha256':hashlib.sha256(args.plot.read_bytes()).hexdigest(),'results':results}
    args.output.write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
