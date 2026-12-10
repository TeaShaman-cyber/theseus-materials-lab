"""One paired real YAG local operator with hardware-constrained DFT lengths."""
import argparse
import hashlib
import json
import time
from pathlib import Path

import ml_dtypes as md
import numpy as np
from dft90_native16 import DFT16, pruned_local_operator, transform_axis
from gamma_packing import compact_balanced_pair, packed_operator, reflection_indices
from global_spectral import SpectralCorrection, low_modes
from projected import apply_projected, basis, crop_spectrum
from refinement import norm
from spectrum import load_plot


def main():
    from qant_native_computing_toolkit import __version__, generic, native
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('plot',type=Path)
    p.add_argument('scf',type=Path)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--global-correction',action='store_true')
    p.add_argument('--factorization',action='store_true')
    args=p.parse_args()
    if args.factorization and args.global_correction:
        p.error('choose one experiment')
    v,info=load_plot(args.plot)
    if v.shape!=(128,)*3 or info['nat']!=80 or info['ecutwfc']!=50:
        raise ValueError('unexpected YAG calculation')
    cell=np.array([list(map(float,s.split())) for s in args.scf.read_text().split('CELL_PARAMETERS angstrom\n')[1].splitlines()[:3]])
    m=basis((90,)*3,cell,50)
    if m.sum()!=34881:
        raise ValueError('basis mismatch')
    j=reflection_indices(m)
    bvec=2*np.pi*0.529177210903*np.linalg.inv(cell).T
    g=np.meshgrid(*[np.fft.fftfreq(90)*90]*3,indexing='ij',sparse=True)
    t=sum(sum(g[i]*bvec[i,k] for i in range(3))**2 for k in range(3))[m]
    c=crop_spectrum(np.fft.fftn(v)/v.size,90)
    w=(np.fft.ifftn(c)*c.size).real
    w-=w.mean()
    devices=generic.get_available_npus()
    if not devices or not all('cpu_backend' in name for _,name in devices):
        raise ValueError('CPU only')
    rng=np.random.default_rng(3335)
    def state(decay):
        x=np.fft.fftn(rng.normal(size=m.shape),norm='ortho')[m]
        if decay:
            x/=1+t
        return x/norm(x)
    x,y=state(True),state(False)*1e-3
    def lift(z):
        a=np.zeros(m.shape,complex)
        a[m]=z
        return a
    refs=[apply_projected(lift(z),w,m)[m] for z in (x,y)]
    def sdk(a):
        return native.dft(np.ascontiguousarray(a,dtype=md.bcomplex32)).astype(np.complex128)
    result={'sdk':__version__,'devices':devices,'seed':3335,'basis':int(m.sum()),'ratio':.001,
            'potential_sha256':hashlib.sha256(args.plot.read_bytes()).hexdigest(),'results':{}}
    arms=(('hybrid6',False),) if args.global_correction else (('direct',False),('hybrid6',False),('hybrid6',True),('bluestein',False),('bluestein',True))
    if args.factorization:
        arms=tuple((name,False) for name in ('hybrid6','hybrid9','prime9','pruned6','pruned9'))
    for method,clip in arms:
        op=DFT16(sdk,clip)
        def local(z):
            grid=lift(z)
            if method=='direct':
                return packed_operator(grid,w)[m]
            if method in ('pruned6','pruned9'):
                return pruned_local_operator(grid,w,m,op,'hybrid6' if method=='pruned6' else 'prime9')[m]
            for axis in range(3):
                grid=transform_axis(grid,axis,op,method,inverse=True)
            grid*=w
            for axis in reversed(range(3)):
                grid=transform_axis(grid,axis,op,method)
            return grid[m]
        start=time.perf_counter()
        a,b=compact_balanced_pair(x,y,local,j)
        row={'seconds':time.perf_counter()-start,'relative_errors':[norm(z-r)/norm(r) for z,r in zip((a,b),refs)],
             'native16_transforms':op.transforms if method!='direct' else None,'batches':op.batches if method!='direct' else None,
             'clipped_fraction':op.changed/op.transforms if op.transforms else None}
        if args.global_correction:
            row['global_corrections']={}
            for budget in (1,9,33,129):
                ids=low_modes(t,j,budget)
                start=time.perf_counter()
                correction=SpectralCorrection(w,m,ids)
                setup=time.perf_counter()-start
                start=time.perf_counter()
                corrected=[correction.correct(u,z) for u,z in zip((x,y),(a,b))]
                elapsed=time.perf_counter()-start
                errors=[norm(z-r)/norm(r) for z,r in zip(corrected,refs)]
                if any(e>old+1e-12 for e,old in zip(errors,row['relative_errors'])):
                    raise AssertionError('global correction worsened result')
                row['global_corrections'][str(budget)]={'selected':len(ids),'relative_errors':errors,'setup_seconds':setup,'apply_seconds':elapsed,'row_bytes':correction.rows.nbytes,'error_energy_removed':[1-(e/old)**2 for e,old in zip(errors,row['relative_errors'])]}
                print('global',budget,row['global_corrections'][str(budget)],flush=True)
        result['results'][f'{method}_{int(clip)}']=row
        print(method,clip,row,flush=True)
    args.output.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
