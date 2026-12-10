"""Shift-equivariance averaging for DFT16: CPU SDK and synthetic errors only."""
import argparse
import json
from pathlib import Path

import numpy as np


def shift_average(x, op, k):
    """Average transformed outputs over a subgroup of cyclic shifts."""
    if x.shape[-1]!=16 or k not in (1,2,4,8,16):
        raise ValueError('DFT16 and subgroup order dividing 16 required')
    shifts=np.arange(0,16,16//k)
    stacked=np.stack([np.roll(x,int(s),axis=-1) for s in shifts])
    out=np.asarray(op(stacked.reshape(-1,16)),dtype=np.complex128).reshape(stacked.shape)
    phase=np.exp(2j*np.pi*shifts[:,None]*np.arange(16)/16)
    return np.mean(out*phase.reshape((k,)+(1,)*(x.ndim-1)+(16,)),axis=0)


def error_summary(y,ref):
    err=np.linalg.norm(y-ref,axis=-1)/np.linalg.norm(ref,axis=-1)
    return {'median':float(np.median(err)),'p95':float(np.quantile(err,.95)),
            'max':float(np.max(err)),'rms':float(np.sqrt(np.mean(err**2)))}


def guarded_parity(x,y):
    """Project onto dominant half-turn sector only with an a priori safe guard.

    Exact arithmetic: discarded output norm > 2 * true discarded norm implies
    strict error decrease. The floating margin is conservative, not certified.
    """
    if x.shape!=y.shape or x.shape[-1]!=16:
        raise ValueError('matching DFT16 inputs and outputs required')
    x=np.asarray(x,dtype=np.complex128)
    y=np.asarray(y,dtype=np.complex128)
    rolled=np.roll(x,8,axis=-1)
    plus=np.linalg.norm((x+rolled)/2,axis=-1)
    minus=np.linalg.norm((x-rolled)/2,axis=-1)
    even=plus>=minus
    keep=(np.arange(16)%2==np.where(even,0,1)[...,None])
    true_leak=4*np.minimum(plus,minus)
    out_leak=np.linalg.norm(np.where(keep,0,y),axis=-1)
    margin=64*np.finfo(float).eps*(np.linalg.norm(y,axis=-1)+4*np.linalg.norm(x,axis=-1))
    accepted=out_leak>2*true_leak+margin
    return np.where(accepted[...,None]&~keep,0,y),accepted


def clip_parity_norms(x,y):
    """Project onto product of parity-sector balls with known Parseval radii.

    Exact arithmetic guarantees nonincrease in Euclidean error. Numerical
    radii use FP64 and a conservative margin, not certified interval bounds.
    """
    if x.shape!=y.shape or x.shape[-1]!=16:
        raise ValueError('matching DFT16 inputs and outputs required')
    x=np.asarray(x,dtype=np.complex128)
    out=np.array(y,dtype=np.complex128,copy=True)
    rolled=np.roll(x,8,axis=-1)
    changed=np.zeros(x.shape[:-1],dtype=bool)
    for parity,sign in ((0,1),(1,-1)):
        radius=4*np.linalg.norm((x+sign*rolled)/2,axis=-1)
        radius*=1+64*np.finfo(float).eps
        sector=out[...,parity::2]
        magnitude=np.linalg.norm(sector,axis=-1)
        over=magnitude>radius
        scale=np.ones_like(radius)
        np.divide(radius,magnitude,out=scale,where=over)
        sector*=scale[...,None]
        changed|=over
    return out,changed


def main():
    import ml_dtypes as md
    from qant_native_computing_toolkit import __version__, generic, native
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,required=True)
    a=p.parse_args()
    devices=generic.get_available_npus()
    if not devices or not all('cpu_backend' in name for _,name in devices):
        raise ValueError('CPU only')
    def sdk(x):
        return native.dft(np.ascontiguousarray(x,dtype=md.bcomplex32)).astype(np.complex128)
    rng=np.random.default_rng(3336)
    n=512
    z=rng.normal(size=(n,16))+1j*rng.normal(size=(n,16))
    modes=np.exp(2j*np.pi*rng.integers(0,16,size=(n,1))*np.arange(16)/16)
    sparse=z*(rng.random(z.shape)<.2)
    sparse[:,0]=z[:,0]
    populations={'gaussian':z,'decaying':z/(1+np.arange(16))**2,
                 'sparse':sparse,'single_mode':modes,'weak_modes':modes+1e-3*z}
    result={'sdk':__version__,'devices':devices,'seed':3336,'n_per_population':n,'numpy':np.__version__,'ml_dtypes':md.__version__,'results':{}}
    for name,x in populations.items():
        x=x/np.linalg.norm(x,axis=-1,keepdims=True)
        ref=np.fft.fft(x)
        base=sdk(x)
        clipped,changed=clip_parity_norms(x,base)
        row={'clip_parity':{**error_summary(clipped,ref),'changed':int(changed.sum())},'input_quantization':error_summary(np.fft.fft(x.astype(md.bcomplex32).astype(np.complex128)),ref),
             'repeat_max_abs':float(np.max(np.abs(sdk(x)-base))), 'subgroups':{}}
        for k in (1,2,4,8,16):
            y=shift_average(x,sdk,k)
            row['subgroups'][k]={**error_summary(y,ref),'improved_fraction':float(np.mean(np.linalg.norm(y-ref,axis=-1)<np.linalg.norm(base-ref,axis=-1)))}
        result['results'][name]=row
        print(name,[(k,round(v['median']*100,4),round(v['p95']*100,4)) for k,v in row['subgroups'].items()],flush=True)
    result['guarded_parity']={}
    half=rng.normal(size=(n,8))+1j*rng.normal(size=(n,8))
    sign=np.where(np.arange(n)%2==0,1,-1)[:,None]
    pure=np.concatenate((half,sign*half),axis=-1)
    pure/=np.linalg.norm(pure,axis=-1,keepdims=True)
    noise=rng.normal(size=pure.shape)+1j*rng.normal(size=pure.shape)
    noise/=np.linalg.norm(noise,axis=-1,keepdims=True)
    for level in (0.,1e-4,1e-3,1e-2,.1):
        x=pure+level*noise
        ref=np.fft.fft(x)
        raw=sdk(x)
        projected,accepted=guarded_parity(x,raw)
        clipped,changed=clip_parity_norms(x,raw)
        before=np.linalg.norm(raw-ref,axis=-1)
        if np.any(np.linalg.norm(clipped-ref,axis=-1)>before+1e-12):
            raise AssertionError('clip failed')
        after=np.linalg.norm(projected-ref,axis=-1)
        if np.any(after>before+1e-12):
            raise AssertionError('guard failed')
        result['guarded_parity'][str(level)]={'clip_changed':int(changed.sum()),'clip_parity':error_summary(clipped,ref),'accepted':int(accepted.sum()),'baseline':error_summary(raw,ref),'projected':error_summary(projected,ref),'max_error_increase':float(np.max(after-before))}
        print('guard',level,int(accepted.sum()),result['guarded_parity'][str(level)],flush=True)
    a.output.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
