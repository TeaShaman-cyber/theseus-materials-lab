"""DFT90 with only DFT16 accelerator calls; selectable digital precision."""
import argparse
import json
from pathlib import Path

import numpy as np
from dft16_symmetry import clip_parity_norms, error_summary


class DFT16:
    def __init__(self, backend, clip=False, digital_dtype=np.complex128):
        self.dtype=np.dtype(digital_dtype)
        if self.dtype not in (np.dtype(np.complex64),np.dtype(np.complex128)):
            raise ValueError('digital complex64 or complex128 required')
        self.backend=backend
        self.clip=clip
        self.transforms=0
        self.batches=0
        self.changed=0

    def __call__(self,x):
        if x.shape[-1]!=16:
            raise ValueError('only DFT16 is native')
        x=np.asarray(x,dtype=self.dtype)
        flat=x.reshape(-1,16)
        y=np.asarray(self.backend(flat),dtype=self.dtype).reshape(x.shape)
        self.transforms+=len(flat)
        self.batches+=1
        if self.clip:
            y,changed=clip_parity_norms(x,y)
            self.changed+=int(changed.sum())
        return y.astype(self.dtype,copy=False)


def mixed_fft(x,a,b,first,second):
    z=x.reshape(x.shape[:-1]+(a,b))
    z=np.swapaxes(first(np.swapaxes(z,-1,-2)),-1,-2)
    z=z*np.exp(-2j*np.pi*np.arange(a)[:,None]*np.arange(b)/(a*b)).astype(z.dtype)
    return np.swapaxes(second(z),-1,-2).reshape(x.shape)


class FFTPlan:
    def __init__(self,n,op):
        if n not in (16,256):
            raise ValueError('unsupported radix16 length')
        self.n=n
        self.op=op

    def fft(self,x):
        if x.shape[-1]!=self.n:
            raise ValueError('plan length mismatch')
        if self.n==16:
            return self.op(x)
        return mixed_fft(x,16,16,self.op,self.op)

    def ifft(self,x):
        return self.fft(x.conj()).conj()/self.n


def bluestein(x,plan):
    n=x.shape[-1]
    m=plan.n
    if m<2*n-2 or m<n:
        raise ValueError('convolution length too small')
    j=np.arange(n)
    chirp=np.exp(-1j*np.pi*j*j/n).astype(plan.op.dtype)
    h=np.zeros(m,plan.op.dtype)
    h[:n]=chirp.conj()
    if n>1:
        # At m=2*n-2 the endpoints ±(n-1) coincide and have equal values.
        h[-(n-1):]=chirp[1:][::-1].conj()
    a=np.zeros(x.shape[:-1]+(m,),plan.op.dtype)
    a[...,:n]=x.astype(plan.op.dtype,copy=False)*chirp
    # Fixed kernel may be computed and cached in digital FP64, outside the accelerator.
    return plan.ifft(plan.fft(a)*np.fft.fft(h))[...,:n]*chirp


def transform90(x,op,method):
    if x.shape[-1]!=90:
        raise ValueError('DFT90 input required')
    x=x.astype(op.dtype,copy=False)
    if method=='bluestein':
        return bluestein(x,FFTPlan(256,op))
    if method=='hybrid6':
        return mixed_fft(x,6,15,lambda z:bluestein(z,FFTPlan(16,op)),np.fft.fft)
    if method=='hybrid9':
        return mixed_fft(x,9,10,lambda z:bluestein(z,FFTPlan(16,op)),np.fft.fft)
    if method=='prime9':
        # Good-Thomas: n=10*n1+9*n2 mod90, k maps to (k mod9,k mod10).
        grid=(10*np.arange(9)[:,None]+9*np.arange(10))%90
        z=x[...,grid]
        z=np.swapaxes(bluestein(np.swapaxes(z,-1,-2),FFTPlan(16,op)),-1,-2)
        z=np.fft.fft(z,axis=-1)
        k=np.arange(90)
        return z[...,k%9,k%10]
    raise ValueError('unknown method')


def transform_axis(x,axis,op,method,inverse=False,batch_rows=512):
    """Unitary axis transform in bounded row batches, no grid padding."""
    moved=np.moveaxis(x,axis,-1)
    if moved.shape[-1]!=90 or batch_rows<=0:
        raise ValueError('DFT90 and positive batch size required')
    rows=moved.reshape(-1,90)
    out=np.empty(rows.shape,op.dtype)
    for i in range(0,len(rows),batch_rows):
        block=rows[i:i+batch_rows]
        if inverse:
            out[i:i+batch_rows]=transform90(block.conj(),op,method).conj()/np.sqrt(90).astype(op.dtype.type(0).real.dtype)
        else:
            out[i:i+batch_rows]=transform90(block,op,method)/np.sqrt(90).astype(op.dtype.type(0).real.dtype)
    return np.moveaxis(out.reshape(moved.shape),-1,axis)


def local_operator(x,v,op,method='hybrid6'):
    if x.shape!=v.shape or not x.ndim or any(n!=90 for n in x.shape):
        raise ValueError('matching length90 axes required')
    z=x
    for axis in range(x.ndim):
        z=transform_axis(z,axis,op,method,inverse=True)
    z=z*v.astype(op.dtype.type(0).real.dtype,copy=False)
    for axis in reversed(range(x.ndim)):
        z=transform_axis(z,axis,op,method)
    return z


def selected_axis(x,axis,op,method,lines,inverse=False,batch_rows=512):
    """Apply transform only to selected complete lines, zero elsewhere."""
    moved=np.moveaxis(x,axis,-1)
    if lines.shape!=moved.shape[:-1] or moved.shape[-1]!=90 or batch_rows<=0:
        raise ValueError('invalid axis selection')
    rows=moved.reshape(-1,90)
    ids=np.flatnonzero(lines.ravel())
    out=np.zeros(rows.shape,op.dtype)
    for i in range(0,len(ids),batch_rows):
        selected=ids[i:i+batch_rows]
        block=rows[selected]
        if inverse:
            out[selected]=transform90(block.conj(),op,method).conj()/np.sqrt(90).astype(op.dtype.type(0).real.dtype)
        else:
            out[selected]=transform90(block,op,method)/np.sqrt(90).astype(op.dtype.type(0).real.dtype)
    return np.moveaxis(out.reshape(moved.shape),-1,axis)


def pruned_local_operator(x,v,mask,op,method='prime9'):
    """Structural support propagation; reverse schedule for projected output."""
    if x.shape!=v.shape or x.shape!=mask.shape or mask.dtype!=bool or not x.ndim or any(n!=90 for n in x.shape):
        raise ValueError('matching length90 axes and boolean mask required')
    if np.any(x[~mask]!=0):
        raise ValueError('input outside known support')
    support=mask
    schedule=[]
    z=x
    for axis in range(x.ndim):
        lines=np.any(support,axis=axis)
        schedule.append(lines)
        z=selected_axis(z,axis,op,method,lines,inverse=True)
        support=np.broadcast_to(np.expand_dims(lines,axis),x.shape)
    z=z*v.astype(op.dtype.type(0).real.dtype,copy=False)
    for axis in reversed(range(x.ndim)):
        z=selected_axis(z,axis,op,method,schedule[axis])
    return np.where(mask,z,0)


def main():
    import ml_dtypes as md
    from qant_native_computing_toolkit import __version__, generic, native
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,required=True)
    args=p.parse_args()
    devices=generic.get_available_npus()
    if not devices or not all('cpu_backend' in name for _,name in devices):
        raise ValueError('CPU only')
    def sdk(x):
        return native.dft(np.ascontiguousarray(x,dtype=md.bcomplex32)).astype(np.complex128)
    rng=np.random.default_rng(3337)
    n=256
    z=rng.normal(size=(n,90))+1j*rng.normal(size=(n,90))
    mode=np.exp(2j*np.pi*rng.integers(0,90,size=(n,1))*np.arange(90)/90)
    sparse=z*(rng.random(z.shape)<.1)
    sparse[:,0]=z[:,0]
    populations={'gaussian':z,'decaying':z/(1+np.arange(90))**2,'sparse':sparse,
                 'single_mode':mode,'weak_modes':mode+1e-3*z}
    result={'sdk':__version__,'devices':devices,'seed':3337,'n_per_population':n,'numpy':np.__version__,'ml_dtypes':md.__version__,'results':{}}
    for name,x in populations.items():
        x=x/np.linalg.norm(x,axis=-1,keepdims=True)
        ref=np.fft.fft(x)
        row={'direct_sdk90':error_summary(sdk(x),ref)}
        for method in ('bluestein','hybrid6'):
            for model in ('exact','sdk','noise_1pct','gain_1pct','leakage_1pct'):
                for clip in (False,True):
                    if model=='exact' and clip:
                        continue
                    noise_rng=np.random.default_rng(3338)
                    def backend(a,model=model,noise_rng=noise_rng):
                        if model=='sdk':
                            return sdk(a)
                        y=np.fft.fft(a)
                        if model=='noise_1pct':
                            e=noise_rng.normal(size=y.shape)+1j*noise_rng.normal(size=y.shape)
                            return y+.01*np.linalg.norm(y,axis=-1,keepdims=True)*e/np.linalg.norm(e,axis=-1,keepdims=True)
                        if model=='gain_1pct':
                            return 1.01*y
                        if model=='leakage_1pct':
                            return y+.01*np.roll(y,1,axis=-1)
                        return y
                    op=DFT16(backend,clip)
                    y=transform90(x,op,method)
                    summary=error_summary(y,ref)
                    if model=='exact' and summary['max']>1e-11:
                        raise AssertionError('decomposition mismatch')
                    row[f'{method}_{model}_{int(clip)}']={**summary,'native_transforms_per_input':op.transforms//n,'batch_calls':op.batches,'clipped_fraction':op.changed/op.transforms}
        result['results'][name]=row
        print(name,[(k,round(v['median']*100,5)) for k,v in row.items()],flush=True)
    args.output.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
