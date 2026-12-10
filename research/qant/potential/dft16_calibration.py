"""Fixed complex transfer calibration versus independent noise and drift."""
import argparse
import json
from pathlib import Path

import numpy as np
from dft16_symmetry import error_summary
from dft90_native16 import DFT16, transform90


class Calibration:
    def __init__(self,backend):
        probes=np.fft.ifft(np.eye(16,dtype=complex))*4
        self.transfer=np.asarray(backend(probes),complex)/4
        if self.transfer.shape!=(16,16):
            raise ValueError('invalid calibration response')
        self.condition=float(np.linalg.cond(self.transfer))
        self.diagonal=np.diag(self.transfer)
        if not np.isfinite(self.condition) or self.condition>10 or np.min(np.abs(self.diagonal))<.1:
            raise ValueError('ill-conditioned calibration')
        self.inverse=np.linalg.inv(self.transfer)

    def correct(self,y,mode):
        if mode=='diagonal':
            return y/self.diagonal
        if mode=='full':
            return y@self.inverse
        raise ValueError('unknown calibration mode')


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
        return native.dft(np.ascontiguousarray(x,dtype=md.bcomplex32)).astype(complex)
    rng=np.random.default_rng(3339)
    x=rng.normal(size=(512,90))+1j*rng.normal(size=(512,90))
    x/=np.linalg.norm(x,axis=-1,keepdims=True)
    ref=np.fft.fft(x)
    gain=1+.02*np.exp(2j*np.pi*np.arange(16)/16)
    def fixed(z,base=np.fft.fft,drift=0.):
        y=base(z)
        return (gain+drift)*y+.01*np.roll(y,1,axis=-1)
    cases={'sdk':(sdk,sdk,0.),'fixed':(fixed,fixed,0.),
           'fixed_noise':(fixed,fixed,.01),'fixed_drift':(fixed,lambda z:fixed(z,drift=.01),0.),
           'fixed_sdk':(lambda z:fixed(z,sdk),lambda z:fixed(z,sdk),0.)}
    result={'sdk':__version__,'devices':devices,'seed':3339,'n':len(x),'results':{}}
    for name,(calibrate,backend,noise) in cases.items():
        c=Calibration(calibrate)
        row={'condition':c.condition,'max_diagonal_deviation':float(np.max(np.abs(c.diagonal-1))),
             'offdiag_frobenius':float(np.linalg.norm(c.transfer-np.diag(c.diagonal))),'errors':{}}
        for mode in ('raw','diagonal','full'):
            noise_rng=np.random.default_rng(3340)
            def op(z):
                y=backend(z)
                if noise:
                    e=noise_rng.normal(size=y.shape)+1j*noise_rng.normal(size=y.shape)
                    y=y+noise*np.linalg.norm(y,axis=-1,keepdims=True)*e/np.linalg.norm(e,axis=-1,keepdims=True)
                return y if mode=='raw' else c.correct(y,mode)
            row['errors'][mode]=error_summary(transform90(x,DFT16(op),'hybrid6'),ref)
        result['results'][name]=row
        print(name,row,flush=True)
    args.output.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
