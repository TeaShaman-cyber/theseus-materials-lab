"""Exact selected rows of the projected local multiplication operator."""
import numpy as np


def low_modes(kinetic, reflection, budget):
    """Select full reflection orbits, in ascending kinetic energy."""
    if budget < 0:
        raise ValueError('negative budget')
    chosen=set()
    for i in np.argsort(kinetic,kind='stable'):
        orbit={int(i),int(reflection[i])}
        if len(chosen | orbit)<=budget:
            chosen.update(orbit)
        if len(chosen)==budget:
            break
    return np.array(sorted(chosen),dtype=int)


class SpectralCorrection:
    def __init__(self,v,mask,indices):
        if v.shape!=mask.shape or mask.dtype!=bool:
            raise ValueError('matching grid and boolean mask required')
        self.size=int(mask.sum())
        self.indices=np.asarray(indices,dtype=int)
        if self.indices.ndim!=1 or np.any(self.indices<0) or np.any(self.indices>=self.size) or len(np.unique(self.indices))!=len(self.indices):
            raise ValueError('invalid indices')
        g=np.array(np.nonzero(mask)).T
        c=np.fft.fftn(v)/v.size
        self.rows=np.empty((len(self.indices),self.size),complex)
        for k,i in enumerate(self.indices):
            delta=(g[i]-g)%np.array(mask.shape)
            self.rows[k]=c[tuple(delta.T)]

    def correct(self,x,y):
        if x.shape!=(self.size,) or y.shape!=x.shape:
            raise ValueError('compact states required')
        z=np.array(y,dtype=complex,copy=True)
        z[self.indices]=self.rows@x
        return z
