"""Local 16-mode circulant inverse of diagonal-scaled plane-wave blocks."""
import numpy as np


class BlockPlan:
    def __init__(self,w,mask,d,axis,displacement=None):
        if w.shape!=mask.shape or mask.dtype!=bool or d.shape!=(mask.sum(),) or np.any(d<=0):
            raise ValueError('invalid support or diagonal')
        self.size=len(d)
        self.scale=1/np.sqrt(d)
        g=np.array(np.nonzero(mask)).T
        if displacement is None:
            other=[a for a in range(mask.ndim) if a!=axis]
            signed=(g[:,axis]+mask.shape[axis]//2)%mask.shape[axis]-mask.shape[axis]//2
            order=np.lexsort((signed,*(g[:,a] for a in reversed(other))))
            split=np.flatnonzero(np.any(np.diff(g[order][:,other],axis=0)!=0,axis=1))+1
            paths=np.split(order,split)
        else:
            step=np.asarray(displacement,dtype=int)
            if step.shape!=(mask.ndim,) or not np.any(step%mask.shape):
                raise ValueError('invalid displacement')
            lookup=np.full(mask.shape,-1,dtype=int)
            lookup[mask]=np.arange(self.size)
            next_ids=lookup[tuple(((g+step)%mask.shape).T)]
            prev_ids=lookup[tuple(((g-step)%mask.shape).T)]
            seen=np.zeros(self.size,bool)
            paths=[]
            for i in np.concatenate((np.flatnonzero(prev_ids<0),np.arange(self.size))):
                path=[]
                while i>=0 and not seen[i]:
                    seen[i]=True
                    path.append(i)
                    i=next_ids[i]
                if path:
                    paths.append(np.array(path,dtype=int))
        groups=[s[i:i+16] for s in paths for i in range(0,len(s),16)]
        self.blocks=len(groups)
        self.ids=np.full((self.blocks,16),self.size,dtype=int)
        h=np.fft.fftn(w)/w.size
        a=np.broadcast_to(np.eye(16,dtype=complex),(self.blocks,16,16)).copy()
        for k,idx in enumerate(groups):
            n=len(idx)
            self.ids[k,:n]=idx
            delta=(g[idx,None,:]-g[None,idx,:])%np.array(w.shape)
            a[k,:n,:n]+=h[tuple(np.moveaxis(delta,-1,0))]*self.scale[idx,None]*self.scale[None,idx]
        a=(a+a.swapaxes(-1,-2).conj())/2
        self.min_eigenvalue=float(np.linalg.eigvalsh(a).min())
        if self.min_eigenvalue<=0:
            raise ValueError('nonpositive block')
        self.inverse=np.linalg.inv(a)
        self.spectral=np.diagonal(np.fft.ifft(np.fft.fft(a,axis=-2),axis=-1),axis1=-2,axis2=-1).real.copy()
        if self.spectral.min()<=0:
            raise ValueError('nonpositive circulant')
        self.valid=self.ids<self.size
        self.count=0

    def apply(self,r,method,backend):
        if r.shape!=(self.size,):
            raise ValueError('compact residual required')
        p=np.append(r*self.scale,0.)[self.ids]
        if method=='block':
            y=(self.inverse@p[...,None])[...,0]
        elif method=='circulant':
            y=backend(p)/self.spectral
            y=backend(y.conj()).conj()/16
            self.count+=2*self.blocks
        else:
            raise ValueError('unknown method')
        out=np.empty_like(r,dtype=complex)
        out[self.ids[self.valid]]=y[self.valid]
        return out*self.scale
