"""Reusable serial DFT90/selected-line plan, one caller at a time."""
import numpy as np


class PrimePlan:
    def __init__(self,op,batch_rows=512):
        if batch_rows<1:
            raise ValueError('positive batch size required')
        self.op=op
        self.capacity=batch_rows
        self.dtype=op.dtype
        self.real=op.dtype.type(0).real.dtype
        self.grid=((10*np.arange(9)[None,:]+9*np.arange(10)[:,None])%90).ravel()
        k=np.arange(90)
        self.out_ids=(k%9)*10+k%10
        self.chirp=np.exp(-1j*np.pi*np.arange(9)**2/9).astype(self.dtype)
        h=np.zeros(16,self.dtype)
        h[:9]=self.chirp.conj()
        h[-8:]=self.chirp[1:][::-1].conj()
        self.kernel=np.fft.fft(h)
        self.a=np.zeros((batch_rows,10,16),self.dtype)
        self.z=np.empty((batch_rows,90),self.dtype)
        self.output=np.empty((batch_rows,90),self.dtype)

    def __call__(self,x):
        if x.ndim!=2 or x.shape[1]!=90 or not 0<len(x)<=self.capacity:
            raise ValueError('invalid row batch')
        n=len(x)
        a=self.a[:n]
        np.take(x.astype(self.dtype,copy=False),self.grid,axis=1,out=self.z[:n],mode='clip')
        np.multiply(self.z[:n].reshape(n,10,9),self.chirp,out=a[...,:9])
        a[...,9:]=0
        f=self.op(a)
        np.multiply(f,self.kernel,out=a)
        np.conjugate(a,out=a)
        f=self.op(a)
        np.conjugate(f,out=a)
        a/=16
        a[...,:9]*=self.chirp
        z=np.fft.fft(a[...,:9].swapaxes(-1,-2),axis=-1)
        np.take(z.reshape(n,90),self.out_ids,axis=1,out=self.output[:n],mode='clip')
        return self.output[:n].copy()


class PrunedPlan:
    def __init__(self,w,mask,op,batch_rows=512):
        if w.shape!=mask.shape or mask.dtype!=bool or not mask.any() or any(n!=90 for n in w.shape):
            raise ValueError('invalid support')
        self.mask=mask.copy()
        self.size=int(mask.sum())
        self.prime=PrimePlan(op,batch_rows)
        self.scale=np.sqrt(90).astype(self.prime.real)
        self.w=w.astype(self.prime.real)
        self.shape=w.shape
        self.stages=[]
        support=mask
        for axis in range(w.ndim):
            lines=support.any(axis=axis)
            ids=np.flatnonzero(lines.ravel())
            self.stages.append((axis,ids,np.empty((lines.size,90),op.dtype)))
            support=np.broadcast_to(np.expand_dims(lines,axis),w.shape)
        self.input=np.zeros(w.shape,op.dtype)
        self.batch=np.empty((batch_rows,90),op.dtype)

    def axis(self,x,stage,inverse):
        axis,ids,out=stage
        moved=np.moveaxis(x,axis,-1)
        rows=moved.reshape(-1,90)
        # Forward pass may reuse the same stage buffer from the earlier inverse.
        # Only clear after input rows have been gathered if the arrays alias.
        if np.shares_memory(rows,out):
            rows=rows.copy()
        out.fill(0)
        for i in range(0,len(ids),self.prime.capacity):
            sel=ids[i:i+self.prime.capacity]
            b=self.batch[:len(sel)]
            np.take(rows,sel,axis=0,out=b)
            if inverse:
                np.conjugate(b,out=b)
            y=self.prime(b)
            if inverse:
                np.conjugate(y,out=y)
            y/=self.scale
            out[sel]=y
        return np.moveaxis(out.reshape(moved.shape),-1,axis)

    def __call__(self,x):
        if x.shape!=(self.size,):
            raise ValueError('compact input required')
        self.input[self.mask]=x
        z=self.input
        for stage in self.stages:
            z=self.axis(z,stage,True)
        z*=self.w
        for stage in reversed(self.stages):
            z=self.axis(z,stage,False)
        return z[self.mask]


class CompactPlan:
    """Gather directly between active-line layouts; no dense transposes at runtime."""
    def __init__(self,w,mask,op,batch_rows=512):
        if w.shape!=mask.shape or mask.dtype!=bool or not mask.any() or any(n!=90 for n in w.shape):
            raise ValueError('invalid support')
        self.size=int(mask.sum())
        self.prime=PrimePlan(op,batch_rows)
        self.scale=np.sqrt(90).astype(self.prime.real)
        ids=np.arange(mask.size,dtype=np.intp).reshape(mask.shape)
        layouts=[ids[mask]]
        support=mask
        for axis in range(w.ndim):
            lines=support.any(axis=axis)
            layouts.append(np.moveaxis(ids,axis,-1)[lines].ravel())
            support=np.broadcast_to(np.expand_dims(lines,axis),w.shape)
        self.line_counts=tuple(len(a)//90 for a in layouts[1:])
        self.w=w.ravel()[layouts[-1]].astype(self.prime.real)
        self.buffers=[np.zeros(len(a)+1,op.dtype) for a in layouts]
        self.maps={}
        for i,j in [(i,i+1) for i in range(len(layouts)-1)]+[(i,i-1) for i in range(1,len(layouts))]:
            index=np.full(mask.size,len(layouts[i]),dtype=np.intp)
            index[layouts[i]]=np.arange(len(layouts[i]))
            self.maps[i,j]=index[layouts[j]]

    def transfer(self,i,j):
        np.take(self.buffers[i],self.maps[i,j],out=self.buffers[j][:-1],mode='clip')

    def transform(self,i,inverse):
        rows=self.buffers[i][:-1].reshape(-1,90)
        for k in range(0,len(rows),self.prime.capacity):
            b=rows[k:k+self.prime.capacity]
            if inverse:
                np.conjugate(b,out=b)
            y=self.prime(b)
            if inverse:
                np.conjugate(y,out=y)
            np.divide(y,self.scale,out=b)

    def __call__(self,x):
        if x.shape!=(self.size,):
            raise ValueError('compact input required')
        self.buffers[0][:-1]=x
        last=len(self.buffers)-1
        for i in range(1,last+1):
            self.transfer(i-1,i)
            self.transform(i,True)
        self.buffers[last][:-1]*=self.w
        for i in range(last,0,-1):
            self.transform(i,False)
            self.transfer(i,i-1)
        return self.buffers[0][:-1].copy()
