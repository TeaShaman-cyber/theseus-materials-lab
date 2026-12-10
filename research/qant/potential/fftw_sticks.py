"""Matched support-pruned FFTW stick baseline, fixed reusable plans."""
import ctypes as ct
import ctypes.util
import time

import numpy as np


class PlannedSticks:
    def __init__(self,w,mask,threads):
        if w.ndim!=3 or w.shape!=mask.shape or mask.dtype!=bool or not mask.any() or threads<1:
            raise ValueError('invalid support or threads')
        self.lib=ct.CDLL(ct.util.find_library('fftw3'))
        self.th=ct.CDLL(ct.util.find_library('fftw3_threads'))
        self.th.fftw_init_threads.restype=ct.c_int
        self.th.fftw_plan_with_nthreads.argtypes=[ct.c_int]
        self.th.fftw_plan_with_nthreads.restype=None
        self.lib.fftw_plan_many_dft.argtypes=[ct.c_int,ct.POINTER(ct.c_int),ct.c_int,ct.c_void_p,ct.POINTER(ct.c_int),ct.c_int,ct.c_int,ct.c_void_p,ct.POINTER(ct.c_int),ct.c_int,ct.c_int,ct.c_int,ct.c_uint]
        self.lib.fftw_plan_many_dft.restype=ct.c_void_p
        self.lib.fftw_execute.argtypes=[ct.c_void_p]
        self.lib.fftw_execute.restype=None
        self.lib.fftw_destroy_plan.argtypes=[ct.c_void_p]
        self.lib.fftw_destroy_plan.restype=None
        if not self.th.fftw_init_threads():
            raise RuntimeError('FFTW threads unavailable')
        self.th.fftw_plan_with_nthreads(threads)
        self.mask=mask.copy()
        self.w=np.asarray(w,dtype=np.float64)/w.size
        self.stages=[]
        self.plans=[]
        start=time.perf_counter()
        support=mask
        try:
            for axis,n in enumerate(w.shape):
                lines=support.any(axis=axis)
                ids=np.flatnonzero(lines.ravel())
                buf=np.empty((len(ids),n),complex)
                plans=[]
                length=ct.c_int(n)
                for sign in (1,-1):
                    p=self.lib.fftw_plan_many_dft(1,ct.byref(length),len(ids),buf.ctypes.data,None,1,n,buf.ctypes.data,None,1,n,sign,0)
                    if not p:
                        raise RuntimeError('FFTW plan failure')
                    plans.append(p)
                    self.plans.append(p)
                self.stages.append((axis,ids,buf,plans))
                support=np.broadcast_to(np.expand_dims(lines,axis),w.shape)
        except Exception:
            self.close()
            raise
        self.line_counts=tuple(len(s[1]) for s in self.stages)
        self.planning_seconds=time.perf_counter()-start

    def axis(self,z,stage,forward):
        axis,ids,buf,plans=stage
        moved=np.moveaxis(z,axis,-1)
        rows=moved.reshape(-1,moved.shape[-1])
        buf[:]=rows[ids]
        self.lib.fftw_execute(plans[int(forward)])
        out=np.zeros(rows.shape,complex)
        out[ids]=buf
        return np.moveaxis(out.reshape(moved.shape),-1,axis)

    def __call__(self,x):
        if not self.plans:
            raise RuntimeError('plans closed')
        z=np.zeros(self.mask.shape,complex)
        z[self.mask]=x
        for stage in self.stages:
            z=self.axis(z,stage,False)
        z*=self.w
        for stage in reversed(self.stages):
            z=self.axis(z,stage,True)
        return z[self.mask]

    def close(self):
        for p in self.plans:
            self.lib.fftw_destroy_plan(p)
        self.plans.clear()

    def __enter__(self):
        return self

    def __exit__(self,*args):
        self.close()
