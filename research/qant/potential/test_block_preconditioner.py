import unittest
import numpy as np
from block_preconditioner import BlockPlan


class BlockTests(unittest.TestCase):
    def test_partition_and_diagonal(self):
        m=np.ones((3,4,19),bool)
        d=np.linspace(2,5,m.sum())
        r=np.random.default_rng(53).normal(size=m.sum())+1j
        p=BlockPlan(np.zeros(m.shape),m,d,2)
        for method in ('block','circulant'):
            y=p.apply(r,method,np.fft.fft)
            np.testing.assert_allclose(y,r/d,rtol=1e-12,atol=1e-12)
        self.assertEqual(p.blocks,24)

    def test_positive_and_circulant_reference(self):
        rng=np.random.default_rng(54)
        m=np.ones((1,1,16),bool)
        w=rng.normal(size=m.shape);w-=w.mean()
        d=np.full(16,10.)
        p=BlockPlan(w,m,d,2)
        r=rng.normal(size=16)+1j*rng.normal(size=16)
        a=lambda x: d*x+np.fft.fft(w.ravel()*np.fft.ifft(x))
        for method in ('block','circulant'):
            y=p.apply(r,method,np.fft.fft)
            self.assertGreater(np.vdot(r,y).real,0)
            np.testing.assert_allclose(a(y),r,atol=1e-12)

    def test_reject_indefinite(self):
        with self.assertRaises(ValueError):
            BlockPlan(np.array([[[-4.,4.]]]),np.ones((1,1,2),bool),np.ones(2),2)

    def test_displacement_partition(self):
        rng=np.random.default_rng(55)
        m=rng.random((8,8,8))>.3
        d=np.linspace(2,5,m.sum())
        r=rng.normal(size=m.sum())+1j
        p=BlockPlan(np.zeros(m.shape),m,d,2,displacement=(2,2,-2))
        np.testing.assert_array_equal(np.sort(p.ids[p.valid]),np.arange(m.sum()))
        np.testing.assert_allclose(p.apply(r,'circulant',np.fft.fft),r/d,atol=1e-12)
