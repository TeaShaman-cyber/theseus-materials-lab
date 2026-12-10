import unittest

import numpy as np
from gamma_packing import (balanced_pair, compact_balanced_pair, packed_operator,
                           project_gamma, reflection_indices, split_pair)


class GammaTests(unittest.TestCase):
    def test_pair_identity(self):
        rng = np.random.default_rng(42)
        shape = (4,5,6)
        a,b = [np.fft.fftn(rng.normal(size=shape),norm="ortho") for _ in range(2)]
        v = rng.normal(size=shape)
        def op(x):
            return np.fft.fftn(v*np.fft.ifftn(x,norm="ortho"),norm="ortho")
        aa,bb = split_pair(op(a+1j*b))
        np.testing.assert_allclose(aa,op(a),atol=1e-14)
        np.testing.assert_allclose(bb,op(b),atol=1e-14)

    def test_balance_and_zero(self):
        rng = np.random.default_rng(44)
        x,y = [np.fft.fftn(rng.normal(size=(4,5,6))) for _ in range(2)]
        y *= .001
        a,b = balanced_pair(x,y,lambda z:2*z)
        np.testing.assert_allclose(a,2*x,atol=1e-13)
        np.testing.assert_allclose(b,2*y,atol=1e-13)
        a,b = balanced_pair(x,np.zeros_like(y),lambda z:2*z)
        np.testing.assert_array_equal(a,2*x)
        np.testing.assert_array_equal(b,0)

    def test_compact_pair_equals_dense_on_symmetric_mask(self):
        rng=np.random.default_rng(45)
        shape=(4,5,6)
        g=np.meshgrid(*[np.fft.fftfreq(n)*n for n in shape],indexing='ij')
        m=sum(x*x for x in g)<=4
        x,y=[np.fft.fftn(rng.normal(size=shape),norm='ortho')*m for _ in range(2)]
        y*=1e-6
        v=rng.normal(size=shape)
        def op(z):
            return np.fft.fftn(v*np.fft.ifftn(z,norm='ortho'),norm='ortho')*m
        def compact(z):
            a=np.zeros(shape,dtype=complex)
            a[m]=z
            return op(a)[m]
        j=reflection_indices(m)
        self.assertTrue(np.array_equal(j[j],np.arange(j.size)))
        a,b=compact_balanced_pair(x[m],y[m],compact,j)
        aa,bb=balanced_pair(x,y,op)
        np.testing.assert_allclose(a,aa[m],rtol=1e-13,atol=1e-15)
        np.testing.assert_allclose(b,bb[m],rtol=1e-13,atol=1e-20)
        a,b=compact_balanced_pair(x[m],np.zeros_like(y[m]),compact,j)
        np.testing.assert_allclose(a,compact(x[m]),rtol=1e-13,atol=1e-15)
        np.testing.assert_array_equal(b,0)

    def test_gamma_projection_is_orthogonal_and_idempotent(self):
        rng=np.random.default_rng(46)
        j=reflection_indices(np.ones((4,5),dtype=bool))
        z=rng.normal(size=j.size)+1j*rng.normal(size=j.size)
        p=project_gamma(z,j)
        np.testing.assert_array_equal(p,p[j].conj())
        np.testing.assert_array_equal(project_gamma(p,j),p)
        self.assertAlmostEqual(np.linalg.norm(z)**2,np.linalg.norm(p)**2+np.linalg.norm(z-p)**2)
        self.assertAlmostEqual(np.linalg.norm(z-p),np.linalg.norm(z-z[j].conj())/2)

    def test_compact_pair_rejects_non_symmetric_mask(self):
        m=np.zeros((5,5),dtype=bool)
        m[1,2]=True
        with self.assertRaises(ValueError):
            reflection_indices(m)

    def test_packed_rectangular_and_sign(self):
        rng = np.random.default_rng(43)
        x = rng.normal(size=(4,5,6))+1j*rng.normal(size=(4,5,6))
        v = rng.normal(size=x.shape)
        ref = np.fft.fftn(v*np.fft.ifftn(x,norm="ortho"),norm="ortho")
        y = packed_operator(x,v)
        self.assertEqual(y.shape,x.shape)
        self.assertLess(np.linalg.norm(y-ref)/np.linalg.norm(ref),.03)
        np.testing.assert_array_equal(packed_operator(x,np.zeros(x.shape)),0)


if __name__ == "__main__":
    unittest.main()
