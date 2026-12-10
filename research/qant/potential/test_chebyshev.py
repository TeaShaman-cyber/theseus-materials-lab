import unittest

import numpy as np
from chebyshev import chebyshev_direction


class ChebyshevTests(unittest.TestCase):
    def test_exact_polynomial_and_call_count(self):
        q = .7855810275
        eigenvalues = np.linspace(-q, q, 101)
        diagonal = np.linspace(1., 5., 101)
        rhs = np.linspace(1., 2., 101)
        exact = rhs / (diagonal * (1-eigenvalues))
        for degree in (1, 3, 5, 9):
            count = [0]

            def w(z, count=count):
                count[0] += 1
                return -diagonal*eigenvalues*z

            actual = chebyshev_direction(rhs, diagonal, w, degree, q)
            c = [0.]*degree+[1.]
            p = np.polynomial.chebyshev.chebval(eigenvalues/q, c)
            denom = np.polynomial.chebyshev.chebval(1/q, c)
            np.testing.assert_allclose(actual, exact*(1-p/denom), atol=1e-14)
            self.assertEqual(count[0], degree-1)
            error = np.linalg.norm(np.sqrt(diagonal)*(exact-actual))
            self.assertLessEqual(error, np.linalg.norm(np.sqrt(diagonal)*exact)/denom+1e-13)

    def test_noncommuting_preconditioner(self):
        d = np.array([2., 7.])
        q = .7
        root = np.sqrt(d)
        w = np.array([[.2, .4], [.4, -.1]])*root[:,None]*root[None,:]
        b = np.array([1.+2j, 3.-1j])
        exact = np.linalg.solve(np.diag(d)+w,b)
        z = chebyshev_direction(b,d,lambda z:w@z,5,q)
        limit = np.linalg.norm(root*exact)/np.cosh(5*np.arccosh(1/q))
        self.assertLessEqual(np.linalg.norm(root*(exact-z)),limit+1e-13)

    def test_asymmetric_interval(self):
        lo, hi = .214, 1.064
        center = (lo+hi)/2
        q = (hi-lo)/(hi+lo)
        lam = np.linspace(lo,hi,101)
        d = np.linspace(1.,5.,101)
        b = np.linspace(1.,2.,101)
        exact = b/(d*lam)
        for k in (3,5,9):
            z = chebyshev_direction(b,d,lambda z:d*(lam-1)*z,k,q,center=center)
            c = [0.]*k+[1.]
            poly = np.polynomial.chebyshev.chebval((1-lam/center)/q,c)
            den = np.polynomial.chebyshev.chebval(1/q,c)
            np.testing.assert_allclose(z,exact*(1-poly/den),atol=1e-14)

    def test_invalid_interval(self):
        for q in (0., 1., 1.1, np.nan):
            with self.assertRaises(ValueError):
                chebyshev_direction(np.ones(2),np.ones(2),lambda z:z,3,q)


if __name__ == "__main__":
    unittest.main()
