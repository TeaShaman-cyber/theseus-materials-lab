import unittest

import numpy as np
from residual_reuse import gap_update, refine_reuse


class ResidualReuseTests(unittest.TestCase):
    def test_signed_gap_identity(self):
        a = np.array([[4., 1.], [1., 3.]])
        x = np.array([1., 2.])
        b = np.array([2., 3.])
        r = b-a@x + np.array([.01, -.02])
        g = b-a@x-r
        z = np.array([.2, -.3])
        alpha = .5
        ew = np.array([.001, -.003])
        ex = np.array([.002, .004])
        er = np.array([-.002, .001])
        y = x+alpha*z+ex
        s = r-alpha*(a@z+ew)+er
        np.testing.assert_allclose(b-a@y-s, gap_update(g, alpha, ew, a@ex, er), atol=1e-14)

    def test_exact_direction_reuses_image(self):
        a = np.array([[4., 1.], [1., 3.]])
        b = np.array([1., 2.])
        x, report = refine_reuse(b, lambda z: a@z, lambda r: np.linalg.solve(a,r),
                                 np.diag(a), 1e-12, 10, 5.)
        self.assertTrue(report["converged"])
        self.assertEqual(report["exact_calls"], 2)
        np.testing.assert_allclose(a@x, b, atol=1e-12)

    def test_zero_direction_fallback(self):
        a = np.diag([2., 4.])
        b = np.array([1., 2.])
        x, report = refine_reuse(b, lambda z: a@z, lambda r: np.zeros_like(r),
                                 np.diag(a), 1e-12, 10, 4.)
        self.assertTrue(report["converged"])
        self.assertEqual(report["fallbacks"], 1)
        np.testing.assert_allclose(a@x, b, atol=1e-12)

    def test_final_refresh_prevents_false_success(self):
        # Deliberately nonlinear evaluation: recursive zero is not a true zero.
        b = np.array([1., 2.])
        def apply(z):
            return 2*z if np.linalg.norm(z) > 2 else z
        x, report = refine_reuse(b, apply, lambda r: 2*r, np.ones(2),
                                 1e-12, 1, 2.)
        self.assertFalse(report["converged"])
        self.assertGreater(np.linalg.norm(b-apply(x)), 1e-12)
        self.assertGreater(report["refreshes"], 0)

    def test_no_false_success_after_budget(self):
        a = np.array([[4., 1.], [1., 3.]])
        b = np.ones(2)
        x, report = refine_reuse(b, lambda z: a@z, lambda r: r,
                                 np.diag(a), 1e-15, 1, 5.)
        self.assertFalse(report["converged"])
        self.assertAlmostEqual(report["verified_residual"], np.linalg.norm(b-a@x)/np.linalg.norm(b))


if __name__ == "__main__":
    unittest.main()
