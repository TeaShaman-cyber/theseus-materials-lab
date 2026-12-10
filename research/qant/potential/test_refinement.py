import unittest

import numpy as np
from refinement import pcg, refine


class RefinementTests(unittest.TestCase):
    def test_exact_direction(self):
        a = np.array([[4., 1.], [1., 3.]])
        b = np.array([1., 2.])
        x, report = refine(b, lambda z: a@z, lambda r: np.linalg.solve(a, r),
                           np.diag(a), 1e-12, 10)
        np.testing.assert_allclose(x, np.linalg.solve(a,b), atol=1e-12)
        self.assertTrue(report["converged"])
        self.assertEqual(report["iterations"], 1)

    def test_pcg_true_residual(self):
        a = np.array([[4., 1.], [1., 3.]])
        b = np.array([1., 2.])
        for recompute in (False, True):
            x, report = pcg(b, lambda z: a@z, np.diag(a), 1e-12, 10, recompute)
            self.assertTrue(report["converged"])
            np.testing.assert_allclose(a@x, b, atol=1e-12)

    def test_bad_direction_falls_back(self):
        a = np.diag([2., 4.])
        b = np.array([1., 2.])
        x, report = refine(b, lambda z: a@z, lambda r: np.zeros_like(r),
                           np.diag(a), 1e-12, 10)
        np.testing.assert_allclose(a@x,b, atol=1e-12)
        self.assertEqual(report["fallbacks"], 1)

    def test_no_false_success(self):
        a = np.array([[4., 1.], [1., 3.]])
        _, report = refine(np.ones(2), lambda z: a@z, lambda r: r,
                           np.diag(a), 1e-15, 1)
        self.assertFalse(report["converged"])
        self.assertGreater(report["history"][-1], 1e-15)


if __name__ == "__main__":
    unittest.main()
