import unittest

import numpy as np
from benchmark import linear_reference, relative_error, timed


class Controls(unittest.TestCase):
    def test_error(self):
        self.assertEqual(relative_error(np.array([2.]), np.array([1.])), 1.0)
        self.assertEqual(relative_error(np.zeros(2), np.zeros(2)), 0.0)
        self.assertIsNone(relative_error(np.ones(2), np.zeros(2)))
        for x in (np.ones(3), np.array([1., np.nan])):
            with self.assertRaises(ValueError):
                relative_error(x, np.ones(2))

    def test_complex_error(self):
        self.assertAlmostEqual(relative_error(np.array([1+2j]), np.array([1+1j])), 2**-.5)

    def test_linear_layout(self):
        x = np.array([[1., 2.], [3., 4.]])
        w = np.array([[2., 1.], [1., -1.], [0., 2.]])
        np.testing.assert_array_equal(linear_reference(x, w), [[4., -1., 4.], [10., -1., 8.]])

    def test_timing(self):
        result, times = timed(lambda: np.array([3.]), 3)
        np.testing.assert_array_equal(result, [3.])
        self.assertEqual(len(times), 3)
        self.assertTrue(all(x >= 0 for x in times))
        with self.assertRaises(ValueError):
            timed(lambda: None, 0)


if __name__ == "__main__":
    unittest.main()
