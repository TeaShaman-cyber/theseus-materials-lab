import unittest

import numpy as np
from precision import product_reference


class ReferenceTests(unittest.TestCase):
    def test_order_and_layout(self):
        x = np.array([[1., 2.], [3., 4.]])
        w = np.array([[2., 1.], [1., -1.], [0., 2.]])
        np.testing.assert_array_equal(product_reference(x, w, np.float32), [[4., -1., 4.], [10., -1., 8.]])

    def test_cancellation(self):
        x = np.array([[1e8, 1, -1e8]])
        w = np.ones((1, 3))
        np.testing.assert_array_equal(product_reference(x, w, np.float32), [[0.]])

    def test_shape(self):
        with self.assertRaises(ValueError):
            product_reference(np.ones((2, 3)), np.ones((2, 2)), np.float32)


if __name__ == "__main__":
    unittest.main()
