"""Regression of gauge-independent comparison of QE text-format dyn files."""
import unittest

from compare_physical import compare, matrix_values


def dyn(vector="0.5", matrix="0.1"):
    return f"""Dynamical matrix file
fixture
 1 1 2 6.0 0 0 0 0 0
 1 'C' 12.0
 1 1 0 0 0

     Dynamical  Matrix in cartesian axes

     q = ( 0 0 0 )

    1    1
 {matrix} 0 0 0 0 0
 0 0 0.1 0 0 0
 0 0 0 0 0.1 0

     Diagonalizing the dynamical matrix

 freq ( 1 ) = 1.0 [THz] = 33.3 [cm-1]
 ( {vector} 0 0 0 0 0 )
"""


class MatrixComparison(unittest.TestCase):
    def test_eigenvector_sign_not_physical_difference(self):
        self.assertEqual(compare(matrix_values(dyn()), matrix_values(dyn("-0.5")), 1e-7, 1e-8), 0)

    def test_changed_matrix_fails(self):
        with self.assertRaises(ValueError):
            compare(matrix_values(dyn()), matrix_values(dyn(matrix="0.2")), 1e-7, 1e-8)

    def test_missing_matrix_fails(self):
        with self.assertRaises(ValueError):
            matrix_values("Diagonalizing the dynamical matrix")

    def test_incomplete_block_fails(self):
        with self.assertRaises(ValueError):
            matrix_values(dyn().replace(" 0 0 0 0 0.1 0\n", ""))


if __name__ == "__main__":
    unittest.main()
