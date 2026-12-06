import unittest

from materials_lab.qe_mesh import gamma_zero_mesh, parse_star


def star(points, frequencies, representative="0 0 0"):
    return ("\n".join(f" q = ( {p} )" for p in points)
            + "\n Diagonalizing the dynamical matrix\n"
            + f" q = ( {representative} )\n"
            + "\n".join(f" freq ( {i} ) = {v} [THz]" for i, v in enumerate(frequencies, 1)))


class QeMeshTests(unittest.TestCase):
    def test_star_uses_matrix_points_not_duplicate_diagonalization_point(self):
        freq = tuple(range(1, 10))
        result = parse_star(star(["0 0 0", "0 .144337567 0"], freq))
        self.assertEqual(result, {(0, 0): freq, (0, 1): freq})

    def test_off_mesh_and_duplicate_rejected(self):
        freq = tuple(range(1, 10))
        for points in (["0 0 0", ".01 0 0"], ["0 0 0", "0 0 0"],
                       ["0 0 0", "0 0 .1"]):
            with self.assertRaises(ValueError):
                parse_star(star(points, freq))

    def test_wrong_frequency_count_and_representative(self):
        with self.assertRaises(ValueError):
            parse_star(star(["0 0 0"], range(1, 9)))
        with self.assertRaises(ValueError):
            parse_star(star(["0 0 0"], range(1, 10), "0 .144337567 0"))

    def test_gamma_correction_is_local(self):
        mesh = {(0, 0): (-.19, -.10, -.10, 5, 5, 7, 7, 8, 9),
                (0, 1): (1, 2, 3, 4, 5, 6, 7, 8, 9)}
        corrected = gamma_zero_mesh(mesh)
        self.assertEqual(corrected[(0, 0)][:3], (0, 0, 0))
        self.assertEqual(corrected[(0, 1)], mesh[(0, 1)])
        self.assertLess(mesh[(0, 0)][0], 0)

    def test_other_negative_modes_rejected(self):
        for mesh in ({}, {(0, 0): (-1, -1, -1, -1, 5, 6, 7, 8, 9)},
                     {(0, 0): (0, 0, 0, 4, 5, 6, 7, 8, 9),
                      (0, 1): (-1, 2, 3, 4, 5, 6, 7, 8, 9)}):
            with self.assertRaises(ValueError):
                gamma_zero_mesh(mesh)

    def test_malformed_and_nonfinite_data(self):
        with self.assertRaisesRegex(ValueError, "diagonalization"):
            parse_star("no diagonalization")
        with self.assertRaisesRegex(ValueError, "nonfinite wavevector"):
            parse_star(star(["1e309 0 0"], range(1, 10)))
        with self.assertRaisesRegex(ValueError, "nonfinite frequency"):
            parse_star(star(["0 0 0"], [*range(1, 9), "1e309"]))
        gamma = (0, 0, 0, 4, 5, 6, 7, 8, 9)
        for row in ((1,), (1, 2, 3, 4, 5, 6, 7, 8, float("nan"))):
            with self.assertRaisesRegex(ValueError, "invalid phonon branches"):
                gamma_zero_mesh({(0, 0): gamma, (0, 1): row})
