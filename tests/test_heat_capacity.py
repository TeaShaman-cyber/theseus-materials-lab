import unittest

from materials_lab.heat_capacity import mode_cv, sheet_cv


class HeatCapacityTests(unittest.TestCase):
    def test_classical_limit_and_low_temperature(self):
        self.assertEqual(mode_cv(0, 300), 1.380649e-23)
        self.assertAlmostEqual(mode_cv(1e-8, 300)/1.380649e-23, 1)
        self.assertEqual(mode_cv(100, 1), 0)

    def test_full_mesh_normalization(self):
        self.assertAlmostEqual(sheet_cv([[0, 0], [0, 0]], 1e-19), 2.761298e-4)
        self.assertAlmostEqual(sheet_cv([[0, 0]], 2e-19), 1.380649e-4)

    def test_invalid(self):
        for freq, temp in ((-1, 300), (1, 0), (float("nan"), 300)):
            with self.assertRaises(ValueError):
                mode_cv(freq, temp)
        for mesh, area in (([], 1), ([[0], [0, 0]], 1), ([[0]], 0)):
            with self.assertRaises(ValueError):
                sheet_cv(mesh, area)
