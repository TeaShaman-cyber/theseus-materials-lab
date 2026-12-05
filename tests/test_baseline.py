import unittest

from materials_lab.baseline import junction_cooling_w, radiation_w


class BaselineTests(unittest.TestCase):
    def test_passive_reference(self):
        self.assertAlmostEqual(radiation_w(333.15, 298.15, 0.0004), 0.1002, delta=0.001)

    def test_equal_temperature(self):
        self.assertEqual(radiation_w(300, 300, 1), 0)

    def test_reversed_gradient(self):
        self.assertLess(radiation_w(298, 333, 1), 0)

    def test_junction_energy_balance(self):
        self.assertAlmostEqual(junction_cooling_w(10, 1.2, 1.42, 0.95), 1.49)

    def test_junction_heating(self):
        self.assertLess(junction_cooling_w(10, 1.2, 1.42, 0.8), 0)

    def test_invalid_inputs(self):
        for args in [(0, 300, 1), (300, 300, -1), (float("nan"), 300, 1)]:
            with self.subTest(args=args), self.assertRaises(ValueError):
                radiation_w(*args)
        for args in [(-1, 1, 1, 1), (1, 1, 1, 1.1), (1, 1, float("inf"), 1)]:
            with self.subTest(args=args), self.assertRaises(ValueError):
                junction_cooling_w(*args)
