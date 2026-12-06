import unittest

from materials_lab.mode_balance import bose, collision, depletion_threshold


class ModeBalanceTests(unittest.TestCase):
    def test_common_temperature_detailed_balance(self):
        for t in (45, 310, 326):
            a, b, c = (bose(e, t) for e in (18, 16, 2))
            self.assertAlmostEqual(collision(a, b, c), 0, places=10)

    def test_reverse_channel_requires_depletion(self):
        b, c = bose(16, 310), bose(2, 326)
        threshold = depletion_threshold(b, c)
        self.assertAlmostEqual(collision(threshold, b, c), 0)
        self.assertLess(collision(.5 * threshold, b, c), 0)
        self.assertGreater(collision(2 * threshold, b, c), 0)
        self.assertGreater(collision(bose(18, 326), b, c), 0)

    def test_zero_population(self):
        self.assertEqual(collision(0, 2, 3), -6)
        self.assertEqual(collision(2, 0, 0), 2)
        self.assertEqual(depletion_threshold(0, 1), 0)

    def test_invalid(self):
        for e, t in ((0, 310), (1, 0), (float("nan"), 310), (1, float("inf"))):
            with self.assertRaises(ValueError):
                bose(e, t)
        for a, b, c in ((-1, 2, 3), (0, float("nan"), 1)):
            with self.assertRaises(ValueError):
                collision(a, b, c)
            with self.assertRaises(ValueError):
                depletion_threshold(a, b)

    def test_large_gap(self):
        self.assertEqual(bose(1e6, 1), 0)

    def test_unrepresentable_collision_and_gap(self):
        with self.assertRaises(ValueError):
            collision(1e308, 1e308, 1)
        with self.assertRaises(ValueError):
            bose(1e-320, 1e308)

    def test_steady_parent_balance_and_reversal(self):
        from materials_lab.mode_balance import steady_parent

        eq, b, c = bose(18, 326), bose(16, 310), bose(2, 326)
        for sink in (0, .05, .1, 1):
            parent = steady_parent(eq, b, c, 1, sink, .2)
            self.assertAlmostEqual(1*(eq-parent) - sink*parent
                                   - .2*collision(parent, b, c), 0)
            self.assertEqual(collision(parent, b, c) < 0, sink > .0631)

    def test_invalid_steady_rates(self):
        from materials_lab.mode_balance import steady_parent

        for rates in ((0, 0, 0), (-1, 1, 1), (1, float("inf"), 1)):
            with self.assertRaises(ValueError):
                steady_parent(1, 2, 3, *rates)

    def test_threshold_large_finite_occupations(self):
        self.assertAlmostEqual(depletion_threshold(1e308, 1e308)/1e308, .5)

    def test_zero_daughters_and_numeric_range(self):
        from materials_lab.mode_balance import steady_parent

        self.assertEqual(depletion_threshold(0, 0), 0)
        with self.assertRaises(ValueError):
            bose(1e-310, 1)
        with self.assertRaises(ValueError):
            steady_parent(1, 2, 3, 1e308, 1e308, 1)
