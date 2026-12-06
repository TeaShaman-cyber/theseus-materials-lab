import math
import unittest
from itertools import pairwise

from materials_lab.carrier_ladder import ladder, screen_point


class CarrierLadderTests(unittest.TestCase):
    def test_single_step_exact_current(self):
        current, probs = ladder(1, 16, 310, 1, 2)
        up = math.exp(-.016/(8.617333262145e-5*310))
        self.assertAlmostEqual(current, 2*up/(up+3))
        self.assertAlmostEqual(sum(probs), 1)

    def test_edge_currents_and_thermal_bound(self):
        n = 8
        current, probs = ladder(n, 16, 310, 1, 2)
        up = math.exp(-.016/(8.617333262145e-5*310))
        self.assertAlmostEqual(sum(probs), 1)
        for a, b in pairwise(probs):
            self.assertAlmostEqual(up*a-b, current)
        self.assertAlmostEqual(2*probs[-1], current)
        self.assertLessEqual(current, 2*up**n)

    def test_ledger_and_budget(self):
        p = screen_point(4, 16, 310, 326, 1e12, 1e12, 4e12, 50, .95, 100)
        self.assertAlmostEqual(p["cold_w"]+p["work_w"],
                               p["escaped_w"]+p["local_dump_w"])
        self.assertLessEqual(p["work_w"], 100)
        self.assertAlmostEqual(p["cold_w"]/p["work_w"], 64/50)

    def test_entropy_rejection(self):
        p = screen_point(100, 16, 310, 326, 1, 1, 1, 50, 1, 100)
        self.assertFalse(p["entropy_admissible"])

    def test_invalid(self):
        for args in ((0, 16, 310, 1, 1), (1, 0, 310, 1, 1),
                     (1, 16, 0, 1, 1), (1, 16, 310, 0, 1),
                     (1, 16, 310, 1, float("nan"))):
            with self.assertRaises(ValueError):
                ladder(*args)
        for escape in (-1, 1.1):
            with self.assertRaises(ValueError):
                screen_point(1, 16, 310, 326, 1, 1, 1, 50, escape, 100)

    def test_finite_reset_equilibrium_and_reversal(self):
        from materials_lab.carrier_ladder import thermal_reset_current

        self.assertAlmostEqual(thermal_reset_current(4, 16, 310, 310, 1, 2, 0), 0)
        self.assertAlmostEqual(thermal_reset_current(4, 16, 310, 326, 1, 2, 64*16/310), 0)
        self.assertLess(thermal_reset_current(4, 16, 310, 326, 1, 2, 0), 0)
        self.assertGreater(thermal_reset_current(4, 16, 310, 326, 1, 2, 50), 0)

    def test_finite_reset_single_step(self):
        from materials_lab.carrier_ladder import thermal_reset_current

        a = math.exp(-16/(1000*8.617333262145e-5*310))
        b = math.exp(-66/(1000*8.617333262145e-5*326))
        expected = 2*(a-b)/(a+1+2+2*b)
        self.assertAlmostEqual(thermal_reset_current(1, 16, 310, 326, 1, 2, 50), expected)
        ideal, _ = ladder(1, 16, 310, 1, 2)
        self.assertLess(expected, ideal)

    def test_finite_reset_invalid(self):
        from materials_lab.carrier_ladder import thermal_reset_current

        for hot, work in ((0, 1), (326, -1), (float("inf"), 1)):
            with self.assertRaises(ValueError):
                thermal_reset_current(1, 16, 310, hot, 1, 1, work)

    def test_two_step_reference_matches_existing_tree_solver(self):
        from materials_lab.carrier_ladder import thermal_reset_current
        from materials_lab.kinetics import cycle_current_from_rates

        u = math.exp(-16/(1000*8.617333262145e-5*310))
        b = math.exp(-82/(1000*8.617333262145e-5*326))
        expected = cycle_current_from_rates((u, 1, u, 1, 2, 2*b))
        self.assertAlmostEqual(thermal_reset_current(2, 16, 310, 326, 1, 2, 50), expected)

    def test_screen_budget_and_thermal_direction(self):
        from experiments.carrier_ladder_screen import run

        rows = run()["rows"]
        self.assertEqual(len(rows), 200)
        for row in rows:
            self.assertLessEqual(row["work_w"], 100.000000000001)
            self.assertLessEqual(row["thermal_reference_budgeted_cold_w"],
                                 row["cold_w"]+1e-10)
            self.assertAlmostEqual(row["cold_w"]+row["work_w"],
                                   row["escaped_w"]+row["local_dump_w"])
            if not row["entropy_admissible"]:
                self.assertEqual(row["thermal_reference_budgeted_cold_w"], 0)

    def test_numeric_range(self):
        with self.assertRaises(ValueError):
            ladder(1, 1e6, 1, 1, 1)
        with self.assertRaises(ValueError):
            ladder(512, 100, 300, 1, 1)
        with self.assertRaises(ValueError):
            screen_point(1, 16, 310, 0, 1, 1, 1, 50, 1, 100)
        with self.assertRaises(ValueError):
            screen_point(1, 16, 310, 326, 1e308, 1e308, 1e308, 50, 1, 100)
