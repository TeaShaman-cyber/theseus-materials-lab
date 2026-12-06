import unittest

from materials_lab.mode_balance import bose, depletion_threshold, steady_parent
from materials_lab.optical_sink import optical_parent, sideband_ledger


class OpticalSinkTests(unittest.TestCase):
    def test_ideal_limit_reuses_parent_model(self):
        eq, b, c = (bose(e, t) for e, t in ((18, 326), (16, 310), (2, 326)))
        self.assertAlmostEqual(optical_parent(eq, b, c, 1, .2, .1, 0),
                               steady_parent(eq, b, c, 1, .1, .2))

    def test_stokes_changes_reversal_threshold(self):
        eq, b, c = (bose(e, t) for e, t in ((18, 326), (16, 310), (2, 326)))
        crit = depletion_threshold(b, c)
        plus = .02
        minus = (eq-crit+plus*(crit+1))/crit
        self.assertAlmostEqual(optical_parent(eq, b, c, 1, .2, minus, plus), crit)
        self.assertGreater(optical_parent(eq, b, c, 1, .2, minus*.99, plus), crit)
        self.assertLess(optical_parent(eq, b, c, 1, .2, minus*1.01, plus), crit)

    def test_equilibrium_without_drive(self):
        eq, b, c = (bose(e, 310) for e in (18, 16, 2))
        result = sideband_ledger((18, 16, 2), 1500, (eq, b, c), (1, .2, 0, 0), 1)
        self.assertAlmostEqual(result.cold_heat, 0)
        self.assertAlmostEqual(result.hot_heat, 0)
        self.assertEqual(result.pump, 0)
        self.assertEqual(result.escaped, 0)

    def test_energy_ledger_and_loss(self):
        eq, b, c = (bose(e, t) for e, t in ((18, 326), (16, 310), (2, 326)))
        args = ((18, 16, 2), 1500, (eq, b, c), (1, .2, .1, .005))
        ideal = sideband_ledger(*args, 1)
        lossy = sideband_ledger(*args, .99)
        self.assertGreater(ideal.cold_heat, 0)
        self.assertAlmostEqual(ideal.cold_heat+ideal.hot_heat+ideal.pump, ideal.escaped)
        self.assertAlmostEqual(lossy.cold_heat+lossy.hot_heat+lossy.pump, lossy.escaped)
        self.assertAlmostEqual(lossy.cold_heat, ideal.cold_heat)
        self.assertAlmostEqual(lossy.escaped, .99*ideal.escaped)
        self.assertLess(lossy.hot_heat, ideal.hot_heat)
        self.assertLess(lossy.escaped-lossy.pump, 0)

    def test_invalid(self):
        for rates in ((0, 0, 0, 0), (1, .2, .1, .2), (1, .2, -1, 0)):
            with self.assertRaises(ValueError):
                optical_parent(1, 1, 1, *rates)
        for energies, pump, escape in (((18, 16, 3), 1500, 1),
                                       ((18, 16, 2), 18, 1),
                                       ((18, 16, 2), 1500, 1.1)):
            with self.assertRaises(ValueError):
                sideband_ledger(energies, pump, (1, 1, 1), (1, .2, .1, 0), escape)

    def test_screen_closes_and_obeys_single_pass_bound(self):
        from experiments.optical_sink_screen import run

        result = run()
        self.assertEqual(len(result["rows"]), 72)
        for row in result["rows"]:
            self.assertAlmostEqual(row["closure_mev_per_gamma"], 0, places=10)
            if row["cold_mev_per_gamma"] > 0:
                bound = result["ideal_single_pass_pump_lower_bound_w"][str(row["pump_mev"])]
                self.assertGreaterEqual(row["scattered_pump_w_for_target"], bound)

    def test_numeric_range_rejection(self):
        with self.assertRaises(ValueError):
            optical_parent(1, 2, 3, 1e308, 1e308, 1, 0)
        with self.assertRaises(ValueError):
            sideband_ledger((18, 16, 2), 1e308, (10, 1, 1), (1, .2, 10, 0), 1)
