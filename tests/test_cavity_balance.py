import unittest

from materials_lab.cavity_balance import cavity_balance


class CavityTests(unittest.TestCase):
    def test_equilibrium(self):
        x = cavity_balance(6, 16, 310, 310, 0, 1, .1, .2, 10, 1, .1)
        for key in ("cold", "work", "guided", "local", "entropy"):
            self.assertAlmostEqual(x[key], 0, places=9)

    def test_energy_and_population_balance(self):
        x = cavity_balance(6, 16, 310, 326, 50, 1, .1, .2, 10, 1, .1)
        self.assertGreater(x["guided"], 0)
        self.assertLess(x["inversion"], 0)
        self.assertGreater(x["cold"], 0)
        self.assertGreater(x["entropy"], 0)
        self.assertAlmostEqual(x["cold"]+x["work"], x["guided"]+x["local"])
        self.assertAlmostEqual(x["photon_residual"], 0)

    def test_trapping_reduces_net_radiative_flow(self):
        a = cavity_balance(6, 16, 310, 326, 50, 1, .1, 0, 10, .001, 0)
        b = cavity_balance(6, 16, 310, 326, 50, 1, .1, 0, 10, 10, 0)
        self.assertGreater(a["photons"], b["photons"])
        self.assertLess(a["guided"], b["guided"])
        self.assertLess(a["inversion"], 0)

    def test_hot_backflow(self):
        x = cavity_balance(6, 16, 310, 326, 0, 1, .1, .2, 10, 1, .1)
        self.assertLess(x["cold"], 0)
        self.assertGreater(x["entropy"], 0)

    def test_invalid(self):
        for out, loss in ((0, 0), (-1, 1)):
            with self.assertRaises(ValueError):
                cavity_balance(6, 16, 310, 326, 50, 1, .1, .2, 10, out, loss)

    def test_screen_invariants(self):
        from experiments.cavity_balance_screen import run

        rows = run()["rows"]
        self.assertEqual(len(rows), 90)
        for row in rows:
            self.assertLess(row["inversion"], 0)
            self.assertGreaterEqual(row["entropy"], 0)
            self.assertAlmostEqual(row["closure"], 0)
            self.assertAlmostEqual(row["photon_residual"], 0)
            self.assertGreaterEqual(row["photons"], row["bath_photons"])

    def test_invalid_inputs(self):
        for steps, gap, work in ((0, 16, 50), (6, 0, 50), (6, 16, -1)):
            with self.assertRaises(ValueError):
                cavity_balance(steps, gap, 310, 326, work, 1, .1, .2, 10, 1, .1)
        with self.assertRaises(ValueError):
            cavity_balance(6, 16, 310, 326, 50, 1e308, 1e308, 1e308, 10, 1, .1)
        with self.assertRaises(ValueError):
            cavity_balance(6, 16, 310, 326, 50, 1, 10, .2, 1e308, 1, .1)
