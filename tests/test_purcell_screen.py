import unittest

from experiments.purcell_cooling_screen import run


class PurcellScreenTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.result = run()

    def test_screen_shape_and_alice_reproduction(self):
        self.assertEqual(len(self.result["alice_cw_reproduction"]), 5)
        self.assertEqual(len(self.result["purcell_outcoupling_grid_at_1e7_w_cm2"]), 120)
        expected = (0.14184408, 1.40426611, 12.76685244, 66.89387401, 116.12819778)
        for row, target in zip(self.result["alice_cw_reproduction"], expected):
            self.assertAlmostEqual(row["gross_cold_w_cm3"], target, places=6)

    def test_all_grid_ledgers_close(self):
        for row in self.result["alice_cw_reproduction"] + self.result["purcell_outcoupling_grid_at_1e7_w_cm2"]:
            self.assertAlmostEqual(row["energy_closure_w_cm3"], 0, places=8)

    def test_more_purcell_rate_does_not_rescue_bad_outcoupling(self):
        rows = self.result["purcell_outcoupling_grid_at_1e7_w_cm2"]
        bad = [r for r in rows if r["nonradiative_over_bare_radiative"] == 0
               and r["cavity_outcoupling"] == .95 and r["purcell_factor_effective"] >= 100]
        self.assertTrue(bad)
        self.assertTrue(all(r["net_cooling_w_cm3"] < 0 for r in bad))

    def test_high_outcoupling_recovers_positive_net_cooling(self):
        rows = self.result["purcell_outcoupling_grid_at_1e7_w_cm2"]
        row = next(r for r in rows if r["nonradiative_over_bare_radiative"] == 0
                   and r["cavity_outcoupling"] == 1
                   and r["purcell_factor_effective"] == 10000)
        self.assertGreater(row["net_cooling_w_cm3"], 0)
        self.assertAlmostEqual(row["net_cooling_w_cm3"], row["gross_cold_w_cm3"], places=8)


if __name__ == "__main__":
    unittest.main()
