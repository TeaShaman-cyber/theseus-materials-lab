import unittest

from materials_lab.mode_balance import bose
from materials_lab.purcell_cooling import purcell_cooling


class PurcellCoolingTests(unittest.TestCase):
    def setUp(self):
        self.common = {
            "pump_intensity_w_cm2": 1e7,
            "sigma_eff_cm2": 1e-22,
            "transition_energy_ev": 1.24,
            "phonon_energy_ev": 0.05,
            "phonon_occupation": bose(50, 300),
            "gamma_r_s": 625,
            "gamma_nr_s": 0,
            "ion_density_cm3": 2e20,
            "background_outcoupling": 1,
        }

    def test_reproduces_alice_cw_screen(self):
        row = purcell_cooling(**self.common, purcell_factor=0,
                              cavity_outcoupling=1)
        self.assertAlmostEqual(row["excited_fraction"], 0.1159704320, places=9)
        self.assertAlmostEqual(row["gross_cold_w_cm3"], 116.1281978, places=6)
        self.assertAlmostEqual(row["net_cooling_w_cm3"], row["gross_cold_w_cm3"], places=9)

    def test_ideal_purcell_drain_recovers_pump_ceiling(self):
        row = purcell_cooling(**self.common, purcell_factor=1e4,
                              cavity_outcoupling=1)
        self.assertAlmostEqual(row["gross_cold_w_cm3"], 1418.4409345, places=5)
        self.assertAlmostEqual(row["net_cooling_w_cm3"], row["gross_cold_w_cm3"], places=8)
        self.assertAlmostEqual(row["effective_external_yield"], 1)

    def test_bad_cavity_outcoupling_can_turn_drain_into_heating(self):
        row = purcell_cooling(**self.common, purcell_factor=1e4,
                              cavity_outcoupling=.95)
        self.assertGreater(row["gross_cold_w_cm3"], 0)
        self.assertLess(row["net_cooling_w_cm3"], 0)
        self.assertLess(row["effective_external_yield"], row["cooling_yield_threshold"])

    def test_nonradiative_loss_is_in_cooling_threshold(self):
        row = purcell_cooling(**{**self.common, "gamma_nr_s": 625*1000},
                              purcell_factor=1e4, cavity_outcoupling=.99)
        self.assertLess(row["net_cooling_w_cm3"], 0)

    def test_signed_energy_ledger_closes(self):
        for fp, eta, nr in ((0, 1, 0), (10, .99, 0), (1e4, .95, 0),
                            (1e3, .99, 625*3)):
            row = purcell_cooling(**{**self.common, "gamma_nr_s": nr},
                                  purcell_factor=fp, cavity_outcoupling=eta)
            self.assertAlmostEqual(row["population_residual_s"], 0, places=10)
            self.assertAlmostEqual(row["energy_closure_w_cm3"], 0, places=8)
            self.assertAlmostEqual(row["net_cooling_w_cm3"],
                                   row["useful_optical_w_cm3"]-row["net_pump_w_cm3"],
                                   places=8)
            self.assertEqual(row["net_cooling_w_cm3"] > 0,
                             row["yield_margin"] > 0)

    def test_invalid_inputs(self):
        base = dict(self.common, purcell_factor=1, cavity_outcoupling=.9)
        for key, value in (("pump_intensity_w_cm2", -1),
                           ("phonon_occupation", -1),
                           ("gamma_nr_s", -1),
                           ("purcell_factor", -1),
                           ("cavity_outcoupling", 1.1),
                           ("background_outcoupling", -0.1),
                           ("ion_density_cm3", 0)):
            with self.subTest(key=key), self.assertRaises(ValueError):
                purcell_cooling(**{**base, key: value})

    def test_zero_pump_has_no_cooling(self):
        row = purcell_cooling(**{**self.common, "pump_intensity_w_cm2": 0},
                              purcell_factor=10, cavity_outcoupling=1)
        self.assertEqual(row["excited_fraction"], 0)
        self.assertEqual(row["net_cycle_rate_s"], 0)
        self.assertEqual(row["net_cooling_w_cm3"], 0)

    def test_nonfinite_input_is_rejected(self):
        with self.assertRaisesRegex(ValueError, "finite model inputs"):
            purcell_cooling(**{**self.common, "pump_intensity_w_cm2": float("nan")},
                            purcell_factor=1, cavity_outcoupling=1)

    def test_rate_overflow_is_rejected(self):
        with self.assertRaisesRegex(ValueError, "numeric range"):
            purcell_cooling(**{**self.common, "gamma_r_s": 1e308},
                            purcell_factor=10, cavity_outcoupling=1)

    def test_energy_ledger_overflow_is_rejected(self):
        with self.assertRaisesRegex(ValueError, "energy or population ledger"):
            purcell_cooling(**{**self.common, "pump_intensity_w_cm2": 1e100,
                               "gamma_r_s": 1e308, "ion_density_cm3": 1e308},
                            purcell_factor=0, cavity_outcoupling=1)


if __name__ == "__main__":
    unittest.main()
