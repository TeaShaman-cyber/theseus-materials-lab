import unittest

from materials_lab.mode_balance import bose
from materials_lab.phonon_bath import purcell_bath_cooling, purcell_bath_dynamics
from materials_lab.purcell_cooling import purcell_cooling


class PurcellPhononBathTests(unittest.TestCase):
    def setUp(self):
        self.common = {
            "pump_intensity_w_cm2": 1e7,
            "sigma_eff_cm2": 1e-22,
            "transition_energy_ev": 1.24,
            "phonon_energy_ev": 0.05,
            "phonon_bath_temperature_k": 300,
            "phonon_thermalization_time_s": 15e-12,
            "ions_per_mode": 1e8,
            "gamma_r_s": 625,
            "gamma_nr_s": 0,
            "purcell_factor": 1e4,
            "cavity_outcoupling": .99,
            "background_outcoupling": 1,
        }

    def test_fast_bath_limit_reproduces_fixed_bath_model(self):
        row = purcell_bath_cooling(**{**self.common,
                                     "phonon_thermalization_time_s": 1e-24})
        n_eq = bose(50, 300)
        fixed = purcell_cooling(
            pump_intensity_w_cm2=self.common["pump_intensity_w_cm2"],
            sigma_eff_cm2=self.common["sigma_eff_cm2"],
            transition_energy_ev=self.common["transition_energy_ev"],
            phonon_energy_ev=self.common["phonon_energy_ev"],
            phonon_occupation=n_eq,
            gamma_r_s=self.common["gamma_r_s"],
            gamma_nr_s=self.common["gamma_nr_s"],
            purcell_factor=self.common["purcell_factor"],
            cavity_outcoupling=self.common["cavity_outcoupling"],
            ion_density_cm3=1,
            background_outcoupling=self.common["background_outcoupling"],
        )
        self.assertAlmostEqual(row["phonon_occupation"], n_eq, places=12)
        self.assertAlmostEqual(row["gross_cold_w_per_mode"],
                               self.common["ions_per_mode"] * fixed["gross_cold_w_cm3"],
                               delta=1e-12)
        self.assertAlmostEqual(row["net_cooling_w_per_mode"],
                               self.common["ions_per_mode"] * fixed["net_cooling_w_cm3"],
                               delta=1e-12)

    def test_zero_pump_restores_equilibrium_and_zero_power(self):
        row = purcell_bath_cooling(**{**self.common, "pump_intensity_w_cm2": 0})
        self.assertAlmostEqual(row["phonon_occupation"], row["bath_occupation"])
        self.assertEqual(row["excited_fraction"], 0)
        self.assertEqual(row["gross_cold_w_per_mode"], 0)
        self.assertEqual(row["net_cooling_w_per_mode"], 0)

    def test_finite_bath_sets_a_hard_cooling_power_ceiling(self):
        row = purcell_bath_cooling(**self.common)
        ceiling = (self.common["phonon_energy_ev"] * 1.602176634e-19
                   * row["bath_occupation"] / self.common["phonon_thermalization_time_s"])
        self.assertGreater(row["gross_cold_w_per_mode"], 0)
        self.assertLessEqual(row["gross_cold_w_per_mode"], ceiling * (1 + 1e-10))

    def test_more_ions_per_mode_depletes_mode_and_raises_bath_limited_power(self):
        sparse = purcell_bath_cooling(**{**self.common, "ions_per_mode": 1e4})
        dense = purcell_bath_cooling(**{**self.common, "ions_per_mode": 1e10})
        self.assertLess(dense["phonon_occupation"], sparse["phonon_occupation"])
        self.assertGreater(dense["gross_cold_w_per_mode"], sparse["gross_cold_w_per_mode"])
        self.assertLessEqual(dense["gross_cold_w_per_mode"], dense["phonon_bath_ceiling_w_per_mode"])

    def test_slow_thermalization_reduces_steady_cooling_power(self):
        fast = purcell_bath_cooling(**{**self.common, "phonon_thermalization_time_s": 15e-12})
        slow = purcell_bath_cooling(**{**self.common, "phonon_thermalization_time_s": 1e-6})
        self.assertLess(slow["phonon_occupation"], fast["phonon_occupation"])
        self.assertLess(slow["gross_cold_w_per_mode"], fast["gross_cold_w_per_mode"])

    def test_stationary_residuals_and_local_stability(self):
        row = purcell_bath_cooling(**self.common)
        self.assertAlmostEqual(row["population_residual_s"], 0, delta=1e-5)
        self.assertAlmostEqual(row["phonon_residual_s"], 0, delta=1e-5)
        self.assertLess(row["jacobian_trace_s"], 0)
        self.assertGreater(row["jacobian_determinant_s2"], 0)

    def test_stationary_heat_flux_matches_net_ion_cycle(self):
        row = purcell_bath_cooling(**self.common)
        expected_cold = (self.common["phonon_energy_ev"] * 1.602176634e-19
                         * self.common["ions_per_mode"] * row["net_cycle_rate_s_per_ion"])
        self.assertAlmostEqual(row["gross_cold_w_per_mode"], expected_cold, delta=1e-24)
        self.assertAlmostEqual(
            row["net_cooling_w_per_mode"],
            row["useful_optical_power_w_per_mode"] - row["net_pump_power_w_per_mode"],
            delta=1e-24,
        )

    def test_zero_mode_loading_keeps_bath_at_equilibrium(self):
        row = purcell_bath_cooling(**{**self.common, "ions_per_mode": 0})
        self.assertEqual(row["phonon_occupation"], row["bath_occupation"])
        self.assertEqual(row["gross_cold_w_per_mode"], 0)
        self.assertEqual(row["net_cooling_w_per_mode"], 0)

    def test_zero_thermal_occupation_has_no_cooling(self):
        row = purcell_bath_cooling(**{
            **self.common,
            "transition_energy_ev": 200,
            "phonon_energy_ev": 100,
            "phonon_bath_temperature_k": 1,
        })
        self.assertEqual(row["bath_occupation"], 0)
        self.assertEqual(row["phonon_occupation"], 0)
        self.assertEqual(row["gross_cold_w_per_mode"], 0)

    def test_transient_reverse_stokes_heats_the_mode(self):
        row = purcell_bath_cooling(**self.common)
        ledger = purcell_bath_dynamics(
            excited_fraction=.9,
            phonon_occupation=.1,
            pump_rate_s=row["pump_rate_s"],
            gamma_total_s=row["gamma_total_s"],
            gamma_useful_s=row["gamma_useful_s"],
            bath_occupation=row["bath_occupation"],
            phonon_thermalization_time_s=self.common["phonon_thermalization_time_s"],
            ions_per_mode=self.common["ions_per_mode"],
            transition_energy_ev=self.common["transition_energy_ev"],
            phonon_energy_ev=self.common["phonon_energy_ev"],
        )
        self.assertLess(ledger["net_cycle_rate_s_per_ion"], 0)
        self.assertGreater(ledger["phonon_derivative_s"], 0)

    def test_dynamic_function_rejects_nonfinite_inputs_and_invalid_energy_pair(self):
        row = purcell_bath_cooling(**self.common)
        common = {
            "excited_fraction": .02,
            "phonon_occupation": .1,
            "pump_rate_s": row["pump_rate_s"],
            "gamma_total_s": row["gamma_total_s"],
            "gamma_useful_s": row["gamma_useful_s"],
            "bath_occupation": row["bath_occupation"],
            "phonon_thermalization_time_s": self.common["phonon_thermalization_time_s"],
            "ions_per_mode": self.common["ions_per_mode"],
            "transition_energy_ev": self.common["transition_energy_ev"],
            "phonon_energy_ev": self.common["phonon_energy_ev"],
        }
        for key, value in (("excited_fraction", float("nan")),
                           ("phonon_occupation", float("inf")),
                           ("transition_energy_ev", self.common["phonon_energy_ev"])):
            with self.subTest(key=key, value=value), self.assertRaises(ValueError):
                purcell_bath_dynamics(**{**common, key: value})

    def test_dynamic_function_rejects_finite_inputs_that_overflow_ledger(self):
        with self.assertRaisesRegex(ValueError, "numeric range"):
            purcell_bath_dynamics(
                excited_fraction=.5,
                phonon_occupation=1e308,
                pump_rate_s=1e308,
                gamma_total_s=1e308,
                gamma_useful_s=1e308,
                bath_occupation=1e308,
                phonon_thermalization_time_s=1e308,
                ions_per_mode=1e308,
                transition_energy_ev=1e308,
                phonon_energy_ev=1,
            )

    def test_model_rejects_nonfinite_inputs_and_rate_overflow(self):
        with self.assertRaisesRegex(ValueError, "finite model inputs"):
            purcell_bath_cooling(**{**self.common, "sigma_eff_cm2": float("inf")})
        with self.assertRaisesRegex(ValueError, "model rates"):
            purcell_bath_cooling(**{
                **self.common,
                "gamma_r_s": 1e308,
                "purcell_factor": 1e308,
            })

    def test_model_rejects_optical_population_rate_overflow(self):
        with self.assertRaisesRegex(ValueError, "optical population rate"):
            purcell_bath_cooling(**{
                **self.common,
                "phonon_energy_ev": 1e-308,
            })

    def test_model_rejects_phonon_balance_overflow(self):
        with self.assertRaisesRegex(ValueError, "phonon-mode balance"):
            purcell_bath_cooling(
                pump_intensity_w_cm2=1e-15,
                sigma_eff_cm2=1e-308,
                transition_energy_ev=1000,
                phonon_energy_ev=1e-308,
                phonon_bath_temperature_k=300,
                phonon_thermalization_time_s=1e-308,
                ions_per_mode=1,
                gamma_r_s=625,
                gamma_nr_s=0,
                purcell_factor=0,
                cavity_outcoupling=1,
                background_outcoupling=1,
            )

    def test_model_rejects_jacobian_overflow(self):
        with self.assertRaisesRegex(ValueError, "stability coefficients"):
            purcell_bath_cooling(
                pump_intensity_w_cm2=1.9e4,
                sigma_eff_cm2=1e-22,
                transition_energy_ev=1.24,
                phonon_energy_ev=.05,
                phonon_bath_temperature_k=300,
                phonon_thermalization_time_s=15e-12,
                ions_per_mode=1e308,
                gamma_r_s=1e-308,
                gamma_nr_s=0,
                purcell_factor=0,
                cavity_outcoupling=1,
                background_outcoupling=1,
            )

    def test_model_rejects_nonfinite_stationary_ceiling(self):
        with self.assertRaisesRegex(ValueError, "stationary solution"):
            purcell_bath_cooling(
                pump_intensity_w_cm2=5e-16,
                sigma_eff_cm2=1e-308,
                transition_energy_ev=1000,
                phonon_energy_ev=1.72e-4,
                phonon_bath_temperature_k=1e308,
                phonon_thermalization_time_s=1e-307,
                ions_per_mode=0,
                gamma_r_s=1e-308,
                gamma_nr_s=0,
                purcell_factor=0,
                cavity_outcoupling=1,
                background_outcoupling=1,
            )

    def test_dynamic_function_rejects_invalid_state_and_rate(self):
        row = purcell_bath_cooling(**self.common)
        common = {
            "excited_fraction": .02,
            "phonon_occupation": .1,
            "pump_rate_s": row["pump_rate_s"],
            "gamma_total_s": row["gamma_total_s"],
            "gamma_useful_s": row["gamma_useful_s"],
            "bath_occupation": row["bath_occupation"],
            "phonon_thermalization_time_s": self.common["phonon_thermalization_time_s"],
            "ions_per_mode": self.common["ions_per_mode"],
            "transition_energy_ev": self.common["transition_energy_ev"],
            "phonon_energy_ev": self.common["phonon_energy_ev"],
        }
        for key, value in (("excited_fraction", -0.1),
                           ("phonon_occupation", -1),
                           ("gamma_useful_s", row["gamma_total_s"] + 1),
                           ("phonon_thermalization_time_s", 0),
                           ("ions_per_mode", -1)):
            with self.subTest(key=key), self.assertRaises(ValueError):
                purcell_bath_dynamics(**{**common, key: value})

    def test_transient_signed_energy_ledger_closes(self):
        row = purcell_bath_cooling(**self.common)
        ledger = purcell_bath_dynamics(
            excited_fraction=.02,
            phonon_occupation=.1,
            pump_rate_s=row["pump_rate_s"],
            gamma_total_s=row["gamma_total_s"],
            gamma_useful_s=row["gamma_useful_s"],
            bath_occupation=row["bath_occupation"],
            phonon_thermalization_time_s=self.common["phonon_thermalization_time_s"],
            ions_per_mode=self.common["ions_per_mode"],
            transition_energy_ev=self.common["transition_energy_ev"],
            phonon_energy_ev=self.common["phonon_energy_ev"],
        )
        scale = max(abs(ledger[key]) for key in (
            "cold_bath_power_w_per_mode", "net_pump_power_w_per_mode",
            "useful_optical_power_w_per_mode", "local_optical_heat_w_per_mode",
            "phonon_storage_rate_w_per_mode", "excited_storage_rate_w_per_mode",
        ))
        self.assertLess(abs(ledger["energy_closure_w_per_mode"]), scale * 1e-12)
        self.assertAlmostEqual(
            ledger["cold_bath_power_w_per_mode"] + ledger["net_pump_power_w_per_mode"],
            ledger["useful_optical_power_w_per_mode"]
            + ledger["local_optical_heat_w_per_mode"]
            + ledger["phonon_storage_rate_w_per_mode"]
            + ledger["excited_storage_rate_w_per_mode"],
            delta=scale * 1e-12,
        )

    def test_poor_cavity_extraction_still_heats(self):
        row = purcell_bath_cooling(**{**self.common, "cavity_outcoupling": .95})
        self.assertGreater(row["gross_cold_w_per_mode"], 0)
        self.assertLess(row["net_cooling_w_per_mode"], 0)

    def test_invalid_parameters(self):
        for key, value in (("phonon_thermalization_time_s", 0),
                           ("phonon_thermalization_time_s", -1),
                           ("ions_per_mode", -1),
                           ("phonon_bath_temperature_k", 0),
                           ("purcell_factor", -1),
                           ("cavity_outcoupling", 1.1)):
            with self.subTest(key=key, value=value), self.assertRaises(ValueError):
                purcell_bath_cooling(**{**self.common, key: value})


if __name__ == "__main__":
    unittest.main()
