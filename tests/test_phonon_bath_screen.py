import unittest

from experiments.phonon_bath_screen import run


class PurcellPhononBathScreenTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.result = run()

    def test_screen_shape_and_steady_state_invariants(self):
        rows = self.result["rows"]
        self.assertEqual(len(rows), 90)
        self.assertTrue(all(row["linearly_stable"] for row in rows))
        for row in rows:
            scale = max(abs(row[key]) for key in (
                "gross_cold_w_per_mode", "net_pump_power_w_per_mode",
                "useful_optical_power_w_per_mode", "local_optical_heat_w_per_mode",
                "phonon_storage_rate_w_per_mode", "excited_storage_rate_w_per_mode",
            ))
            self.assertLess(abs(row["energy_closure_w_per_mode"]), max(scale * 1e-12, 1e-300))
        self.assertTrue(all(abs(row["population_residual_s"]) < 1e-5 for row in rows))
        for row in rows:
            phonon_scale = (
                1 / row["phonon_thermalization_time_s"]
                * abs(row["bath_occupation"] - row["phonon_occupation"])
                + row["ions_per_mode"] * abs(row["net_cycle_rate_s_per_ion"])
            )
            self.assertLess(abs(row["phonon_residual_s"]), max(1e-4, phonon_scale * 1e-12))

    def test_photonic_yield_controls_cooling_sign(self):
        rows = self.result["rows"]
        good = next(row for row in rows if row["optical_scenario"]
                    == "hypothetical_high_Purcell_99pct_output")
        borderline = next(row for row in rows if row["optical_scenario"]
                          == "hypothetical_high_Purcell_95pct_output")
        benchmark = next(row for row in rows if row["optical_scenario"]
                         == "hBN_SiN_photonic_benchmark")
        self.assertGreater(good["net_cooling_w_per_mode"], 0)
        self.assertLess(borderline["net_cooling_w_per_mode"], 0)
        self.assertLess(benchmark["net_cooling_w_per_mode"], 0)

    def test_more_ions_per_mode_saturates_at_bath_supply(self):
        rows = [row for row in self.result["rows"]
                if row["thermalization_scenario"] == "15_ps_interlayer_anchor"
                and row["optical_scenario"] == "hypothetical_high_Purcell_99pct_output"]
        powers = [row["gross_cold_w_per_mode"] for row in rows]
        self.assertEqual(powers, sorted(powers))
        self.assertLess(powers[-1] - powers[-2], powers[-1] * .01)
        self.assertLessEqual(powers[-1], rows[-1]["phonon_bath_ceiling_w_per_mode"])

    def test_external_silicon_scattering_proxy_is_explicitly_separate(self):
        row = next(row for row in self.result["rows"]
                   if row["thermalization_scenario"] == "7_99_ps_Si_50meV_scattering_proxy"
                   and row["ions_per_mode"] == 1e8
                   and row["optical_scenario"] == "hypothetical_high_Purcell_99pct_output")
        self.assertAlmostEqual(row["phonon_thermalization_time_s"], 7.99287e-12)
        provenance = self.result["thermalization_time_provenance"][
            "7_99_ps_Si_50meV_scattering_proxy"
        ]
        self.assertIn("Cross-material proxy only", provenance)
        self.assertIn("not identical", provenance)

    def test_yag_rta_proxy_is_included_and_explicitly_caveated(self):
        row = next(row for row in self.result["rows"]
                   if row["thermalization_scenario"] == "1_184_ps_YAG_50meV_3ph_RTA_proxy"
                   and row["ions_per_mode"] == 1e8
                   and row["optical_scenario"] == "hypothetical_high_Purcell_99pct_output")
        self.assertAlmostEqual(row["phonon_thermalization_time_s"], 1.1844e-12)
        provenance = self.result["thermalization_time_provenance"][
            "1_184_ps_YAG_50meV_3ph_RTA_proxy"
        ]
        self.assertIn("Phonix v2026.03.28.1", provenance)
        self.assertIn("RTA", provenance)
        self.assertIn("not a direct measurement of tau_v", provenance)
        self.assertIn("no four-phonon", provenance)

    def test_slower_bath_replenishment_requires_more_modes(self):
        rows = self.result["rows"]
        fast = next(row for row in rows if row["thermalization_scenario"]
                    == "15_ps_interlayer_anchor" and row["ions_per_mode"] == 1e8
                    and row["optical_scenario"] == "hypothetical_high_Purcell_99pct_output")
        slow = next(row for row in rows if row["thermalization_scenario"]
                    == "0_85_ns_40GHz_LA_anchor" and row["ions_per_mode"] == 1e8
                    and row["optical_scenario"] == "hypothetical_high_Purcell_99pct_output")
        self.assertGreater(slow["required_modes_for_30w"], fast["required_modes_for_30w"])

    def test_required_mode_count_is_not_below_idealized_bath_floor(self):
        for row in self.result["rows"]:
            if row["required_modes_for_30w"] is not None:
                self.assertGreaterEqual(
                    row["required_modes_for_30w"],
                    row["minimum_modes_at_bath_ceiling_for_30w"],
                )


if __name__ == "__main__":
    unittest.main()
