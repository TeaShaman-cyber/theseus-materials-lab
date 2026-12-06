import unittest

from experiments.unified_screen import run


class UnifiedScreenTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.result = run()

    def test_capacity_weighted_graph_is_explicitly_parametric(self):
        graph = self.result["passive_reversible_graph"]
        self.assertIsNone(graph["heat_capacity_data"])
        self.assertIsNone(graph["numeric_generator"])
        self.assertIsNone(graph["numeric_symmetric_generator"])
        self.assertIsNone(graph["numeric_uniformized_kernel"])
        self.assertIsNone(graph["uniformization_step_s"])
        self.assertIn("unit length", graph["positive_eigenvector_rule"])
        self.assertIsNone(graph["numeric_symmetric_kernel"])
        self.assertIn("P=I+tau*Q", graph["uniformization_rule"])
        self.assertIsNone(graph["spectral_gap_s_inv"])
        self.assertIn("S=diag(sqrt(pi))", graph["symmetric_operator_rule"])
        self.assertIn("pi_i=C_i", graph["reversible_measure_rule"])
        self.assertGreaterEqual(graph["interface_entropy_production_w_k"], 0)

    def test_cycle_and_coupled_balances_close(self):
        available_work = self.result["assumptions"]["available_work_w"]
        for scenario in self.result["degeneracy_sensitivity"]:
            for work_gap in scenario["work_gap_results"]:
                for key in ("best_throughput", "best_entropy_admissible"):
                    row = work_gap[key]
                    if row is None:
                        continue
                    self.assertAlmostEqual(sum(row["stationary_state_probabilities"]), 1)
                    self.assertAlmostEqual(
                        row["hot_cycle_rejection_w"],
                        row["cold_extraction_w"] + row["work_draw_w"],
                    )
                    self.assertAlmostEqual(
                        row["work_draw_w"] + row["unused_work_dump_w"], available_work,
                    )
                    self.assertAlmostEqual(row["whole_device_energy_closure_w"], 0, places=10)
                    self.assertAlmostEqual(row["entropy_decomposition_residual_w_k"], 0, places=10)

    def test_synthetic_state_weights_are_not_material_data(self):
        baseline, sensitivity = self.result["degeneracy_sensitivity"]
        self.assertEqual(baseline["state_degeneracies"], [1, 1, 1])
        self.assertEqual(sensitivity["state_degeneracies"], [1, 2, 4])
        self.assertIn("synthetic", sensitivity["label"])
        self.assertTrue(any("not measured" in item for item in self.result["limitations"]))
