import unittest

from materials_lab.passive import (
    passive_dirichlet_form,
    passive_entropy_production,
    passive_generator,
    passive_heat_flows,
    passive_stationary_weights,
    passive_symmetric_generator,
    passive_symmetric_kernel,
    passive_temperature_rates,
    passive_uniformized_kernel,
    passive_variance_dissipation,
)


class PassiveGraphTests(unittest.TestCase):
    CAPACITIES = (2.0, 3.0, 5.0)
    EDGES = ((0, 1, 4.0), (1, 2, 2.0), (0, 2, 1.0))
    TEMPERATURES = (310.0, 330.0, 300.0)

    def test_capacity_weighted_generator_is_reversible(self):
        generator = passive_generator(self.CAPACITIES, self.EDGES)
        stationary = passive_stationary_weights(self.CAPACITIES)
        for row in generator:
            self.assertAlmostEqual(sum(row), 0)
        for i in range(3):
            for j in range(3):
                self.assertAlmostEqual(stationary[i] * generator[i][j],
                                       stationary[j] * generator[j][i])
        for column in range(3):
            self.assertAlmostEqual(sum(stationary[i] * generator[i][column]
                                       for i in range(3)), 0)

    def test_symmetric_conjugate_has_capacity_root_as_null_vector(self):
        from math import sqrt

        matrix = passive_symmetric_generator(self.CAPACITIES, self.EDGES)
        stationary = passive_stationary_weights(self.CAPACITIES)
        root = tuple(sqrt(value) for value in stationary)
        for i in range(3):
            for j in range(3):
                self.assertAlmostEqual(matrix[i][j], matrix[j][i])
            self.assertAlmostEqual(sum(matrix[i][j] * root[j] for j in range(3)), 0)
        vector = (1.3, -0.2, 0.8)
        quadratic = -sum(vector[i] * matrix[i][j] * vector[j]
                         for i in range(3) for j in range(3))
        expected = sum(g * (vector[i] / (self.CAPACITIES[i] ** .5)
                            - vector[j] / (self.CAPACITIES[j] ** .5)) ** 2
                       for i, j, g in self.EDGES)
        self.assertGreaterEqual(quadratic, 0)
        self.assertAlmostEqual(quadratic, expected)

    def test_uniformized_kernel_and_symmetric_probability_operator(self):
        from math import sqrt

        kernel, step = passive_uniformized_kernel(self.CAPACITIES, self.EDGES)
        symmetric, symmetric_step = passive_symmetric_kernel(self.CAPACITIES, self.EDGES)
        stationary = passive_stationary_weights(self.CAPACITIES)
        root = tuple(sqrt(value) for value in stationary)
        self.assertGreater(step, 0)
        self.assertEqual(step, symmetric_step)
        for i in range(3):
            self.assertAlmostEqual(sum(kernel[i]), 1)
            self.assertTrue(all(value >= 0 for value in kernel[i]))
            self.assertAlmostEqual(sum(symmetric[i][j] * root[j] for j in range(3)), root[i])
            for j in range(3):
                self.assertAlmostEqual(stationary[i] * kernel[i][j],
                                       stationary[j] * kernel[j][i])
                self.assertAlmostEqual(symmetric[i][j], symmetric[j][i])
                self.assertAlmostEqual(symmetric[i][j], sqrt(kernel[i][j] * kernel[j][i]))

    def test_passive_heat_flows_conserve_energy(self):
        flows = passive_heat_flows(self.TEMPERATURES, self.EDGES)
        self.assertAlmostEqual(sum(flows), 0)
        rates = passive_temperature_rates(self.TEMPERATURES, self.CAPACITIES, self.EDGES)
        self.assertAlmostEqual(sum(c * rate for c, rate in zip(self.CAPACITIES, rates)), 0)

    def test_dirichlet_form_equals_variance_dissipation(self):
        dissipation = passive_variance_dissipation(
            self.TEMPERATURES, self.CAPACITIES, self.EDGES)
        form = passive_dirichlet_form(self.TEMPERATURES, self.CAPACITIES, self.EDGES)
        self.assertLessEqual(dissipation, 0)
        self.assertAlmostEqual(form, -dissipation / sum(self.CAPACITIES))
        rates = passive_temperature_rates(self.TEMPERATURES, self.CAPACITIES, self.EDGES)
        mean = sum(c * t for c, t in zip(self.CAPACITIES, self.TEMPERATURES)) / sum(self.CAPACITIES)
        derivative = sum(c * (t - mean) * rate
                         for c, t, rate in zip(self.CAPACITIES, self.TEMPERATURES, rates))
        self.assertAlmostEqual(derivative, dissipation)

    def test_passive_entropy_production_is_nonnegative(self):
        entropy = passive_entropy_production(self.TEMPERATURES, self.EDGES)
        self.assertGreater(entropy, 0)
        self.assertEqual(passive_entropy_production((300, 300, 300), self.EDGES), 0)

    def test_stationary_weights_follow_capacity_ratio(self):
        self.assertEqual(passive_stationary_weights((1, 2, 3)), (1 / 6, 2 / 6, 3 / 6))

    def test_invalid_graph_inputs(self):
        for capacities in ((1,), (1, 0), (1, float("inf")), (1, float("nan"))):
            with self.subTest(capacities=capacities), self.assertRaises(ValueError):
                passive_generator(capacities, ())
        for edges in (((0, 0, 1),), ((0, 3, 1),), ((0, 1, -1),),
                      ((0, 1, float("nan")),), ((0, 1),)):
            with self.subTest(edges=edges), self.assertRaises(ValueError):
                passive_generator((1, 1, 1), edges)
        with self.assertRaises(ValueError):
            passive_heat_flows((300,), ())
        with self.assertRaises(ValueError):
            passive_entropy_production((300, 0), ((0, 1, 1),))
        with self.assertRaises(ValueError):
            passive_dirichlet_form((1, 2), (1, 1, 1), ())

    def test_numeric_range_and_noniterable_inputs(self):
        with self.assertRaises(ValueError):
            passive_generator(None, ())
        with self.assertRaises(ValueError):
            passive_generator((1, 1), None)
        with self.assertRaises(ValueError):
            passive_generator((1, 1), (None,))
        with self.assertRaises(ValueError):
            passive_temperature_rates(None, (1, 1), ())
        with self.assertRaises(ValueError):
            passive_stationary_weights((1e308, 1e308))
        with self.assertRaises(ValueError):
            passive_stationary_weights((1e-308, 1e308))
        with self.assertRaises(ValueError):
            passive_generator((1e-320, 1), ((0, 1, 1),))
        with self.assertRaises(ValueError):
            passive_heat_flows((1e308, -1e308), ((0, 1, 1),))
        with self.assertRaises(ValueError):
            passive_temperature_rates((0, 1), (1e-320, 1), ((0, 1, 1),))
        with self.assertRaises(ValueError):
            passive_variance_dissipation((1e308, -1e308), (1, 1), ((0, 1, 1),))
        with self.assertRaises(ValueError):
            passive_dirichlet_form((1, 1), (1e308, 1e308), ())
        with self.assertRaises(ValueError):
            passive_entropy_production((1e308, 1e-308), ((0, 1, 1),))
