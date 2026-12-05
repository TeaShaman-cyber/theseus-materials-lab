import math
import unittest

from materials_lab.kinetics import cycle_current, cycle_powers


class KineticsTests(unittest.TestCase):
    def test_equilibrium_and_reversible_limit(self):
        self.assertAlmostEqual(cycle_current(.03, 0, 300, 300, 1, 1, 1), 0)
        self.assertAlmostEqual(cycle_current(.1, .01, 300, 330, 1, 1, 1), 0)

    def test_three_level_current_independent_reference(self):
        # At equal temperatures and gaps choose exp(-Ec/kT)=1/2,
        # exp(-Eh/kT)=1/4. Tree sum is 5.25, numerator 0.25.
        e = 8.617333262145e-5 * 300 * math.log(2)
        self.assertAlmostEqual(cycle_current(e, e, 300, 300, 1, 1, 1), .25/5.25)

    def test_energy_entropy_and_reverse(self):
        for ec, ew in ((.03, .05), (1, .01)):
            j = cycle_current(ec, ew, 310, 326, 1e12, 1e12, 1e12)
            q, w, h, sigma = cycle_powers(j, ec, ew, 310, 326, 1e12)
            self.assertAlmostEqual(q+w, h)
            self.assertGreaterEqual(sigma, 0)
            self.assertEqual(q > 0, ec == .03)

    def test_rate_scaling(self):
        args = (.03, .05, 310, 326)
        self.assertAlmostEqual(cycle_current(*args, 2, 2, 2),
                               2*cycle_current(*args, 1, 1, 1))
        self.assertEqual(cycle_current(*args, 1, 0, 1), 0)

    def test_invalid(self):
        for args in ((0,.05,310,326,1,1,1),(.03,-1,310,326,1,1,1),
                     (.03,.05,0,326,1,1,1),(.03,.05,310,326,-1,1,1),
                     (.03,.05,310,326,1,float("nan"),1)):
            with self.assertRaises(ValueError):
                cycle_current(*args)
        with self.assertRaises(ValueError):
            cycle_powers(1,.03,.05,310,326,-1)

    def test_nonfinite_energy_or_temperature(self):
        for ec, ew, cold, hot in ((float("nan"), .05, 310, 326),
                                  (.03, .05, 310, float("inf"))):
            with self.assertRaises(ValueError):
                cycle_current(ec, ew, cold, hot, 1, 1, 1)

    def test_state_weights_recover_equilibrium_boltzmann_measure(self):
        from materials_lab.kinetics import cycle_rates, cycle_stationary_distribution

        ec, temperature = 0.08, 300
        weights = (1, 2, 4)
        rates = cycle_rates(ec, 0, temperature, temperature, 2, 3, 5, weights)
        stationary = cycle_stationary_distribution(rates)
        raw = (weights[0], weights[1] * math.exp(-ec / (8.617333262145e-5 * temperature)),
               weights[2] * math.exp(-ec / (8.617333262145e-5 * temperature)))
        total = sum(raw)
        for actual, expected in zip(stationary, raw):
            self.assertAlmostEqual(actual, expected / total)
        a, b, c, d, e, f = rates
        self.assertAlmostEqual(stationary[0] * a, stationary[1] * b)
        self.assertAlmostEqual(stationary[1] * c, stationary[2] * d)
        self.assertAlmostEqual(stationary[2] * e, stationary[0] * f)

    def test_stationary_distribution_satisfies_generator_and_equal_edge_currents(self):
        from materials_lab.kinetics import (
            cycle_current_from_rates,
            cycle_generator,
            cycle_rates,
            cycle_stationary_distribution,
        )

        rates = cycle_rates(.03, .05, 310, 326, 1, 2, 3, (1, 3, 7))
        a, b, c, d, e, f = rates
        stationary = cycle_stationary_distribution(rates)
        generator = cycle_generator(rates)
        for row in generator:
            self.assertAlmostEqual(sum(row), 0)
        for column in range(3):
            self.assertAlmostEqual(sum(stationary[row] * generator[row][column]
                                       for row in range(3)), 0, delta=1e-12)
        currents = (stationary[0] * a - stationary[1] * b,
                    stationary[1] * c - stationary[2] * d,
                    stationary[2] * e - stationary[0] * f)
        for current in currents:
            self.assertAlmostEqual(current, cycle_current_from_rates(rates), delta=1e-12)

    def test_degeneracy_changes_throughput_not_cycle_affinity(self):
        from materials_lab.kinetics import (
            cycle_affinity,
            cycle_current_from_rates,
            cycle_rates,
        )

        unit = cycle_rates(.03, .05, 310, 326, 1e12, 1e12, 1e12)
        weighted = cycle_rates(.03, .05, 310, 326, 1e12, 1e12, 1e12, (1, 2, 4))
        self.assertAlmostEqual(cycle_affinity(unit), cycle_affinity(weighted))
        self.assertNotAlmostEqual(cycle_current_from_rates(unit),
                                  cycle_current_from_rates(weighted))

    def test_cycle_affinity_matches_reservoir_entropy_production(self):
        from materials_lab.kinetics import (
            KB_J,
            cycle_affinity,
            cycle_current_from_rates,
            cycle_entropy_production,
            cycle_rates,
        )

        rates = cycle_rates(.03, .05, 310, 326, 1e12, 1e12, 1e12, (1, 2, 4))
        current = cycle_current_from_rates(rates)
        affinity = cycle_affinity(rates)
        entropy = cycle_entropy_production(current, affinity, 100)
        q, w, h, legacy_entropy = cycle_powers(current, .03, .05, 310, 326, 100)
        self.assertAlmostEqual(q + w, h)
        self.assertAlmostEqual(entropy, KB_J * current * 100 * affinity)
        self.assertAlmostEqual(entropy, legacy_entropy)
        self.assertGreaterEqual(entropy, 0)

    def test_invalid_degeneracy_and_cycle_rates(self):
        from materials_lab.kinetics import cycle_rates, cycle_stationary_distribution

        for weights in ((1, 2), (1, 0, 1), (1, float("nan"), 1), (1, -1, 1)):
            with self.subTest(weights=weights), self.assertRaises(ValueError):
                cycle_rates(.03, .05, 310, 326, 1, 1, 1, weights)
        with self.assertRaises(ValueError):
            cycle_rates(.03, .05, 310, 326, 0, 1, 1)
        with self.assertRaises(ValueError):
            cycle_current(.03, .05, 310, 326, 0, 1, 1, (1, 0, 1))
        with self.assertRaises(ValueError):
            cycle_stationary_distribution((0, 0, 0, 0, 0, 0))
        self.assertAlmostEqual(
            sum(cycle_stationary_distribution((1, 1, 0, 1, 1, 1))), 1)

    def test_cycle_numeric_range_and_noniterable_inputs(self):
        from materials_lab.kinetics import (
            cycle_current_from_rates,
            cycle_entropy_production,
            cycle_generator,
            cycle_rates,
        )

        with self.assertRaises(ValueError):
            cycle_rates(.03, .05, 310, 326, 1, 1, 1, None)
        with self.assertRaises(ValueError):
            cycle_current_from_rates(None)
        with self.assertRaises(ValueError):
            cycle_current_from_rates((1e308, 1e-308, 1e-308, 1e-308, 1e-308, 1e-308))
        with self.assertRaises(ValueError):
            cycle_generator((1e308, 1e308, 1e308, 1e308, 1e308, 1e308))
        with self.assertRaises(ValueError):
            cycle_entropy_production(1, 1, -1)
        with self.assertRaises(ValueError):
            cycle_entropy_production(1e308, 1e308, 1e308)

    def test_cycle_power_overflow_is_rejected(self):
        with self.assertRaises(ValueError):
            cycle_powers(1e308, .03, .05, 310, 326, 1e308)

    def test_reverse_rate_underflow_preserves_finite_current(self):
        from materials_lab.kinetics import (
            cycle_affinity,
            cycle_affinity_from_energies,
            cycle_current_from_rates,
            cycle_generator,
            cycle_rates,
            cycle_stationary_distribution,
        )

        args = (.03, .8, 10, 12, 1e12, 1e12, 1e12)
        rates = cycle_rates(*args)
        self.assertEqual(rates.hot_up, 0)
        current = cycle_current_from_rates(rates)
        self.assertAlmostEqual(current, 0.00025324693, places=10)
        self.assertAlmostEqual(cycle_current(*args), current)
        affinity = cycle_affinity_from_energies(*args[:4])
        self.assertTrue(math.isfinite(affinity))
        with self.assertRaisesRegex(ValueError, "rate underflow"):
            cycle_affinity(rates)
        stationary = cycle_stationary_distribution(rates)
        generator = cycle_generator(rates)
        self.assertAlmostEqual(sum(stationary), 1)
        for column in range(3):
            self.assertAlmostEqual(sum(stationary[row] * generator[row][column]
                                       for row in range(3)), 0, delta=1e-12)
        self.assertGreaterEqual(cycle_powers(current, *args[:4], 100)[3], 0)
