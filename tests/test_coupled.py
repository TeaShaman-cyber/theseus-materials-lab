import unittest

from materials_lab.coupled import (
    active_entropy,
    capacity,
    required_active,
    thermal_rates,
)


class CoupledTests(unittest.TestCase):
    def test_required_transfer_closes_both_balances(self):
        hot, q = required_active(30, 100, 0.01, 0.3, 5, 310, 300)
        self.assertAlmostEqual(hot, 326)
        self.assertAlmostEqual(q, 35.8)
        cold_rate, hot_rate = thermal_rates(310, hot, 300, 30, 100, 0.01, 0.3, 5, q)
        self.assertAlmostEqual(cold_rate, 0)
        self.assertAlmostEqual(hot_rate, 0)

    def test_signed_capacity_inverts_required_transfer(self):
        _, q = required_active(30, 100, 0.01, 0.3, 5, 310, 300)
        self.assertAlmostEqual(capacity(q, 100, 0.01, 0.3, 5, 310, 300), 30)
        self.assertAlmostEqual(capacity(0, 0, 0, 1, 1, 310, 300), 5)
        self.assertLess(capacity(0, 100, 0.1, 1, 5, 300, 300), 0)
        self.assertEqual(capacity(0, 0, 0, 0, 5, 300, 300), 0)

    def test_energy_conservation_away_from_steady_state(self):
        for cold, hot in ((300, 310), (310, 300), (300, 300)):
            a, b = thermal_rates(cold, hot, 298, 30, 100, 0.2, 2, 5, 40)
            self.assertAlmostEqual(a+b, 130-5*(hot-298))

    def test_ideal_work_entropy_necessary_condition(self):
        self.assertAlmostEqual(active_entropy(300, 330, 100, 10), 0)
        self.assertLess(active_entropy(300, 330, 101, 10), 0)
        self.assertGreater(active_entropy(330, 300, 100, 0), 0)
        self.assertEqual(active_entropy(300, 300, 0, 0), 0)

    def test_invalid_inputs(self):
        for args in ((30,100,1.1,0.3,5,310,300),
                     (30,100,0.1,-1,5,310,300),
                     (30,100,0.1,1,0,310,300),
                     (30,100,0.1,1,5,0,300),
                     (30,float("nan"),0,1,5,310,300)):
            with self.assertRaises(ValueError):
                required_active(*args)
        with self.assertRaises(ValueError):
            capacity(-1,100,0,1,5,310,300)
        with self.assertRaises(ValueError):
            active_entropy(300,330,1,-1)

    def test_no_active_stage_can_be_required_to_reverse(self):
        _, q = required_active(0,0,0,1,5,310,300)
        self.assertEqual(q,-10)

    def test_pump_increment_can_reduce_capacity(self):
        # Q = alpha * (1-f) * W, all remaining pump energy rejected hot.
        def load(w, g):
            return capacity(0.4 * 0.99 * w, w, 0.01, g, 5, 310, 300)

        self.assertGreater(load(101, 0.3), load(100, 0.3))
        self.assertLess(load(101, 3), load(100, 3))

    def test_nonfinite_load(self):
        with self.assertRaises(ValueError):
            required_active(float("nan"), 100, 0.01, 0.3, 5, 310, 300)
