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
