import unittest

import numpy as np
from conditioning import bounds, make_state


class ConditioningTests(unittest.TestCase):
    def test_bounds_and_exclusion(self):
        v = np.array([-3.,1.])
        t = np.array([0.,5.])
        d, lower, upper, q = bounds(t,v,4.)
        np.testing.assert_array_equal(d,[3.,8.])
        self.assertEqual(lower,1.)
        self.assertEqual(upper,12.)
        self.assertAlmostEqual(q,2/3)
        with self.assertRaises(ValueError):
            bounds(t,v,2.)

    def test_normalized_states(self):
        m = np.zeros((4,)*3,dtype=bool)
        m[0,0,0] = m[1,0,0] = m[-1,0,0] = True
        t = np.array([0.,1.,1.])
        v = np.arange(64.).reshape(m.shape)
        for name in ("decaying","flat","localized"):
            x = make_state(name,m,t,v,3334)
            self.assertEqual(x.shape,(3,))
            self.assertAlmostEqual(np.linalg.norm(x),1.)
            np.testing.assert_array_equal(x,make_state(name,m,t,v,3334))
        np.testing.assert_allclose(np.abs(make_state("localized",m,t,v,3334)),1/np.sqrt(3))


if __name__ == "__main__":
    unittest.main()
