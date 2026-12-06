import unittest

from materials_lab.four_level import four_level, ring


class FourLevelTests(unittest.TestCase):
    def test_ring_equilibrium(self):
        current, p = ring((2, 3, 4, 5), (1, 3, 4, 10))
        self.assertAlmostEqual(current, 0)
        self.assertAlmostEqual(sum(p), 1)
        self.assertAlmostEqual(p[1]/p[0], 2)

    def test_ring_currents(self):
        f, b = (2, 3, 4, 5), (1, 1, 1, 1)
        current, p = ring(f, b)
        for i in range(4):
            self.assertAlmostEqual(current, f[i]*p[i]-b[i]*p[(i+1)%4])
        self.assertGreater(current, 0)

    def test_common_temperature_equilibrium(self):
        x = four_level(96, 0, 50, 310, 310, 1, 1)
        for name in ("cold", "work", "hot", "optical", "entropy"):
            self.assertAlmostEqual(x[name], 0)

    def test_gain_requires_separate_heat_dump(self):
        x = four_level(96, 50, 110, 310, 326, 1, 10)
        self.assertGreater(x["inversion"], 0)
        self.assertGreater(x["cold"], 0)
        self.assertGreater(x["hot"], x["cold"])
        self.assertAlmostEqual(x["cold"]+x["work"], x["hot"]+x["optical"])
        self.assertAlmostEqual(x["photon_residual"], 0)
        y = four_level(96, 50, 90, 310, 326, 1, 10)
        self.assertLess(y["inversion"], 0)

    def test_invalid(self):
        for f,b in (((1, 2), (1, 2)), ((0, 0, 0, 0), (0, 0, 0, 0)),
                    ((1, 1, 1, -1), (1, 1, 1, 1))):
            with self.assertRaises(ValueError):
                ring(f,b)
        for q,w,h,tc,th,m,k in ((0,50,10,310,326,1,1),
                              (96,50,146,310,326,1,1),
                              (96,50,10,310,326,1,0)):
            with self.assertRaises(ValueError):
                four_level(q,w,h,tc,th,m,k)

    def test_full_screen_energy_and_inversion_contract(self):
        from experiments.four_level_screen import run

        data = run()
        rows = data['rows']
        self.assertEqual(len(rows), 72)
        inverted = [r for r in rows if r['inversion'] > 0]
        self.assertEqual(len(inverted), 32)
        for row in rows:
            self.assertAlmostEqual(row['closure'], 0, places=10)
            self.assertAlmostEqual(row['photon_residual'], 0, places=10)
            self.assertGreaterEqual(row['entropy'], 0)
        for row in inverted:
            self.assertGreater(row['dump_mev'], data['necessary_dump_for_gain_mev'])
            self.assertGreater(row['hot'], row['cold'])

    def test_disconnected_ring_is_rejected(self):
        with self.assertRaises(ValueError):
            ring((1, 0, 0, 0), (0, 0, 0, 0))

    def test_heat_backflow_without_work(self):
        row = four_level(96, 0, 50, 310, 326, 1, 1)
        self.assertLess(row['cold'], 0)
        self.assertGreater(row['entropy'], 0)
        self.assertAlmostEqual(row['cold'], row['hot']+row['optical'])
