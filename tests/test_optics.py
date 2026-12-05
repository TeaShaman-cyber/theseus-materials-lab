import math
import unittest

from materials_lab.optics import (
    absorption_per_um,
    escape_fraction,
    interpolate_nk,
    planar_rt,
    reflectance,
)


class OpticsTests(unittest.TestCase):
    def test_interpolation_and_domain(self):
        rows = [(1, 3, 0.1), (2, 4, 0.3)]
        self.assertAlmostEqual(interpolate_nk(rows, 1.5)[0], 3.5)
        self.assertAlmostEqual(interpolate_nk(rows, 1.5)[1], 0.2)
        self.assertEqual(interpolate_nk(rows, 2), (4, 0.3))
        for bad in (0.9, 2.1, float("nan")):
            with self.assertRaises(ValueError):
                interpolate_nk(rows, bad)
        for bad in ([], [(1, 3, 0)], [(2, 3, 0), (1, 3, 0)], [(1, 3, -1), (2, 3, 0)]):
            with self.assertRaises(ValueError):
                interpolate_nk(bad, 1)

    def test_fresnel_and_absorption(self):
        self.assertAlmostEqual(reflectance(3, 0, 1), 0.25)
        self.assertAlmostEqual(reflectance(3, 1, 1), 5/17)
        self.assertAlmostEqual(absorption_per_um(1, 0.1), 0.4*math.pi)
        self.assertEqual(absorption_per_um(1, 0), 0)
        for args in [(0, 0, 1), (1, -1, 1), (1, 0, 0)]:
            with self.assertRaises(ValueError):
                reflectance(*args)
        with self.assertRaises(ValueError):
            absorption_per_um(0, 0)

    def test_bare_interface_and_quarter_wave(self):
        for pol in ("s", "p"):
            r, t = planar_rt(4, 1, [], 1, 0, pol)
            self.assertAlmostEqual(r, 0.36)
            self.assertAlmostEqual(t, 0.64)
            r, t = planar_rt(4, 1, [(2, 0.125)], 1, 0, pol)
            self.assertAlmostEqual(r, 0, places=12)
            self.assertAlmostEqual(t, 1)

    def test_conservation_and_total_internal_reflection(self):
        for pol in ("s", "p"):
            for angle in (0, 0.1, 0.3):
                r, t = planar_rt(3, 1.5, [(2.1, 0.1), (1.8, 0.15)], 0.9, angle, pol)
                self.assertAlmostEqual(r+t, 1, places=12)
                self.assertGreaterEqual(r, 0)
                self.assertGreaterEqual(t, 0)
            self.assertEqual(planar_rt(3, 1, [], 1, 0.5, pol), (1, 0))

    def test_brewster_and_zero_thickness(self):
        self.assertAlmostEqual(planar_rt(1, 2, [], 1, math.atan(2), "p")[0], 0)
        self.assertAlmostEqual(planar_rt(3, 1, [(2, 0)], 1, 0, "s")[0], 0.25)

    def test_angular_average(self):
        self.assertAlmostEqual(escape_fraction(1, 1, [], 1), 0.5)
        bare = escape_fraction(4, 1, [], 1)
        coated = escape_fraction(4, 1, [(2, 0.125)], 1)
        self.assertGreater(coated, bare)
        self.assertLessEqual(coated, (1-math.sqrt(1-1/16))/2)
        with self.assertRaises(ValueError):
            escape_fraction(1, 1, [], 1, samples=0)

    def test_invalid_stack(self):
        for args in [(0,1,[],1,0,"s"), (1,1,[],0,0,"s"), (1,1,[],1,-1,"s"),
                     (1,1,[],1,0,"x"), (1,1,[(0,1)],1,0,"s"),
                     (1,1,[(2,-1)],1,0,"s"), (3,2,[(1,1)],1,0.5,"s")]:
            with self.assertRaises(ValueError):
                planar_rt(*args)

    def test_two_quarter_wave_layers_against_admittance_identity(self):
        # Independent closed form: each quarter-wave layer inverts admittance.
        n0, n1, n2, ns = 3.5, 2.3, 1.8, 1.45
        effective = n1**2 * ns / n2**2
        expected = ((n0-effective)/(n0+effective))**2
        r,t = planar_rt(n0,ns,[(n1,1/(4*n1)),(n2,1/(4*n2))],1,0,"s")
        self.assertAlmostEqual(r,expected,places=12)
        self.assertAlmostEqual(t,1-expected,places=12)

    def test_fixture_and_quadrature(self):
        from experiments.optical_screen import run
        results = run()["results"]
        self.assertEqual(len(results),12)
        self.assertAlmostEqual(results[0]["absorbing_bare_normal_r"],0.179554,places=5)
        self.assertAlmostEqual(results[3]["one_face_escape_fraction"],0.040172,places=5)
        for row in results:
            self.assertLess(row["quadrature_delta"],2e-6)
            self.assertAlmostEqual(row["transparent_normal_r"]+row["transparent_normal_t"],1,places=12)
            self.assertEqual(row["film_k_data"] or 0,0)
