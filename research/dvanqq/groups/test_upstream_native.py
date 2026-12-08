"""Contract checks for the direct upstream comparison."""
import unittest

from upstream_native import adapt_driver, adapt_header


class DirectFixtureTests(unittest.TestCase):
    def test_omega_argument(self):
        source = adapt_header()
        self.assertIn("qmod,cell_volume,q,ylm", source)
        self.assertIn("cell_volume/=omega", source)

    def test_direct_cases(self):
        source = adapt_driver()
        self.assertIn("do i=1,9", source)
        self.assertIn("nat_l=0", source)
        self.assertIn("ng=0", source)
        self.assertIn("n=1;ng=257", source)
        self.assertIn("projectors=4", source)


if __name__ == "__main__":
    unittest.main()
