"""Contract checks for the direct upstream comparison."""
import tempfile
import unittest
from pathlib import Path

from upstream_native import adapt_driver, adapt_header, generate


class DirectFixtureTests(unittest.TestCase):
    def test_omega_argument(self):
        source = adapt_header()
        self.assertIn("qmod,cell_volume,q,ylm", source)
        self.assertIn("cell_volume/=omega", source)

    def test_generate_preserves_distinct_contractions(self):
        with tempfile.TemporaryDirectory() as tmp:
            old, new = (Path(tmp) / name for name in ("old.f90", "new.f90"))
            old.write_text("  fact1 = CMPLX(0,1)\n  call zgemv()\n  call mp_sum(int1)\n")
            new.write_text("  fact1 = CMPLX(0,1)\n  call zgemm()\n  call mp_sum(int1)\n")
            result = generate(old, new)
            self.assertEqual(result.count("subroutine original\n"), 1)
            self.assertEqual(result.count("subroutine candidate\n"), 1)
            self.assertIn("projector_group = 4", result)
            self.assertIn("call zgemv()", result)
            self.assertIn("call zgemm()", result)
            self.assertNotIn("call mp_sum(int1)", result)

    def test_direct_cases(self):
        source = adapt_driver()
        self.assertIn("do i=1,9", source)
        self.assertIn("nat_l=0", source)
        self.assertIn("ng=0", source)
        self.assertIn("n=1;ng=257", source)
        self.assertIn("projectors=4", source)


if __name__ == "__main__":
    unittest.main()
