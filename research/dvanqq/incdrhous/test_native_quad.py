"""Contract checks for the native independent-oracle fixture generator."""
import unittest

from make_patch import NEW, OLD
from native_quad import generate


class NativeQuadTests(unittest.TestCase):
    def test_exact_contractions_preserved(self):
        source = generate()
        self.assertEqual(source.count(OLD), 1)
        self.assertEqual(source.count(NEW), 1)
        self.assertIn("cmplx(evq(ii,jj),kind=qp)*cmplx(ps1(kk,jj),kind=qp)", source)
        self.assertIn("QUAD_ORACLE PASS", source)
        self.assertIn("case(6)", source)

    def test_reference_outside_timing(self):
        source = generate()
        self.assertLess(source.index("t1=min("), source.index("quad_sum=(0._qp,0._qp)"))
        self.assertLess(source.index("enddo\n write(*,'(A,I0,A,I0"), source.index("quad_sum=(0._qp,0._qp)"))


if __name__ == "__main__":
    unittest.main()
