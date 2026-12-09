"""Contract checks for the independent tensor reference."""
import unittest

from quad_native import augment


class QuadContract(unittest.TestCase):
    def test_missing_driver_anchor(self):
        with self.assertRaises(ValueError):
            augment("not a fixture")

    def test_reference_outside_timing(self):
        from upstream_native import adapt_driver
        src = augment(adapt_driver())
        self.assertLess(src.index("tnew=min("), src.index("call quad_check"))
        self.assertLess(src.index("call quad_check"), src.index("call release()"))
        self.assertIn("complex(qp)", src)
        self.assertIn("QUAD_ORACLE PASS", src)
        self.assertNotIn("call zgemm", src.lower())
        for name in ("int1(", "int2(", "int4(", "int5("):
            self.assertIn(name, src)


if __name__ == "__main__":
    unittest.main()
