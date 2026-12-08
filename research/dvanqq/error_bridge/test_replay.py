"""Refinement controls on the archived real QE boundary."""

import unittest
from fractions import Fraction as Q

from pilot18 import eval_case
from replay import refine, samples


class ReplayTests(unittest.TestCase):
    def test_exact_input_and_boundary_crossing(self):
        u = Q(1, 2**53)
        q, z = 1 - 5 * u / 4, u / 16
        fixed, dynamic, b, d, targets, selected, total = eval_case(
            {2: ("add", 0, 1), 3: ("add", 2, 1)},
            [(q, Q(0)), (z, Q(0))],
            [(3, 1)],
        )
        self.assertLess(d, b)
        self.assertGreater(targets, 0)
        self.assertLessEqual(selected, total)
        self.assertTrue(all(x <= y for x, y in zip(dynamic, fixed, strict=True)))
        self.assertEqual(Q(float(z)), z)

    def test_archive_and_refinement(self):
        for label, rows in samples().items():
            self.assertEqual(len(rows), {"c": 36, "nipaw": 18}[label])
            for _, q, actual in rows:
                result = refine(q, actual)
                self.assertLessEqual(result["observed"], result["dynamic"])
                self.assertLessEqual(result["dynamic"], result["fixed"])
                self.assertLessEqual(result["fixed"], result["original"])


if __name__ == "__main__":
    unittest.main()
