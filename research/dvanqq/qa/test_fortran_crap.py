"""Small regression fixtures for source-bound Fortran coverage."""
import unittest

from fortran_crap import score


class ScoreTests(unittest.TestCase):
    def test_partial(self):
        self.assertEqual(score(4, [1, 0]), (0.5, 6.0))

    def test_no_evidence(self):
        self.assertEqual(score(4, []), (None, None))

    def test_invalid(self):
        with self.assertRaises(ValueError):
            score(3, [-1])


if __name__ == "__main__":
    unittest.main()
