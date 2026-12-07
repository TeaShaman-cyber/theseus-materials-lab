"""Structural and numerical regression for projector grouping."""
import unittest

from make_groups import transform


class Groups(unittest.TestCase):
    def test_missing_v1_source_rejected(self):
        with self.assertRaises(ValueError):
            transform("not QE", 4)

    def test_invalid_group_sizes_rejected(self):
        for size in (0, -1):
            with self.assertRaises(ValueError):
                transform("", size)


if __name__ == "__main__":
    unittest.main()
