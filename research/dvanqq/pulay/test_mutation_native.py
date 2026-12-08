"""Mutation classification must not accept an unrelated failure."""
import unittest

from mutation_native import mutate, oracle_rejects, replace_once


class MutationTests(unittest.TestCase):
    def test_exact_anchor(self):
        self.assertEqual(replace_once("abc", "b", "x"), "axc")
        for text in ("ac", "abbc"):
            with self.assertRaises(ValueError):
                replace_once(text, "b", "x")

    def test_only_factored_kernel(self):
        fragment = "+phase*(result(:,lane)+"
        text = fragment + "\nsubroutine factored()\n" + fragment + "\nend subroutine\n" + fragment
        result = mutate(text, "phase")
        self.assertTrue(result.startswith(fragment))
        self.assertTrue(result.endswith(fragment))
        self.assertEqual(result.count(fragment), 2)

    def test_fp128_oracle(self):
        log = "FP128 case=1 variant=6 scaled_error= 2.0E-10"
        self.assertTrue(oracle_rejects("phase", 6, log))
        self.assertFalse(oracle_rejects("phase", 1, log))
        self.assertFalse(oracle_rejects("phase", 6, log.replace("variant=6", "variant=5")))
        self.assertFalse(oracle_rejects("phase", 6, log.replace("E-10", "E-14")))
        self.assertFalse(oracle_rejects("phase", 6, log.replace("2.0E-10", "NaN")))
        self.assertFalse(oracle_rejects("phase", 6, log.replace("2.0E-10", "Inf")))

    def test_paw_oracle(self):
        self.assertTrue(oracle_rejects("paw", 1, " FAIL 1 6 0.0 0.5"))
        self.assertFalse(oracle_rejects("paw", 1, " FAIL 1 5 0.0 0.5"))
        self.assertFalse(oracle_rejects("paw", 124, " FAIL 1 6 0.0 0.5"))
        self.assertFalse(oracle_rejects("paw", 1, "compiler error"))


if __name__ == "__main__":
    unittest.main()
