"""Preserve upstream physics inputs while isolating each run's scratch."""
import unittest

from spinor_deck import localize


class SpinorDeckTests(unittest.TestCase):
    def test_exact_upstream_paths(self):
        for suffix in ("", "/"):
            old = "lspinorb=.true.,\n outdir='../../tempdir"+suffix+"',\nnoncolin=.true."
            self.assertEqual(localize(old), old.replace("../../tempdir"+suffix, "./scratch/"))

    def test_missing_or_ambiguous_path(self):
        for old in ("outdir='elsewhere'", "outdir='../../tempdir' outdir='../../tempdir/'"):
            with self.assertRaises(ValueError):
                localize(old)


if __name__ == "__main__":
    unittest.main()
