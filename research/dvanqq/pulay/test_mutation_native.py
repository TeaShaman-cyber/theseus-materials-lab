"""Mutation classification must not accept an unrelated failure."""
import io
import subprocess
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path
from unittest.mock import patch

from mutation_native import main, mutate, oracle_rejects, replace_once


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

    def test_malformed_numeric_evidence_is_not_a_kill(self):
        self.assertFalse(oracle_rejects("phase", 6, "FP128 case=1 variant=6 scaled_error= broken"))

    def test_paw_oracle(self):
        self.assertTrue(oracle_rejects("paw", 1, " FAIL 1 6 0.0 0.5"))
        self.assertFalse(oracle_rejects("paw", 1, " FAIL 1 5 0.0 0.5"))
        self.assertFalse(oracle_rejects("paw", 124, " FAIL 1 6 0.0 0.5"))
        self.assertFalse(oracle_rejects("paw", 1, "compiler error"))


class CampaignTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.source = self.root / "harness.f90"
        self.output = self.root / "results"
        self.source.write_text(
            "do c=1,8\nsubroutine factored()\n+phase*(result(:,lane)+\n"
            "+alpha(:,ipert)*result(:,nlane+is)\n"
            "if(okpaw) becsumort(ig,na,is,mode)=zsum\nend subroutine\n"
        )

    def execute(self, outcomes, compile_error=False):
        calls = []

        def run(argv, **kwargs):
            calls.append(argv)
            if argv[0] == "gfortran":
                self.assertTrue(kwargs["check"])
                if compile_error:
                    raise subprocess.CalledProcessError(1, argv)
                return subprocess.CompletedProcess(argv, 0)
            code, log = next(outcomes)
            return subprocess.CompletedProcess(argv, code, stdout=log, stderr="")

        with (patch("sys.argv", ["mutation_native", str(self.source), str(self.output)]),
              patch("mutation_native.subprocess.run", side_effect=run),
              redirect_stdout(io.StringIO()) as out):
            main()
        return calls, out.getvalue()

    def test_campaign_records_all_three_kills(self):
        outcomes = iter([(0, "ALL PULAY CASES PASS"),
                         (6, "FP128 case=1 variant=6 scaled_error= 2.0E-10"),
                         (6, "FP128 case=1 variant=6 scaled_error= 2.0E-10"),
                         (1, " FAIL 1 6 0.0 0.5")])
        calls, log = self.execute(outcomes)
        self.assertEqual(len(calls), 8)
        self.assertIn("PULAY MUTATION PASS 3/3", log)
        self.assertIn("ALL PULAY CASES PASS", (self.output / "baseline.log").read_text())
        self.assertTrue((self.output / "paw.log").is_file())
        self.assertNotEqual((self.output / "phase.f90").read_text(),
                            (self.output / "baseline.f90").read_text())

    def test_baseline_failure_stops_campaign(self):
        with self.assertRaisesRegex(RuntimeError, "baseline did not pass"):
            self.execute(iter([(1, "failure")]))
        self.assertFalse((self.output / "phase.f90").exists())

    def test_survivor_fails_campaign(self):
        with self.assertRaisesRegex(RuntimeError, "not rejected.*phase"):
            self.execute(iter([(0, "ALL PULAY CASES PASS"), (0, "ALL PULAY CASES PASS")]))
        self.assertFalse((self.output / "sign.f90").exists())

    def test_compiler_failure_is_not_a_kill(self):
        with self.assertRaises(subprocess.CalledProcessError):
            self.execute(iter([]), compile_error=True)
        self.assertFalse((self.output / "baseline.log").exists())


if __name__ == "__main__":
    unittest.main()
