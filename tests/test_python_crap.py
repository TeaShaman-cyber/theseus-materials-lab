"""Contracts for the Python CRAP evidence adapter (not proof acceptance)."""
import importlib.util
from pathlib import Path
import unittest

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location("python_crap", ROOT / "tools/research/python_crap.py")
MOD = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MOD)

class PythonCrapTests(unittest.TestCase):
    SOURCE = "def f(x):\n    if x:\n        return 1\n    return 0\n"

    def test_branch_preferred(self):
        region = {"f": {"start_line": 1, "summary": {
            "num_branches": 2, "covered_branches": 1,
            "num_statements": 3, "covered_lines": 3}}}
        row, = MOD.function_rows("example.py", self.SOURCE, region)
        self.assertEqual((row["coverage_basis"], row["covered"], row["total"], row["crap"]),
                         ("branch", 1, 2, 2.5))

    def test_line_fallback_and_unknown(self):
        region = {"f": {"start_line": 1, "summary": {
            "num_branches": 0, "covered_branches": 0,
            "num_statements": 3, "covered_lines": 0}}}
        row, = MOD.function_rows("example.py", self.SOURCE, region)
        self.assertEqual((row["coverage_basis"], row["crap"]), ("line", 6))
        for regions in ({}, {"wrong": region["f"]}, {"f": region["f"], "g": region["f"]}):
            row, = MOD.function_rows("example.py", self.SOURCE, regions)
            self.assertIsNone(row["crap"])
            self.assertEqual(row["status"], "UNKNOWN")

    def test_invalid_branch_is_not_hidden_by_line_fallback(self):
        region = {"f": {"start_line": 1, "summary": {
            "num_branches": 2, "covered_branches": 3,
            "num_statements": 3, "covered_lines": 3}}}
        row, = MOD.function_rows("example.py", self.SOURCE, region)
        self.assertIsNone(row["crap"])

    def test_method_and_closure_count(self):
        rows = MOD.function_rows("example.py", "class C:\n    def m(self):\n        def inner():\n            return 1\n        return inner()\n", {})
        self.assertEqual(sorted(row["line"] for row in rows), [2, 3])

    def test_exact_repository_inventory_and_dirty_state(self):
        import contextlib
        import hashlib
        import io
        import json
        import subprocess
        import tempfile
        from unittest.mock import patch

        with tempfile.TemporaryDirectory() as directory:
            with contextlib.chdir(directory):
                def git(*args):
                    subprocess.run(["git", *args], check=True, capture_output=True)
                git("init", "-q")
                p = Path("example.py")
                p.write_text(self.SOURCE)
                git("add", "example.py")
                git("-c", "user.name=QA", "-c", "user.email=qa@example.invalid",
                    "commit", "-qm", "fixture")
                def report():
                    stdout = io.StringIO()
                    with patch("sys.stdin", io.StringIO(json.dumps({"files": {}}))), contextlib.redirect_stdout(stdout):
                        MOD.main()
                    return json.loads(stdout.getvalue())
                result = report()
                self.assertTrue(result["tracked_clean"])
                self.assertEqual(result["summary"]["unknown"], 1)
                self.assertEqual(result["inventory"][0]["sha256"],
                                 hashlib.sha256(p.read_bytes()).hexdigest())
                p.write_text(self.SOURCE + "\n")
                result = report()
                self.assertFalse(result["tracked_clean"])
                self.assertEqual(result["inventory"][0]["sha256"],
                                 hashlib.sha256(p.read_bytes()).hexdigest())
