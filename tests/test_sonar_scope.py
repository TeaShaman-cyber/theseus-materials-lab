"""Coverage import preflight: exact source identity and matching report inventories."""
import copy
import importlib.util
from pathlib import Path
import unittest

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location("sonar_scope", ROOT / "tools/research/sonar_scope.py")
MOD = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MOD)


class SonarScopeTests(unittest.TestCase):
    def setUp(self):
        self.commit = "a" * 40
        self.tree = "b" * 40
        self.inventory = {"tools/a.py": "c" * 64, "tools/b.py": "d" * 64,
                          "tools/research/wolfram-witness": "e" * 64}
        self.report = {"head": self.commit, "head_tree": self.tree, "tracked_clean": True,
                       "inventory": [{"path": p, "sha256": h, "coverage_record": p != "tools/b.py"}
                                     for p, h in self.inventory.items()]}
        entry = {"executed_lines": [1], "missing_lines": [2],
                 "executed_branches": [[1, -1]], "missing_branches": [[1, 2]]}
        self.coverage = {"files": {"tools/a.py": entry,
                                   "tools/research/wolfram-witness": copy.deepcopy(entry)}}
        self.xml = """<coverage><packages><package><classes>
<class filename="tools/a.py"><lines><line number="1" hits="1" branch="true" condition-coverage="50% (1/2)"/><line number="2" hits="0"/></lines></class>
<class filename="tools/research/wolfram-witness"><lines><line number="1" hits="1" branch="true" condition-coverage="50% (1/2)"/><line number="2" hits="0"/></lines></class>
</classes></package></packages></coverage>"""

    def validate(self, **kwargs):
        params = dict(report=self.report, coverage=self.coverage, xml=self.xml,
                      inventory=self.inventory, expected_sha=self.commit,
                      measured_tree=self.tree, scan_tree=self.tree, scan_clean=True)
        return MOD.validate_scope(**(params | kwargs))

    def test_exact_scope_separates_unmeasured_and_extensionless(self):
        result = self.validate()
        self.assertEqual(result["measured_python"], ["tools/a.py"])
        self.assertEqual(result["unmeasured_python"], ["tools/b.py"])
        self.assertEqual(result["extensionless_measured"], ["tools/research/wolfram-witness"])

    def test_rejects_mismatched_revision_or_tree_and_dirty_checkout(self):
        for changed in ({"expected_sha": "f" * 40}, {"measured_tree": "f" * 40},
                        {"scan_tree": "f" * 40}, {"scan_clean": False}):
            with self.subTest(changed=changed), self.assertRaises(ValueError):
                self.validate(**changed)
        self.report["tracked_clean"] = False
        with self.assertRaises(ValueError):
            self.validate()

    def test_rejects_changed_source_inventory_and_report_inventory(self):
        changed = dict(self.inventory, **{"tools/a.py": "f" * 64})
        with self.assertRaises(ValueError):
            self.validate(inventory=changed)
        self.report["inventory"].append(self.report["inventory"][0])
        with self.assertRaises(ValueError):
            self.validate()

    def test_rejects_coverage_mismatch(self):
        for xml in (self.xml.replace('filename="tools/a.py"', 'filename="other.py"'),
                    self.xml.replace('hits="0"', 'hits="1"', 1),
                    self.xml.replace('50% (1/2)', '100% (2/2)', 1),
                    self.xml.replace('<coverage>', '<coverage><sources><source>other</source></sources>'),
                    self.xml.replace('<coverage>', '<!DOCTYPE coverage><coverage>')):
            with self.subTest(xml=xml), self.assertRaises(ValueError):
                self.validate(xml=xml)
        self.report["inventory"][0]["coverage_record"] = False
        with self.assertRaises(ValueError):
            self.validate()

    def test_rejects_ambiguous_path(self):
        self.inventory["tools/a,b.py"] = "f" * 64
        self.report["inventory"].append({"path": "tools/a,b.py", "sha256": "f" * 64,
                                         "coverage_record": False})
        with self.assertRaises(ValueError):
            self.validate()

    def test_cli_binds_actual_git_checkout_and_report_hashes(self):
        import hashlib
        import json
        import subprocess
        import sys
        import tempfile

        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            def git(*args):
                return subprocess.check_output(["git", *args], cwd=root, text=True).strip()
            git("init", "-q")
            for path in self.inventory:
                p = root / path
                p.parent.mkdir(parents=True, exist_ok=True)
                p.write_text("x = 1\n")
            git("add", ".")
            git("-c", "user.name=QA", "-c", "user.email=qa@example.invalid",
                "commit", "-qm", "fixture")
            sha = git("rev-parse", "HEAD")
            report = dict(self.report, head=sha, head_tree=git("rev-parse", "HEAD^{tree}"))
            report["inventory"] = [
                dict(row, sha256=hashlib.sha256((root / row["path"]).read_bytes()).hexdigest())
                for row in self.report["inventory"]]
            bundle = dict(expected_sha=sha, report_json=json.dumps(report),
                          coverage_json=json.dumps(self.coverage), xml=self.xml)
            def run():
                return subprocess.run([sys.executable, str(ROOT / "tools/research/sonar_scope.py")],
                                      cwd=root, input=json.dumps(bundle), text=True, capture_output=True)
            result = run()
            self.assertEqual(result.returncode, 0, result.stderr)
            scope = json.loads(result.stdout)
            self.assertEqual(scope["scan_sha"], sha)
            self.assertEqual(scope["tree"], report["head_tree"])
            self.assertEqual(scope["coverage_xml_sha256"], hashlib.sha256(self.xml.encode()).hexdigest())
            self.assertEqual(scope["unmeasured_python"], ["tools/b.py"])
            (root / "tools/a.py").write_text("x = 2\n")
            self.assertNotEqual(run().returncode, 0)
