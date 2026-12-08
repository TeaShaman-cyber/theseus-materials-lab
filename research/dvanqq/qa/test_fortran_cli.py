"""CLI receipt test using real Lizard and a small explicit gcov fixture."""
import gzip
import io
import json
import sys
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path
from unittest.mock import patch

from fortran_crap import main


class ReportCLI(unittest.TestCase):
    def test_receipt(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source = root / "sample.f90"
            source.write_text("subroutine sample(x)\ninteger :: x\nif (x > 0) then\nx=1\nendif\nend subroutine sample\n")
            report = root / "sample.json.gz"
            data = {"gcc_version": "fixture", "files": [{
                "file": "/build/LR_Modules/sample.f90",
                "functions": [{"name": "sample_", "start_line": 1, "end_line": 6, "execution_count": 1}],
                "lines": [{"line_number": 3, "count": 1, "function_name": "sample_", "branches": [{"count": 1}, {"count": 0}]}],
            }]}
            with gzip.open(report, "wt") as stream:
                json.dump(data, stream)
            args = ["fortran_crap", str(source), str(report), "LR_Modules/sample.f90", "sample"]
            with patch.object(sys, "argv", args), redirect_stdout(io.StringIO()) as out:
                main()
            result = json.loads(out.getvalue())
            self.assertEqual(result["coverage"], 0.5)
            self.assertEqual(result["crap_line"], result["complexity"])
            self.assertIsNone(result["crap1"])
            self.assertEqual(result["execution_count"], 1)
            self.assertEqual(result["gcc"], "fixture")
            self.assertEqual(result["lizard"], "1.24.3")
            with (patch.object(sys, "argv", [*args[:3], "LR_Modules/other.f90", "sample"]),
                  self.assertRaisesRegex(ValueError, "basename")):
                main()


if __name__ == "__main__":
    unittest.main()
