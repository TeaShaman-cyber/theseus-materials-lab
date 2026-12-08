"""Contract tests for the intentionally partial stage benchmark."""
import json
import tempfile
import unittest
from pathlib import Path

from yag_stage import MARKER, instrument, receipt, timer


class StageTests(unittest.TestCase):
    def test_instrument(self):
        old = "  USE io_global,            ONLY : stdout\n  CALL dvanqq()\n  CALL drho()\n"
        new = instrument(old)
        self.assertIn("USE mp_global, ONLY : mp_global_end", new)
        self.assertLess(new.index("CALL dvanqq()"), new.index("CALL print_clock"))
        self.assertLess(new.index(MARKER), new.index("CALL mp_global_end()"))
        self.assertLess(new.index("  STOP\n"), new.index("CALL drho()"))
        with self.assertRaises(ValueError):
            instrument(old.replace("CALL dvanqq()", "CALL other()"))
        with self.assertRaises(ValueError):
            instrument(old + old)

    def test_timer(self):
        self.assertEqual(timer(" dvanqq : 12.30s CPU  2m 3.40s WALL ( 1 calls)\n"), 123.4)
        for text in ("", "dvanqq : 1s CPU 0s WALL (1 calls)",
                     "dvanqq : 1s CPU 1s WALL (2 calls)",
                     "dvanqq : 1s CPU 1s WALL (1 calls)\ndvanqq : 1s CPU 1s WALL (1 calls)"):
            with self.assertRaises(ValueError):
                timer(text)

    def test_stage_receipt(self):
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            (d / "yag-original.log").write_text(
                "dvanqq : 2s CPU 3s WALL (1 calls)\n" + MARKER + "\n")
            (d / "yag-original-exit.txt").write_text("0\n")
            trace = d / "trace-original"
            trace.mkdir()
            (trace / "summary.json").write_text(json.dumps({"exit": 0, "remaining_ranks": []}))
            self.assertEqual(receipt(d, "original")["wall_seconds"], 3)
            (trace / "summary.json").write_text(json.dumps({"exit": 0, "remaining_ranks": [1]}))
            with self.assertRaises(ValueError):
                receipt(d, "original")
            (trace / "summary.json").write_text(json.dumps({"exit": 0, "remaining_ranks": []}))
            (d / "yag-original.log").write_text("dvanqq : 2s CPU 3s WALL (1 calls)\n")
            with self.assertRaises(ValueError):
                receipt(d, "original")


if __name__ == "__main__":
    unittest.main()
