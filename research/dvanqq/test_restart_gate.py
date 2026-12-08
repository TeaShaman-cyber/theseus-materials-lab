"""QE recovery must be a native checkpoint, not a JOB DONE banner."""
import tempfile
import unittest
from pathlib import Path

from restart_gate import complete, inspect_restart, verify_resume


class RestartTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.status = self.root / "out/_ph0/aiida.phsave/status_run.xml"
        self.status.parent.mkdir(parents=True)
        self.status.write_text("<STATUS_PH><RECOVER_CODE>-20</RECOVER_CODE></STATUS_PH>")
        self.recover = self.status.parent.parent / "aiida.recover1"
        self.recover.write_bytes(b"checkpoint")
        self.log = "iter #   1 total cpu time\nMaximum CPU time exceeded\nJOB DONE.\n"

    def test_native_checkpoint(self):
        result = inspect_restart(self.root, self.log, 1)
        self.assertEqual(result["last_iteration"], 1)
        self.assertEqual(result["recover_code"], -20)

    def test_resume_progress(self):
        self.assertEqual(verify_resume("Restart in Electric Field calculation\niter # 2", 1), [2])
        for log in ("iter # 2", "Restart in Electric Field calculation\niter # 1"):
            with self.assertRaises(ValueError):
                verify_resume(log, 1)

    def test_nonfinite_result_rejected(self):
        self.assertFalse(complete({"exit": 0, "job_done": True, "epsilon": [float("nan")]*9}))

    def test_outer_kill_rejected(self):
        with self.assertRaises(ValueError):
            inspect_restart(self.root, self.log, 124)

    def test_missing_state_rejected(self):
        self.recover.unlink()
        with self.assertRaises(ValueError):
            inspect_restart(self.root, self.log, 1)

    def test_initialization_checkpoint_rejected(self):
        self.status.write_text("<STATUS_PH><RECOVER_CODE>-40</RECOVER_CODE></STATUS_PH>")
        with self.assertRaises(ValueError):
            inspect_restart(self.root, self.log, 1)


if __name__ == "__main__":
    unittest.main()
