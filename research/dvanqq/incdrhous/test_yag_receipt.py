"""Reject incomplete or misleading timer evidence."""
import unittest

from yag_receipt import timer


class TimerTests(unittest.TestCase):
    def test_seconds(self):
        self.assertEqual(timer(" incdrhous : 2.00s CPU 3.25s WALL ( 4 calls)"),
                         {"wall_seconds": 3.25, "calls": 4})

    def test_minutes_hours(self):
        self.assertEqual(timer(" incdrhous : 1m2.00s CPU 1h 2m 3.25s WALL ( 4 calls)"),
                         {"wall_seconds": 3723.25, "calls": 4})

    def test_reject(self):
        for log in ("", "incdrhous : 1s CPU 0s WALL ( 1 calls)",
                    "incdrhous : 1s CPU 2s WALL ( 0 calls)",
                    "incdrhous : 1s CPU nan WALL ( 4 calls)",
                    ("incdrhous : 1s CPU 2s WALL ( 4 calls)\n"*2)):
            with self.assertRaises(ValueError):
                timer(log)


if __name__ == "__main__":
    unittest.main()
