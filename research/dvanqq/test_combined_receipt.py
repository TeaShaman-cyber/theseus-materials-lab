"""Completed paired physical workloads, not estimates from stage ratios."""
import unittest

from combined_receipt import check_arm, pair


class CombinedReceiptTests(unittest.TestCase):
    def setUp(self):
        self.result = {"exit": 0, "job_done": True,
                       "epsilon": [3.6, 0, 0, 0, 3.6, 0, 0, 0, 3.6]}
        self.trace = {"exit": 0, "remaining_ranks": [], "elapsed_s": 100}

    def test_pair(self):
        a = check_arm(self.result, self.trace)
        b = check_arm(self.result, {**self.trace, "elapsed_s": 40})
        self.assertEqual(pair(a, b)["elapsed_ratio"], 2.5)

    def test_incomplete(self):
        for result in ({**self.result, "exit": 124},
                       {**self.result, "job_done": False},
                       {**self.result, "epsilon": [1]},
                       {**self.result, "epsilon": [float("nan")]*9}):
            with self.assertRaises(ValueError):
                check_arm(result, self.trace)

    def test_trace_failure(self):
        for trace in ({**self.trace, "remaining_ranks": [1]},
                      {**self.trace, "exit": 1},
                      {**self.trace, "elapsed_s": 0},
                      {**self.trace, "elapsed_s": float("inf")}):
            with self.assertRaises(ValueError):
                check_arm(self.result, trace)

    def test_physical_difference(self):
        a = check_arm(self.result, self.trace)
        b = check_arm({**self.result, "epsilon": [1]*9}, self.trace)
        with self.assertRaises(ValueError):
            pair(a, b)


if __name__ == "__main__":
    unittest.main()
