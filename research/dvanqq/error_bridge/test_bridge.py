"""Small deterministic boundary and evidence contract checks."""

import math
import struct
import unittest

from analyze import parse_sample, screen
from capture import instrument


def line(vals):
    return "QE_PULAY_SAMPLE 0 1 1 1 1 " + " ".join(
        struct.pack(">d", x).hex() for x in vals
    )


class BridgeTests(unittest.TestCase):
    def test_exact_operands_and_native_output(self):
        # a=1, b=2, c=3, z=4, s=5; right=51.
        vals = [1.0, 0.0, 2.0, 0.0, 3.0, 0.0, 4.0, 0.0, 5.0, 0.0, 51.0, 0.0]
        meta, q, actual = parse_sample(line(vals))
        self.assertEqual(meta, (0, 1, 1, 1, 1))
        self.assertEqual(q[0], 1)
        self.assertEqual(actual, (51, 0))
        result = screen(q, actual)
        self.assertEqual(result["native_model_difference"], 0)
        self.assertEqual(result["model_difference"], 0)
        self.assertLessEqual(result["signed_bound"], result["independent_bound"])

    def test_bad_evidence(self):
        for value in (
            line([0.0] * 11),
            line([math.inf] + [0.0] * 11),
            line([0.0] * 12) + " extra",
        ):
            with self.assertRaises(ValueError):
                parse_sample(value)

    def test_native_mismatch_not_mislabeled(self):
        _, q, actual = parse_sample(
            line([1.0, 0.0, 2.0, 0.0, 3.0, 0.0, 4.0, 0.0, 5.0, 0.0, 52.0, 0.0])
        )
        result = screen(q, actual)
        self.assertEqual(result["native_model_difference"], 1)
        self.assertEqual(result["model_difference"], 0)

    def test_missing_source_anchor_rejected(self):
        with self.assertRaises(ValueError):
            instrument("not the expected source")


if __name__ == "__main__":
    unittest.main()
