"""Compare explicit scalar model and observed native update, without conflating them."""

import json
import math
import struct
import sys
from fractions import Fraction as Q
from pathlib import Path

from pilot14 import cert, evalg, forward


def parse_sample(line):
    parts = line.split()
    if len(parts) != 18 or parts[0] != "QE_PULAY_SAMPLE":
        raise ValueError("invalid sample shape")
    meta = tuple(map(int, parts[1:6]))
    values = []
    for field in parts[6:]:
        if len(field) != 16:
            raise ValueError("invalid binary64 word")
        value = struct.unpack(">d", bytes.fromhex(field))[0]
        if not math.isfinite(value):
            raise ValueError("nonfinite sample")
        values.append(Q(value))
    return meta, values[:10], tuple(values[10:])


def screen(q, native):
    state = forward([(x, Q(0)) for x in q])
    if state is None:
        raise ValueError("model range guard rejected")
    ideal = evalg(q, False)
    rounded = evalg(q, True)
    if ideal[30:32] != ideal[40:42]:
        raise ValueError("exact rewrite differs")
    left = tuple(map(Q, rounded[30:32]))
    right = tuple(map(Q, rounded[40:42]))
    b, c = [sum(x) for x in zip(cert(state, 30, 40), cert(state, 31, 41), strict=True)]
    diff = sum(abs(x - y) for x, y in zip(left, right, strict=True))
    if not diff <= b <= c:
        raise ValueError("scalar model violates donor bound")
    return {
        "signed_bound": b,
        "independent_bound": c,
        "model_difference": diff,
        "native_model_difference": sum(
            abs(x - y) for x, y in zip(native, right, strict=True)
        ),
        "native_ideal_error": sum(
            abs(x - y) for x, y in zip(native, ideal[40:42], strict=True)
        ),
    }


def main():
    report = {}
    for arg in sys.argv[1:]:
        path = Path(arg)
        lines = [
            line.strip()
            for line in path.read_text().splitlines()
            if line.lstrip().startswith("QE_PULAY_SAMPLE")
        ]
        if len(lines) > 48:
            raise ValueError("sample cap exceeded")
        rows = [screen(q, native) for _, q, native in map(parse_sample, lines)]
        report[path.name] = {
            "samples": len(rows),
            "model_nonzero_differences": sum(r["model_difference"] > 0 for r in rows),
            "native_model_mismatches": sum(
                r["native_model_difference"] > 0 for r in rows
            ),
            "strict_bound_improvements": sum(
                r["signed_bound"] < r["independent_bound"] for r in rows
            ),
            "max_signed_to_independent": max(
                (
                    float(r["signed_bound"] / r["independent_bound"])
                    for r in rows
                    if r["independent_bound"]
                ),
                default=None,
            ),
            "max_native_model_difference": max(
                (float(r["native_model_difference"]) for r in rows), default=None
            ),
            "max_native_ideal_error": max(
                (float(r["native_ideal_error"]) for r in rows), default=None
            ),
        }
    if not sum(x["samples"] for x in report.values()):
        raise ValueError("no prepared boundary samples")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
