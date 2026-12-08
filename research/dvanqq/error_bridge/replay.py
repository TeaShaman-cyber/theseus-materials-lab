"""Offline screen of Pilot18 against exact archived binary64 operands."""

import hashlib
import json
from fractions import Fraction as Q
from pathlib import Path

from analyze import parse_sample, screen
from pilot14 import g
from pilot18 import eval_case, verify

DATA = Path(__file__).with_name("samples")


def samples():
    manifest = json.loads((DATA / "manifest.json").read_text())
    rows = {}
    for label, receipt in manifest["logs"].items():
        raw = (DATA / f"{label}.txt").read_bytes()
        if hashlib.sha256(raw).hexdigest() != receipt["sha256"]:
            raise ValueError("archive digest mismatch")
        rows[label] = [parse_sample(line) for line in raw.decode().splitlines()]
        if len(rows[label]) != receipt["samples"]:
            raise ValueError("sample count mismatch")
    return rows


def refine(q, actual):
    base = screen(q, actual)
    if base["native_model_difference"]:
        raise ValueError("native/model correspondence not observed")
    boxes = [(x, Q(0)) for x in q]
    bounds = []
    for roots in ([(30, 1), (40, -1)], [(31, 1), (41, -1)]):
        fixed, dynamic, b, d, targets, selected, total = eval_case(g, boxes, roots)
        verify(g, q, roots, d)
        if any(fixed[:10]) or any(dynamic[:10]):
            raise ValueError("exact binary64 input conversion should cost zero")
        bounds.append((b, d, targets, selected, total))
    b, d, targets, selected, total = [sum(v) for v in zip(*bounds, strict=True)]
    return {
        "original": base["signed_bound"],
        "fixed": b,
        "dynamic": d,
        "observed": base["model_difference"],
        "targets": targets,
        "selected": selected,
        "total": total,
    }


def summarize(rows):
    results = [refine(q, actual) for _, q, actual in rows]
    return {
        "samples": len(results),
        "fixed_strict": sum(x["fixed"] < x["original"] for x in results),
        "dynamic_strict": sum(x["dynamic"] < x["fixed"] for x in results),
        "max_fixed_original": max(
            float(x["fixed"] / x["original"]) for x in results if x["original"]
        ),
        "min_fixed_original": min(
            float(x["fixed"] / x["original"]) for x in results if x["original"]
        ),
        "max_observed_dynamic": max(
            (float(x["observed"] / x["dynamic"]) for x in results if x["dynamic"]),
            default=None,
        ),
        "root_target_count": sum(x["targets"] for x in results),
        "selected_operations": sum(x["selected"] for x in results),
        "full_operations": sum(x["total"] for x in results),
    }


if __name__ == "__main__":
    print(
        json.dumps(
            {label: summarize(rows) for label, rows in samples().items()}, indent=2
        )
    )
