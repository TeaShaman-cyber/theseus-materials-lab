"""Reject incomplete runs; compare actual dielectric tensor and report timing."""
import json
import re
import sys
from pathlib import Path

from compare_physical import compare, values


def read_result(directory, label):
    log = (directory / f"yag-{label}.log").read_text()
    exit_code = int((directory / f"yag-{label}-exit.txt").read_text())
    matches = re.findall(r"dvanqq\s*:\s*([^\n]+)", log)
    blocks = re.findall(
        r"Dielectric constant in cartesian axis\s*\n\s*"
        r"\(([^\n]+)\)\s*\n\s*\(([^\n]+)\)\s*\n\s*\(([^\n]+)\)",
        log,
    )
    epsilon = [v for row in blocks[-1] for v in values(row)] if blocks else []
    return {
        "exit": exit_code,
        "job_done": "JOB DONE." in log,
        "epsilon": epsilon,
        "dvanqq_timing": matches[-1] if matches else None,
    }


def main():
    directory = Path(sys.argv[1])
    results = {label: read_result(directory, label) for label in ("original", "candidate")}
    print(json.dumps(results, indent=2))
    (directory / "yag-results.json").write_text(json.dumps(results, indent=2))
    for label, item in results.items():
        if item["exit"] != 0 or not item["job_done"] or len(item["epsilon"]) != 9:
            raise ValueError(f"{label} incomplete; no equivalence claim")
    err = compare(results["original"]["epsilon"], results["candidate"]["epsilon"], 1e-7, 1e-8)
    print(f"PASS YAG dielectric: max_delta={err:.9g}")


if __name__ == "__main__":
    main()
