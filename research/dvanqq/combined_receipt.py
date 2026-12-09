"""Compare complete four-patch YAG workloads using the existing physical comparator."""
import json
import math
import sys
from pathlib import Path

from compare_physical import compare
from yag_compare import read_result


def check_arm(result, trace):
    eps = result["epsilon"]
    elapsed = trace["elapsed_s"]
    if (result["exit"] != 0 or not result["job_done"] or len(eps) != 9
            or not all(math.isfinite(x) for x in eps)
            or trace["exit"] != 0 or trace["remaining_ranks"] != []
            or not math.isfinite(elapsed) or elapsed <= 0):
        raise ValueError("incomplete or invalid matched workload")
    return {**result, "elapsed_s": elapsed}


def pair(a, b):
    delta = compare(a["epsilon"], b["epsilon"], 1e-7, 1e-8)
    return {"original": a, "candidate": b, "max_epsilon_delta": delta,
            "elapsed_ratio": a["elapsed_s"]/b["elapsed_s"],
            "scope": "pristine official QE versus all four submitted patches; complete matched YAG DFPT"}


def read_arm(directory, label):
    trace = json.loads((directory / f"trace-{label}/summary.json").read_text())
    return check_arm(read_result(directory, label), trace)


if __name__ == "__main__":
    root = Path(sys.argv[1])
    if len(sys.argv) == 3:
        print(json.dumps(read_arm(root, sys.argv[2]), indent=2))
    else:
        print(json.dumps(pair(read_arm(root, "original"), read_arm(root, "candidate")), indent=2))
