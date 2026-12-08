"""Require a completed physical comparison and a real incdrhous timing pair."""
import json
import re
import sys
from pathlib import Path

from compare_physical import compare
from yag_compare import read_result


def timer(log):
    matches = re.findall(r"(?m)^\s*incdrhous\s*:\s*.*?CPU\s+(.+?)\s+WALL\s+\(\s*(\d+)\s+calls?\)", log)
    if len(matches) != 1:
        raise ValueError("missing or ambiguous incdrhous timer")
    duration, count = matches[0]
    parts = re.fullmatch(r"\s*(?:(\d+)h\s*)?(?:(\d+)m\s*)?(\d+(?:\.\d+)?)s\s*", duration)
    if parts is None or int(count) <= 0:
        raise ValueError("invalid incdrhous timer")
    h, m, sec = parts.groups()
    seconds = 3600*int(h or 0)+60*int(m or 0)+float(sec)
    if seconds <= 0:
        raise ValueError("unresolved timer")
    return {"wall_seconds": seconds, "calls": int(count)}


def main():
    directory = Path(sys.argv[1])
    rows = {}
    for label in ("original", "candidate"):
        result = read_result(directory, label)
        if result["exit"] != 0 or not result["job_done"] or len(result["epsilon"]) != 9:
            raise ValueError("incomplete YAG result")
        rows[label] = {**result, **timer((directory/f"yag-{label}.log").read_text())}
    a, b = rows["original"], rows["candidate"]
    if a["calls"] != b["calls"]:
        raise ValueError("unmatched incdrhous call counts")
    rows["max_epsilon_delta"] = compare(a["epsilon"], b["epsilon"], 1e-7, 1e-8)
    rows["incdrhous_wall_ratio"] = a["wall_seconds"]/b["wall_seconds"]
    rows["scope"] = "matched common dvanqq + atom-cache Pulay background, incdrhous only delta"
    print(json.dumps(rows, indent=2))


if __name__ == "__main__":
    main()
