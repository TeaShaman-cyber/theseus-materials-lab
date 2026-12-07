"""Advisory CCN + compiler branch coverage, for one actual QE procedure."""
import gzip
import hashlib
import json
import sys
from importlib.metadata import version
from pathlib import Path


def score(cc, counts):
    if cc < 1 or any(n < 0 for n in counts):
        raise ValueError("invalid complexity or counts")
    if not counts:
        return None, None
    cov = sum(n > 0 for n in counts) / len(counts)
    return cov, cc + cc**2 * (1-cov)**3


def main():
    import lizard

    source, report = map(Path, sys.argv[1:3])
    raw = source.read_bytes()
    obj = lizard.analyze_file.analyze_source_code(source.name, raw.decode())
    funcs = [f for f in obj.function_list if f.name.lower() == "incdrhous"]
    if len(funcs) != 1:
        raise ValueError(f"unmatched source procedure: {[f.name for f in obj.function_list]}")
    f = funcs[0]
    with gzip.open(report, "rt") as stream:
        data = json.load(stream)
    files = [x for x in data["files"] if x["file"].endswith("/PHonon/PH/incdrhous.f90")]
    if len(files) != 1:
        raise ValueError("unmatched gcov source")
    g = files[0]
    if Path(g["file"]).name != source.name:
        raise ValueError("source basename mismatch")
    matches = [x for x in g["functions"] if x["name"].lower().rstrip("_") == "incdrhous"]
    if len(matches) != 1:
        raise ValueError("unmatched gcov procedure")
    fn = matches[0]
    if not f.start_line <= fn["start_line"] <= f.end_line or fn["end_line"] > f.end_line+1:
        raise ValueError("procedure boundaries disagree")
    lines = [x for x in g["lines"] if x.get("function_name") == fn["name"]]
    counts = [b["count"] for x in lines for b in x["branches"] if not b.get("throw", False)]
    cov, crap = score(f.cyclomatic_complexity, counts)
    print(json.dumps({
        "scope": "full incdrhous procedure; advisory source CCN / compiler branch coverage",
        "source_sha256": hashlib.sha256(raw).hexdigest(),
        "gcov_sha256": hashlib.sha256(report.read_bytes()).hexdigest(),
        "gcc": data["gcc_version"], "lizard": version("lizard"),
        "procedure": fn["name"], "execution_count": fn["execution_count"],
        "complexity": f.cyclomatic_complexity,
        "branches_covered": sum(n > 0 for n in counts), "branches_total": len(counts),
        "coverage": cov, "crap": crap,
    }, indent=2))
    if not fn["execution_count"] or crap is None:
        raise ValueError("no executed procedure/branch evidence")


if __name__ == "__main__":
    main()
