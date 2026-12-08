"""Advisory CCN + compiler branch coverage for an explicitly selected QE procedure."""
import gzip
import hashlib
import json
import re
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


def source_record(files, relative_path):
    matches = [x for x in files if x["file"] == relative_path or
               x["file"].endswith("/"+relative_path)]
    if len(matches) != 1:
        raise ValueError("unmatched gcov source")
    return matches[0]


def procedure_record(functions, procedure):
    def canonical(name):
        return re.sub(r"\.\d+$", "", name.lower().split("_mod_")[-1].rstrip("_"))

    matches = [x for x in functions if canonical(x["name"]) == procedure.lower()]
    if len(matches) != 1:
        raise ValueError("unmatched gcov procedure")
    return matches[0]


def measure(functions, data, relative_path, procedure):
    funcs = [f for f in functions if f.name.lower().rsplit("::", 1)[-1].rsplit(".", 1)[-1] == procedure.lower()]
    if len(funcs) != 1:
        raise ValueError(f"unmatched source procedure: {[f.name for f in functions]}")
    f = funcs[0]
    g = source_record(data["files"], relative_path)
    fn = procedure_record(g["functions"], procedure)
    if not f.start_line <= fn["start_line"] <= f.end_line or fn["end_line"] > f.end_line+1:
        raise ValueError("procedure boundaries disagree")
    lines = [x for x in g["lines"] if x.get("function_name") == fn["name"]]
    counts = [b["count"] for x in lines for b in x["branches"] if not b.get("throw", False)]
    cov, crap = score(f.cyclomatic_complexity, counts)
    if not fn["execution_count"] or crap is None:
        raise ValueError("no executed procedure/branch evidence")
    return {
        "procedure": fn["name"], "execution_count": fn["execution_count"],
        "complexity": f.cyclomatic_complexity,
        "branches_covered": sum(n > 0 for n in counts), "branches_total": len(counts),
        "coverage": cov, "crap": crap,
    }


def main():
    import lizard

    source, report = map(Path, sys.argv[1:3])
    relative_path = sys.argv[3] if len(sys.argv) > 3 else "PHonon/PH/incdrhous.f90"
    procedure = sys.argv[4] if len(sys.argv) > 4 else "incdrhous"
    if Path(relative_path).name != source.name:
        raise ValueError("source basename mismatch")
    raw = source.read_bytes()
    obj = lizard.analyze_file.analyze_source_code(source.name, raw.decode())
    with gzip.open(report, "rt") as stream:
        data = json.load(stream)
    result = measure(obj.function_list, data, relative_path, procedure)
    print(json.dumps({
        "scope": "selected full procedure; advisory source CCN / compiler branch coverage",
        "source_path": relative_path,
        "source_sha256": hashlib.sha256(raw).hexdigest(),
        "gcov_sha256": hashlib.sha256(report.read_bytes()).hexdigest(),
        "gcc": data["gcc_version"], "lizard": version("lizard"),
        **result,
    }, indent=2))


if __name__ == "__main__":
    main()
