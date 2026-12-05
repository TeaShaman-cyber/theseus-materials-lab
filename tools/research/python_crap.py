"""Advisory Python CRAP, adapted from the exporter Radon/coverage adapter.

Exact tracked paths and function start lines bind metrics; missing or
ambiguous coverage is UNKNOWN. Branch coverage is preferred, with an explicit
line fallback only for functions with no recorded branch points.
"""
import hashlib
from importlib.metadata import version
import json
from pathlib import Path
import subprocess
import sys

from radon.complexity import add_inner_blocks, cc_visit
from radon.visitors import Function


def function_rows(path, source, regions):
    blocks = {(b.lineno, b.name, b.classname): b
              for b in add_inner_blocks(cc_visit(source)) if isinstance(b, Function)}
    rows = []
    for block in blocks.values():
        matches = [(name, region) for name, region in regions.items()
                   if region.get("start_line") == block.lineno]
        basis = covered = total = None
        if len(matches) == 1:
            name, region = matches[0]
            summary = region.get("summary", {})
            if name.rsplit(".", 1)[-1] == block.name.rsplit(".", 1)[-1]:
                n = summary.get("num_branches")
                if isinstance(n, int) and n > 0:
                    candidate = ("branch", summary.get("covered_branches"), n)
                elif n == 0:
                    candidate = ("line", summary.get("covered_lines"),
                                 summary.get("num_statements"))
                else:
                    candidate = (None, None, None)
                kind, c, t = candidate
                if isinstance(c, int) and isinstance(t, int) and 0 <= c <= t and t > 0:
                    basis, covered, total = kind, c, t
        cc = block.complexity
        cov = None if total is None else covered / total
        rows.append(dict(path=path, line=block.lineno,
                         function=".".join(filter(None, (block.classname, block.name))),
                         language="python", complexity=cc, coverage_basis=basis,
                         covered=covered, total=total, coverage=cov,
                         crap=None if cov is None else cc + cc**2 * (1-cov)**3,
                         status="UNKNOWN" if cov is None else "MEASURED"))
    return sorted(rows, key=lambda row: (row["line"], row["function"]))


def git(*args):
    return subprocess.check_output(["git", *args], text=True)


def main():
    files = json.load(sys.stdin)["files"]
    tracked = git("ls-files", "-z", "--", "*.py", "tools/research/wolfram-witness").split("\0")
    paths = sorted(p for p in tracked if p and not p.startswith("tests/")
                   and not Path(p).name.startswith("test_"))
    rows = []
    inventory = []
    for path in paths:
        raw = Path(path).read_bytes()
        source_rows = function_rows(path, raw.decode("utf-8"),
                                    files.get(path, {}).get("functions", {}))
        rows.extend(source_rows)
        inventory.append(dict(path=path, sha256=hashlib.sha256(raw).hexdigest(),
                              functions=len(source_rows), coverage_record=path in files))
    if not rows:
        raise SystemExit("no Python functions in measured scope")
    rows.sort(key=lambda r: (r["crap"] is None, -(r["crap"] or 0), r["path"], r["line"]))
    summary = dict(files=len(paths), functions=len(rows),
                   unknown=sum(r["crap"] is None for r in rows),
                   branch=sum(r["coverage_basis"] == "branch" for r in rows),
                   line=sum(r["coverage_basis"] == "line" for r in rows),
                   above_30=sum(r["crap"] is not None and r["crap"] > 30 for r in rows))
    result = dict(schema="theseus.math-python-crap.v1", head=git("rev-parse", "HEAD").strip(),
                  tracked_clean=not git("status", "--porcelain", "--untracked-files=no"),
                  head_tree=git("rev-parse", "HEAD^{tree}").strip(),
                  versions={p: version(p) for p in ("coverage", "radon", "ruff")},
                  summary=summary, inventory=inventory, rows=rows)
    print(json.dumps(result, indent=2, allow_nan=False))
    print("CRAP_ADVISORY", json.dumps(summary, sort_keys=True), file=sys.stderr)
    for row in rows[:8]:
        print(row["path"], row["line"], row["function"], row["coverage_basis"], row["crap"], file=sys.stderr)


if __name__ == "__main__":
    main()
