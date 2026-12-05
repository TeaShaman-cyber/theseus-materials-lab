"""Source-bound coverage import preflight, adapted from Session Search.

This validates existing reports. It does not configure or invoke Sonar.
"""
from collections import Counter
import hashlib
import json
from pathlib import Path, PurePosixPath
import re
import subprocess
import sys
import xml.etree.ElementTree as ET


def validate_path(path):
    p = PurePosixPath(path)
    if not path or p.is_absolute() or ".." in p.parts or p.as_posix() != path or re.search(r'[,\s*?"\\]', path):
        raise ValueError("ambiguous coverage path")


def validate_sha(value):
    if re.fullmatch(r"[0-9a-f]{40}", value) is None:
        raise ValueError("expected full Git SHA")
    return value


def validate_file_coverage(node, data):
    covered = set(data["executed_lines"]) - set(data.get("excluded_lines", []))
    missing = set(data["missing_lines"])
    if covered & missing:
        raise ValueError("overlapping line coverage")
    expected = {line: 1 for line in covered} | {line: 0 for line in missing}
    observed = {}
    taken = Counter(a[0] for a in data["executed_branches"])
    missed = Counter(a[0] for a in data["missing_branches"])
    branches = {}
    for line in node.findall("./lines/line"):
        n = int(line.attrib["number"])
        hits = int(line.attrib["hits"])
        if n in observed or hits not in (0, 1):
            raise ValueError("invalid XML line evidence")
        observed[n] = hits
        if line.get("branch") == "true":
            condition = re.fullmatch(r"\d+% \((\d+)/(\d+)\)", line.attrib["condition-coverage"])
            if condition is None:
                raise ValueError("invalid XML branch evidence")
            branches[n] = (int(condition[1]), int(condition[2]))
    expected_branches = {n: (taken[n], taken[n]+missed[n]) for n in taken.keys() | missed.keys()}
    if observed != expected or branches != expected_branches:
        raise ValueError("JSON/XML coverage point mismatch")


def validate_scope(report, coverage, xml, inventory, expected_sha, measured_tree, scan_tree, scan_clean):
    validate_sha(expected_sha)
    if (report["head"] != expected_sha or report["head_tree"] != measured_tree
            or measured_tree != scan_tree or report["tracked_clean"] is not True
            or scan_clean is not True):
        raise ValueError("coverage source identity mismatch")
    for path in inventory:
        validate_path(path)
    rows = report["inventory"]
    observed = {row["path"]: row["sha256"] for row in rows}
    if len(observed) != len(rows) or observed != inventory:
        raise ValueError("source inventory mismatch")
    files = coverage["files"]
    measured = set(files)
    if not measured or not measured <= inventory.keys():
        raise ValueError("coverage inventory mismatch")
    if any(row["coverage_record"] is not (row["path"] in measured) for row in rows):
        raise ValueError("CRAP coverage inventory mismatch")
    # These are generated Cobertura reports, not arbitrary external XML.
    if re.search(r"<!\s*(?:DOCTYPE|ENTITY)\b", xml, re.IGNORECASE):
        raise ValueError("unexpected XML declaration")
    root = ET.fromstring(xml)
    if root.tag != "coverage" or any((source.text or "").strip() not in ("", ".")
                                      for source in root.findall("./sources/source")):
        raise ValueError("unexpected XML source root")
    classes = root.findall(".//class")
    names = [node.attrib["filename"] for node in classes]
    if len(set(names)) != len(names) or set(names) != measured:
        raise ValueError("XML coverage inventory mismatch")
    for node in classes:
        validate_file_coverage(node, files[node.attrib["filename"]])
    python_paths = {path for path in inventory if path.endswith(".py")}
    return dict(measured_python=sorted(measured & python_paths),
                unmeasured_python=sorted(python_paths - measured),
                extensionless_measured=sorted(measured - python_paths))


def git(*args):
    return subprocess.check_output(["git", *args], text=True)


def current_inventory():
    paths = git("ls-files", "-z", "--", "*.py", "tools/research/wolfram-witness").split("\0")
    result = {}
    for path in paths:
        if not path or path.startswith("tests/") or Path(path).name.startswith("test_"):
            continue
        validate_path(path)
        source = Path(path)
        if source.is_symlink() or not source.resolve().is_relative_to(Path.cwd()):
            raise ValueError("unexpected tracked source path")
        result[path] = hashlib.sha256(source.read_bytes()).hexdigest()
    return result


def main():
    # The caller binds the measured revision independently from the report.
    # stdin contains raw report_json, coverage_json, xml and expected_sha.
    bundle = json.load(sys.stdin)
    expected_sha = validate_sha(bundle["expected_sha"])
    measured_tree = git("rev-parse", "--verify", "--end-of-options", expected_sha + "^{tree}").strip()
    scan_tree = git("rev-parse", "HEAD^{tree}").strip()
    scan_clean = not git("status", "--porcelain", "--untracked-files=no")
    scope = validate_scope(json.loads(bundle["report_json"]),
                           json.loads(bundle["coverage_json"]), bundle["xml"],
                           current_inventory(), expected_sha, measured_tree, scan_tree, scan_clean)
    result = dict(schema="theseus.math-sonar-scope.v1", measured_sha=expected_sha,
                  scan_sha=git("rev-parse", "HEAD").strip(), tree=scan_tree,
                  report_sha256=hashlib.sha256(bundle["report_json"].encode()).hexdigest(),
                  coverage_json_sha256=hashlib.sha256(bundle["coverage_json"].encode()).hexdigest(),
                  coverage_xml_sha256=hashlib.sha256(bundle["xml"].encode()).hexdigest(), **scope)
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
