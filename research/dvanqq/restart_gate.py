"""Admit only a graceful electric-field checkpoint; QE must still read it."""
import json
import math
import re
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

from yag_compare import read_result


def inspect_restart(root, log, exit_code):
    if exit_code != 1 or "Maximum CPU time exceeded" not in log:
        raise ValueError("not a native QE deadline stop")
    iterations = [int(x) for x in re.findall(r"iter\s*#\s*(\d+)", log)]
    if not iterations:
        raise ValueError("no completed DFPT iteration")
    status = root / "out/_ph0/aiida.phsave/status_run.xml"
    xml = ET.parse(status).getroot()
    codes = [int(x.text) for x in xml.iter() if x.tag.split("}")[-1] == "RECOVER_CODE"]
    if codes != [-20]:
        raise ValueError(f"not an electric-field checkpoint: {codes}")
    files = sorted(p for p in (root / "out").rglob("aiida.recover*") if p.is_file())
    if not files or any(p.stat().st_size == 0 for p in files):
        raise ValueError("missing or empty native recover file")
    return {
        "recover_code": -20,
        "last_iteration": iterations[-1],
        "files": [{"path": str(p.relative_to(root)), "bytes": p.stat().st_size} for p in files],
    }


def complete(item):
    return (item["exit"] == 0 and item["job_done"] and len(item["epsilon"]) == 9
            and all(math.isfinite(x) for x in item["epsilon"]))


def verify_resume(log, last_iteration):
    if "Restart in Electric Field calculation" not in log:
        raise ValueError("QE did not report electric-field restart")
    iterations = [int(x) for x in re.findall(r"iter\s*#\s*(\d+)", log)]
    if not iterations or iterations[0] <= last_iteration:
        raise ValueError("no demonstrated forward iteration progress")
    return iterations


def main():
    directory = Path(sys.argv[1])
    root = Path(sys.argv[2])
    if len(sys.argv) > 3 and sys.argv[3] == "verify":
        gate = json.loads((directory / "restart-gate.json").read_text())
        label = "candidate"
        if gate["status"] == "CHECKPOINT_CANDIDATE":
            label = "candidate-resume"
            log = (directory / f"yag-{label}.log").read_text()
            iterations = verify_resume(log, gate["last_iteration"])
            print("native restart advanced iterations:", iterations)
        item = read_result(directory, label)
        (directory / "restart-result.json").write_text(json.dumps(item, indent=2))
        if not complete(item):
            raise ValueError("no accepted dielectric tensor")
        print("PASS candidate dielectric:", item["epsilon"])
        return
    item = read_result(directory, "candidate")
    if complete(item):
        result = {"status": "CONVERGED", "epsilon": item["epsilon"]}
    else:
        log = (directory / "yag-candidate.log").read_text()
        result = {"status": "CHECKPOINT_CANDIDATE", **inspect_restart(root, log, item["exit"])}
    print(json.dumps(result, indent=2))
    (directory / "restart-gate.json").write_text(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
