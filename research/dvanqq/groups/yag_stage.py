"""Exact-source-bound diagnostic exit after dvanqq; not full PH convergence."""
import hashlib
import json
import re
import sys
from pathlib import Path

SHA = "bb160eac1bc075d104d8504567e8b45470f63e578caea6781b6ce4c9928c6458"
MARKER = "THESEUS_DVANQQ_STAGE_COMPLETE"


def instrument(source):
    use = "  USE io_global,            ONLY : stdout\n"
    anchor = "  CALL dvanqq()\n  CALL drho()"
    if source.count(use) != 1 or source.count(anchor) != 1:
        raise ValueError("unexpected phq_init anchors")
    return source.replace(use, use + "  USE mp_global, ONLY : mp_global_end\n").replace(
        anchor,
        "  CALL dvanqq()\n"
        "  CALL print_clock('dvanqq')\n"
        f"  WRITE(stdout,'(A)') '{MARKER}'\n"
        "  CALL mp_global_end()\n"
        "  STOP\n"
        "  CALL drho()",
    )


def timer(log):
    matches = re.findall(r"(?m)^\s*dvanqq\s*:\s*.*?CPU\s+(.+?)\s+WALL\s+\(\s*(\d+)\s+calls?\)", log)
    if len(matches) != 1 or int(matches[0][1]) != 1:
        raise ValueError("expected exactly one completed dvanqq call")
    parts = re.fullmatch(r"\s*(?:(\d+)h\s*)?(?:(\d+)m\s*)?(\d+(?:\.\d+)?)s\s*", matches[0][0])
    if parts is None:
        raise ValueError("invalid stage time")
    h, m, sec = parts.groups()
    seconds = 3600*int(h or 0)+60*int(m or 0)+float(sec)
    if seconds <= 0:
        raise ValueError("unresolved stage time")
    return seconds


def receipt(directory, label):
    log = (directory / f"yag-{label}.log").read_text()
    trace = json.loads((directory / f"trace-{label}/summary.json").read_text())
    if ((directory / f"yag-{label}-exit.txt").read_text().strip() != "0"
            or trace["exit"] != 0 or trace["remaining_ranks"] != []
            or log.splitlines().count(MARKER) != 1):
        raise ValueError("incomplete diagnostic stage")
    return {"wall_seconds": timer(log), "calls": 1, "stage_completed": True}


def main():
    mode, arg = sys.argv[1:]
    path = Path(arg)
    if mode == "instrument":
        raw = path.read_bytes()
        if hashlib.sha256(raw).hexdigest() != SHA:
            raise ValueError("unexpected official phq_init source")
        path.write_text(instrument(raw.decode()))
    elif mode == "compare":
        rows = {label: receipt(path, label) for label in ("original", "candidate")}
        rows["stage_ratio"] = rows["original"]["wall_seconds"]/rows["candidate"]["wall_seconds"]
        rows["scope"] = "matched pristine official dvanqq versus standalone patch; common diagnostic exit before drho; no full DFPT result"
        print(json.dumps(rows, indent=2))
    else:
        raise ValueError("unknown mode")


if __name__ == "__main__":
    main()
