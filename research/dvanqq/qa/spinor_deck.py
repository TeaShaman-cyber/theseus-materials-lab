"""Localize the pinned upstream noncollinear test scratch path only."""
import re
import sys
from pathlib import Path


def localize(source):
    result, count = re.subn(r"(outdir\s*=\s*)'\.\./\.\./tempdir/?'", r"\1'./scratch/'", source)
    if count != 1:
        raise ValueError("unexpected upstream scratch path")
    return result


if __name__ == "__main__":
    src, dst = map(Path, sys.argv[1:])
    dst.write_text(localize(src.read_text()))
