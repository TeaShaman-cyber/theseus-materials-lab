"""Compare complete phonon results, including the dynamical-matrix file."""
import math
import re
import sys
from pathlib import Path

NUMBER = r"[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[EeDd][-+]?\d+)?"
FREQ = re.compile(r"freq\s*\(\s*\d+\s*\)\s*=\s*" + NUMBER
                  + r"\s*\[THz\]\s*=\s*(" + NUMBER + r")\s*\[cm-1\]")


def values(text):
    return [float(x.replace("D", "E").replace("d", "e"))
            for x in re.findall(NUMBER, text)]


def compare(a, b, atol, rtol):
    if not a or len(a) != len(b):
        raise ValueError(f"missing/mismatched values: {len(a)}, {len(b)}")
    for x, y in zip(a, b, strict=True):
        if not math.isfinite(x) or not math.isfinite(y) or not math.isclose(x, y, abs_tol=atol, rel_tol=rtol):
            raise ValueError(f"mismatch: {x} != {y}")
    return max(abs(x-y) for x, y in zip(a, b, strict=True))


def main():
    first, second, dyn = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3]
    logs = [(p / "ph.out").read_text() for p in (first, second)]
    if not all("JOB DONE." in log for log in logs):
        raise ValueError("solver did not complete")
    fs = [[float(x) for x in FREQ.findall(log)] for log in logs]
    err = compare(*fs, atol=1e-4, rtol=1e-8)
    matrix = [values((p / dyn).read_text()) for p in (first, second)]
    materr = compare(*matrix, atol=1e-7, rtol=1e-8)
    print(f"PASS {first.name}: frequencies={len(fs[0])}, max_delta_cm-1={err:.8g}, "
          f"dyn_values={len(matrix[0])}, max_dyn_delta={materr:.8g}")


if __name__ == "__main__":
    main()
