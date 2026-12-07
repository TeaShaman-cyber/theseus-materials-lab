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


def matrix_values(text):
    """Compare the complete pre-diagonalization data, not eigenvector gauges.

    QE io_dyn_mat_old writes nat^2 blocks of three complex rows per q;
    dynmatrix writes dielectric/Born data before dyndia writes eigenvectors.
    Reject unexpected or truncated formats rather than silently skipping them.
    """
    before, marker, _ = text.partition("Diagonalizing the dynamical matrix")
    if not marker:
        raise ValueError("missing diagonalization marker")
    lines = before.splitlines()
    if not lines or lines[0].strip() != "Dynamical matrix file":
        raise ValueError("unsupported dynamical matrix format")
    nat = int(lines[2].split()[1])
    if nat < 1:
        raise ValueError("invalid atom count")
    sections = before.split("Dynamical  Matrix in cartesian axes")
    if len(sections) < 2:
        raise ValueError("missing Cartesian matrix")
    for section in sections[1:]:
        rows = [line.strip() for line in section.splitlines() if line.strip()]
        if not rows[0].startswith("q =") or len(values(rows[0])) != 3:
            raise ValueError("invalid q vector")
        pos = 1
        for a in range(1, nat + 1):
            for b in range(1, nat + 1):
                if pos + 3 >= len(rows) or rows[pos].split() != [str(a), str(b)]:
                    raise ValueError("missing atom-pair block")
                if any(len(values(row)) != 6 for row in rows[pos+1:pos+4]):
                    raise ValueError("invalid complex matrix row")
                pos += 4
    return values(before)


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
    matrix = [matrix_values((p / dyn).read_text()) for p in (first, second)]
    materr = compare(*matrix, atol=1e-7, rtol=1e-8)
    print(f"PASS {first.name}: frequencies={len(fs[0])}, max_delta_cm-1={err:.8g}, "
          f"dyn_values={len(matrix[0])}, max_dyn_delta={materr:.8g}")


if __name__ == "__main__":
    main()
