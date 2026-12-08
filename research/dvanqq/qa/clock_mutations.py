"""Small targeted mutation campaign for the overlap clock contract."""
import subprocess
import sys
import tempfile
from pathlib import Path

OVERLAP = Path(__file__).resolve().parents[1] / "overlap"
MUTANTS = {
    "missing_report": (
        "call print_clock ('ovlp_apply')",
        "! call print_clock ('ovlp_apply')",
    ),
    "wrong_report": (
        "call print_clock ('ovlp_setup')",
        "call print_clock ('ovlp_setux')",
    ),
    "missing_stop": (
        "CALL stop_clock('ovlp_apply')",
        "! CALL stop_clock('ovlp_apply')",
    ),
}


def main():
    source_root = Path(sys.argv[1]).resolve()
    original = (OVERLAP / "make_patch.py").read_text()
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        test = folder / "test_patch.py"
        test.write_bytes((OVERLAP / test.name).read_bytes())
        for name, (old, new) in MUTANTS.items():
            if original.count(old) != 1:
                raise RuntimeError(f"INVALID_MUTATION {name}")
            (folder / "make_patch.py").write_text(original.replace(old, new))
            result = subprocess.run(
                [sys.executable, "-B", str(test), str(source_root)],
                capture_output=True, text=True, timeout=30, check=False,
            )
            if result.returncode != 1 or "FAIL: test_clock_reporting" not in result.stderr:
                print(result.stdout, result.stderr)
                raise RuntimeError(f"NOT_KILLED_BY_ORACLE {name}")
            print(f"KILLED {name}: test_clock_reporting")
    print(f"CLOCK_MUTATION PASS {len(MUTANTS)}/{len(MUTANTS)} (targeted scope)")


if __name__ == "__main__":
    main()
