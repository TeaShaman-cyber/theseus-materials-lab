"""Targeted mutations of the native factored kernel, not the oracle."""
import math
import os
import re
import subprocess
import sys
from pathlib import Path

MUTATIONS = {
    "phase": ("+phase*(result(:,lane)+", "+(result(:,lane)+", 6),
    "sign": ("+alpha(:,ipert)*result(:,nlane+is)", "-alpha(:,ipert)*result(:,nlane+is)", 6),
    "paw": ("if(okpaw) becsumort(ig,na,is,mode)=zsum",
            "! if(okpaw) becsumort(ig,na,is,mode)=zsum", 1),
}


def replace_once(text, old, new):
    if text.count(old) != 1:
        raise ValueError(f"mutation anchor mismatch: {old}")
    return text.replace(old, new)


def mutate(text, name):
    old, new, _ = MUTATIONS[name]
    start = text.index("subroutine factored()")
    end = text.index("end subroutine", start)
    return text[:start] + replace_once(text[start:end], old, new) + text[end:]


def oracle_rejects(name, returncode, log):
    rc = MUTATIONS[name][2]
    if returncode != rc:
        return False
    if rc == 6:
        values = re.findall(r"FP128 case=\d+ variant=6 scaled_error=\s*(\S+)", log)
        try:
            errors = [float(x.replace("D", "E")) for x in values]
        except ValueError:
            return False
        return any(math.isfinite(x) and x > 1e-12 for x in errors)
    return bool(re.search(r"(?m)^\s*FAIL\s+\d+\s+6\s+", log))


def main():
    source, output = map(Path, sys.argv[1:3])
    output.mkdir(parents=True, exist_ok=True)
    text = replace_once(source.read_text(), "do c=1,8", "do c=1,2")
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
    for name in ("baseline", *MUTATIONS):
        candidate = text if name == "baseline" else mutate(text, name)
        file = output / f"{name}.f90"
        exe = output / name
        file.write_text(candidate)
        subprocess.run(["gfortran", "-O2", "-g", "-fcheck=bounds", "-fopenmp",
                        "-ffree-line-length-none", str(file), "-lopenblas",
                        "-o", str(exe)], cwd=output, check=True, timeout=90)
        result = subprocess.run([str(exe.resolve())], capture_output=True,
                                text=True, env=env, timeout=90, check=False)
        log = result.stdout + result.stderr
        (output / f"{name}.log").write_text(log)
        if name == "baseline":
            if result.returncode or "ALL PULAY CASES PASS" not in log:
                raise RuntimeError("baseline did not pass")
            continue
        if not oracle_rejects(name, result.returncode, log):
            raise RuntimeError(f"not rejected by intended oracle: {name}, rc={result.returncode}")
        print(f"KILLED {name}: native numerical oracle")
    print("PULAY MUTATION PASS 3/3 (targeted scope)")


if __name__ == "__main__":
    main()
