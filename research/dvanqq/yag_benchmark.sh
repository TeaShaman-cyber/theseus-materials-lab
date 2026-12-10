#!/usr/bin/env bash
# Full QE performance comparison, independent of Materials Lab #6.
set -euo pipefail
repo=$(pwd -P)
out=$1
evidence="$out/evidence"
work="$out/yag"
mkdir -p "$evidence" "$work/scf/pseudo" "$work/scf/out"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
phase=${QE_YAG_PHASE:-all}
case "$phase" in all|prepare|candidate|original|compare|resume-candidate) ;; *) exit 2 ;; esac
if [[ "$phase" = compare ]]; then
    python3 "$repo/research/dvanqq/yag_compare.py" "$evidence"
    exit
fi
if [[ "$phase" = all || "$phase" = prepare ]]; then
archive="$work/sssp.tar.gz"
curl -fsSL --retry 2 --max-time 180 \
  https://archive.materialscloud.org/api/records/rcyfm-68h65/files/SSSP_1.3.0_PBE_efficiency.tar.gz/content -o "$archive"
printf 'a58f1b3373f330179fd0832c48bb9a52  %s\n' "$archive" | md5sum -c
python3 - "$archive" "$work/scf/pseudo" <<'PY'
import sys, tarfile
from pathlib import Path
names = {"Al.pbe-n-kjpaw_psl.1.0.0.UPF", "O.pbe-n-kjpaw_psl.0.1.UPF", "Y_pbe_v1.uspp.F.UPF"}
with tarfile.open(sys.argv[1]) as archive:
    for name in sorted(names):
        members = [x for x in archive.getmembers() if Path(x.name).name == name and x.isfile()]
        if len(members) != 1:
            raise ValueError(f"{name}: {len(members)} matches")
        (Path(sys.argv[2]) / name).write_bytes(archive.extractfile(members[0]).read())
PY
cp "$repo/research/dvanqq/yag/"{scf.in,ph.in,checksums.md5} "$work/scf/"
(cd "$work/scf"; md5sum -c checksums.md5) | tee "$evidence/yag-pseudos.log"
(cd "$work/scf"; timeout --kill-after=20s 1500s mpirun --use-hwthread-cpus -np 4 "$out/build/bin/pw.x" -in scf.in) > "$evidence/yag-scf.log" 2>&1
grep -q 'convergence has been achieved' "$evidence/yag-scf.log"
grep -q 'JOB DONE.' "$evidence/yag-scf.log"
fi
if [[ "$phase" = prepare ]]; then exit; fi
grep -q 'convergence has been achieved' "$evidence/yag-scf.log"
grep -q 'JOB DONE.' "$evidence/yag-scf.log"

# Override only the solver deadline; preserve the physical input.
ph_limit=${QE_PH_SECONDS:-1200}
grace=${QE_PH_GRACE_SECONDS:-300}
outer_limit=$((ph_limit+grace))
sed "s/max_seconds = 1200/max_seconds = $ph_limit/" "$repo/research/dvanqq/yag/ph.in" > "$work/scf/ph.in"
if [[ "$phase" = resume-candidate ]]; then
    sed -i -e '/&INPUTPH/a\  recover = .true.' -e '/&INPUTPH/a\  reduce_io = .false.' "$work/scf/ph.in"
    cp "$work/scf/ph.in" "$evidence/yag-resume-ph.in"
else
    cp "$work/scf/ph.in" "$evidence/yag-ph.in"
fi
for label in candidate original; do
    if [[ "$phase" = resume-candidate ]]; then
        if [[ "$label" != candidate ]]; then continue; fi
    elif [[ "$phase" != all && "$phase" != "$label" ]]; then continue; fi
    binary="$out/build/bin/ph.x"
    if [[ "$label" = original ]]; then binary="$out/ph-original"; fi
    dir="$work/$label"
    log_label="$label"
    if [[ "$phase" = resume-candidate ]]; then
        python3 "$repo/research/dvanqq/restart_gate.py" "$evidence" "$dir"
        test "$(python3 -c 'import json,sys; print(json.load(open(sys.argv[1]))["status"])' "$evidence/restart-gate.json")" = CHECKPOINT_CANDIDATE
        sha256sum -c "$evidence/yag-candidate-binary.txt"
        log_label="candidate-resume"
    else
        test ! -e "$dir/out"
        mkdir -p "$dir/DYN_MAT"
        cp -a "$work/scf/out" "$dir/out"
    fi
    cp "$work/scf/ph.in" "$dir/ph.in"
    sha256sum "$binary" > "$evidence/yag-$log_label-binary.txt"
    date -u +%FT%TZ > "$evidence/yag-$log_label-start.txt"
    rc=0
    if [[ "${QE_TRACE:-0}" == 1 ]]; then
        (cd "$dir"; time python3 "$repo/research/dvanqq/trace/monitor.py" \
          --log "$evidence/yag-$log_label.log" --trace "$evidence/trace-$log_label" -- \
          timeout --kill-after=20s "${outer_limit}s" mpirun --use-hwthread-cpus -np 4 "$binary" -in ph.in) \
          2> "$evidence/yag-$log_label-time.txt" || rc=$?
    else
    (cd "$dir"; time timeout --kill-after=20s "${outer_limit}s" mpirun --use-hwthread-cpus -np 4 "$binary" -in ph.in > "$evidence/yag-$log_label.log" 2>&1) 2> "$evidence/yag-$log_label-time.txt" || rc=$?
    fi
    printf '%s\n' "$rc" > "$evidence/yag-$log_label-exit.txt"
    date -u +%FT%TZ > "$evidence/yag-$log_label-end.txt"
    grep -Ei 'dvanqq|JOB DONE|Dielectric constant in cartesian axis' "$evidence/yag-$log_label.log" | tail -10 || true
    echo "$label exit=$rc"
done
if [[ "$phase" = all ]]; then python3 "$repo/research/dvanqq/yag_compare.py" "$evidence"; fi
