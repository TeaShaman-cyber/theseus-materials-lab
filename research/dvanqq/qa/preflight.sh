#!/usr/bin/env bash
set -euo pipefail
rev=61569eb480231b649c47f631df9c5c83537df461
base=research/dvanqq
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
source_root="${QE_PREFLIGHT_SOURCE_ROOT:-$tmp}"
fetch() {
  local path=$1
  if [[ -z "${QE_PREFLIGHT_SOURCE_ROOT:-}" ]]; then
    mkdir -p "$source_root/$(dirname "$path")"
    curl -fsSL --proto '=https' --proto-redir '=https' --max-time 30 "https://raw.githubusercontent.com/QEF/q-e/$rev/$path" > "$source_root/$path"
  fi
  test -s "$source_root/$path"
}
run_python() {
  if [[ "${QE_PREFLIGHT_COVERAGE:-0}" == 1 ]]; then
    python -B -m coverage run --append --rcfile=QA/coverage.ini "$@"
  else
    python -B "$@"
  fi
}
for testfile in "$base"/test_*.py "$base"/*/test_*.py; do
  [[ -f "$testfile" ]] || continue
  echo "PREFLIGHT $testfile"
  case "$testfile" in
    "$base/pulay/test_factor_patch.py")
      fetch PHonon/PH/addusddens_pulay.f90
      run_python "$testfile" "$source_root/PHonon/PH/addusddens_pulay.f90"
      ;;
    "$base/overlap/test_patch.py")
      fetch LR_Modules/ch_psi_all.f90
      fetch LR_Modules/response_kernels.f90
      fetch PHonon/PH/print_clock_ph.f90
      run_python "$testfile" "$source_root/LR_Modules"
      run_python "$base/overlap/make_patch.py" "$source_root" > "$tmp/overlap.patch"
      cmp "$tmp/overlap.patch" "$base/overlap/reuse-orthogonalized.patch"
      git -C "$source_root" apply --check "$PWD/$base/overlap/reuse-orthogonalized.patch"
      # Measure the runner, not its isolated mutant subprocesses.
      run_python "$base/qa/clock_mutations.py" "$source_root/LR_Modules"

      ;;
    "$base/qa/test_fortran_cli.py")
      if [[ "${QE_PREFLIGHT_COVERAGE:-0}" == 1 ]]; then
        run_python "$testfile"
      else
        echo 'CLI receipt test runs in dependency-pinned Research QA'
      fi
      ;;
    *) run_python "$testfile" ;;
  esac
done
echo 'RESEARCH PREFLIGHT PASS'
