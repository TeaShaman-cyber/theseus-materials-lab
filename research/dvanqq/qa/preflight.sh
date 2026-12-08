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
    curl -fsSL --max-time 30 "https://raw.githubusercontent.com/QEF/q-e/$rev/$path" > "$source_root/$path"
  fi
  test -s "$source_root/$path"
}
for testfile in "$base"/test_*.py "$base"/*/test_*.py; do
  [[ -f "$testfile" ]] || continue
  echo "PREFLIGHT $testfile"
  case "$testfile" in
    "$base/pulay/test_factor_patch.py")
      fetch PHonon/PH/addusddens_pulay.f90
      python -B "$testfile" "$source_root/PHonon/PH/addusddens_pulay.f90"
      ;;
    "$base/overlap/test_patch.py")
      fetch LR_Modules/ch_psi_all.f90
      fetch LR_Modules/response_kernels.f90
      fetch PHonon/PH/print_clock_ph.f90
      python -B "$testfile" "$source_root/LR_Modules"
      python -B "$base/overlap/make_patch.py" "$source_root" > "$tmp/overlap.patch"
      cmp "$tmp/overlap.patch" "$base/overlap/reuse-orthogonalized.patch"
      git -C "$source_root" apply --check "$PWD/$base/overlap/reuse-orthogonalized.patch"
      ;;
    *) python -B "$testfile" ;;
  esac
done
echo 'RESEARCH PREFLIGHT PASS'
