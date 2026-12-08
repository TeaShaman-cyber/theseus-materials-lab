#!/usr/bin/env bash
set -euo pipefail
base=$(cd "$(dirname "$0")" && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
curl -fsSL --proto '=https' --proto-redir '=https' --max-time 30 \
  https://raw.githubusercontent.com/QEF/q-e/61569eb480231b649c47f631df9c5c83537df461/LR_Modules/response_kernels.f90 > "$tmp/upstream.f90"
python -B - "$base" "$tmp" <<'PY'
import sys
from pathlib import Path
base, tmp = map(Path, sys.argv[1:])
sys.path.insert(0,str(base))
from make_patch import transform
s = transform("response_kernels",(tmp/"upstream.f90").read_text())
start = s.index("   SUBROUTINE prepare_overlap_cache(")
end = s.index("   END SUBROUTINE prepare_overlap_cache",start)+len("   END SUBROUTINE prepare_overlap_cache")
(tmp/"prepare.inc").write_text(s[start:end]+"\n")
PY
cp "$base/cache_fixture.f90" "$tmp/"
cd "$tmp"
for mode in cpu openacc cuda; do
  flags=()
  case "$mode" in
    openacc) flags=(-D_OPENACC) ;;
    cuda) flags=(-D__CUDA) ;;
  esac
  gfortran -cpp -O0 -g -fcheck=all "${flags[@]}" cache_fixture.f90 -o fixture
  echo "CACHE FIXTURE $mode"
  ./fixture
done
