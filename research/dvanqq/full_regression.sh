#!/usr/bin/env bash
set -euo pipefail
repo=$(pwd -P)
out=$1
mode=${2:-v1}
case "$mode" in v1|groups|incdrhous|pulay|upstream-dvanqq|upstream-incdrhous|upstream-addusddens_pulay|upstream-pulay-factor|upstream-overlap) ;; *) echo "unknown comparison mode: $mode" >&2; exit 2 ;; esac
rev=61569eb480231b649c47f631df9c5c83537df461
remote=https://github.com/QEF/q-e.git
if [[ "$mode" = upstream-* ]]; then
  rev=$(cat "$repo/research/dvanqq/upstream/revision.txt")
  remote=https://gitlab.com/QEF/q-e.git
fi
src="$out/qe"
build="$out/build"
evidence="$out/evidence"
mkdir -p "$evidence"
git init -q "$src"
git -C "$src" fetch --quiet --depth 1 "$remote" "$rev"
git -C "$src" checkout --quiet --detach FETCH_HEAD
test "$(git -C "$src" rev-parse HEAD)" = "$rev"
if [[ "$mode" = upstream-* ]]; then
  (cd "$src"; sha256sum -c "$repo/research/dvanqq/upstream/source.sha256")
  comparison_patch="$repo/research/dvanqq/upstream/${mode#upstream-}.patch"
  case "$mode" in
    upstream-pulay-factor)
      python -B "$repo/research/dvanqq/pulay/make_factor_patch.py" "$src/PHonon/PH/addusddens_pulay.f90" > "$out/reproduced.patch"
      cmp "$out/reproduced.patch" "$comparison_patch" ;;
    upstream-overlap)
      python -B "$repo/research/dvanqq/overlap/test_patch.py" "$src/LR_Modules"
      python -B "$repo/research/dvanqq/overlap/make_patch.py" "$src" > "$out/reproduced.patch"
      cmp "$out/reproduced.patch" "$comparison_patch" ;;
  esac
  git -C "$src" apply --check "$comparison_patch"
else
python "$repo/research/dvanqq/make_patch.py" "$src/PHonon/PH/dvanqq.f90" > "$out/candidate.patch"
cmp "$out/candidate.patch" "$repo/research/dvanqq/dvanqq-gemm-experimental.patch"
git -C "$src" apply --check "$out/candidate.patch"
if [[ "$mode" = groups || "$mode" = incdrhous || "$mode" = pulay ]]; then
  git -C "$src" apply "$out/candidate.patch"
  python "$repo/research/dvanqq/groups/make_groups.py" "$src/PHonon/PH/dvanqq.f90" > "$out/groups.patch"
  cmp "$out/groups.patch" "$repo/research/dvanqq/groups/dvanqq-groups.patch"
  git -C "$src" apply --check "$out/groups.patch"
  comparison_patch="$out/groups.patch"
  if [[ "$mode" = incdrhous || "$mode" = pulay ]]; then
    git -C "$src" apply "$out/groups.patch"
    python "$repo/research/dvanqq/incdrhous/make_patch.py" "$src/PHonon/PH/incdrhous.f90" > "$out/incdrhous.patch"
    cmp "$out/incdrhous.patch" "$repo/research/dvanqq/incdrhous/incdrhous-gemm.patch"
    git -C "$src" apply --check "$out/incdrhous.patch"
    comparison_patch="$out/incdrhous.patch"
    if [[ "$mode" = pulay ]]; then
      git -C "$src" apply "$out/incdrhous.patch"
      python "$repo/research/dvanqq/pulay/make_cached_patch.py" "$src/PHonon/PH/addusddens_pulay.f90" > "$out/pulay.patch"
      cmp "$out/pulay.patch" "$repo/research/dvanqq/pulay/atom-cache.patch"
      git -C "$src" apply --check "$out/pulay.patch"
      comparison_patch="$out/pulay.patch"
    fi
  fi
else
  comparison_patch="$out/candidate.patch"
fi
fi
printf '%s\n' "$mode" > "$evidence/comparison-mode.txt"
git -C "$src" rev-parse HEAD > "$evidence/qe-revision.txt"
git rev-parse HEAD > "$evidence/revision.txt"
cp "$comparison_patch" "$evidence/comparison.patch"
sha256sum "$comparison_patch" > "$evidence/patch.sha256"
gfortran --version > "$evidence/compiler.txt"
dpkg-query -W gfortran libopenblas-dev libfftw3-dev libopenmpi-dev > "$evidence/packages.txt"
if [[ "${QE_DVANQQ_STAGE_ONLY:-0}" == 1 ]]; then
  test "$mode" = upstream-dvanqq
  test "${QE_COVERAGE:-0}" != 1
  python -B "$repo/research/dvanqq/groups/yag_stage.py" instrument "$src/PHonon/PH/phq_init.f90"
  git -C "$src" diff --binary > "$evidence/common-stage.patch"
fi
coverage_flags=()
if [[ "${QE_COVERAGE:-0}" == 1 ]]; then
  case "$mode" in
    incdrhous|upstream-incdrhous)
      coverage_target=PHonon/PH/incdrhous.f90
      coverage_proc=incdrhous ;;
    upstream-pulay-factor)
      coverage_target=PHonon/PH/addusddens_pulay.f90
      coverage_proc=addusddens_pulay ;;
    upstream-overlap)
      coverage_target=LR_Modules/response_kernels.f90
      coverage_proc=sternheimer_kernel ;;
    *) echo "unsupported coverage mode $mode" >&2; exit 2 ;;
  esac
  coverage_name="$(basename "$coverage_target")"
  python - "$src" "$coverage_target" <<'PYCODE'
import sys
from pathlib import Path
root, target = Path(sys.argv[1]), Path(sys.argv[2])
if target.parts[0] == "PHonon":
    directory, anchor = "PHonon", 'qe_add_library(qe_phonon_ph ${src_ph})'
else:
    directory, anchor = "LR_Modules", 'qe_add_library(qe_lr_modules ${sources})'
p = root / directory / "CMakeLists.txt"
s = p.read_text()
assert s.count(anchor) == 1
p.write_text(s.replace(anchor, 'set_source_files_properties('+str(target.relative_to(directory))+
                       ' PROPERTIES COMPILE_OPTIONS "-O0;--coverage")\n'+anchor))
PYCODE
  coverage_flags=(-DCMAKE_EXE_LINKER_FLAGS=--coverage)
fi
snapshot_coverage() {
  local label=$1 dest="$out/cov-$1"
  mkdir -p "$dest" "$evidence/coverage-$label"
  local -a notes
  mapfile -t notes < <(find "$build" -name "*$coverage_name*.gcno")
  test "${#notes[@]}" = 1
  cp "${notes[0]}" "$dest/"
  cp "$src/$coverage_target" "$evidence/coverage-$label/"
}
cmake -S "$src" -B "$build" -G Ninja -DCMAKE_BUILD_TYPE=Release "${coverage_flags[@]}" \
  -DQE_ENABLE_MPI=ON -DQE_ENABLE_OPENMP=ON -DQE_ENABLE_TEST=OFF \
  -DQE_ENABLE_HDF5=OFF -DQE_ENABLE_SCALAPACK=OFF \
  -DQE_FFTW_VENDOR=FFTW3 -DBLA_VENDOR=OpenBLAS > "$evidence/configure.log" 2>&1 || {
    tail -60 "$evidence/configure.log"; exit 1;
  }
git -C "$src" submodule status > "$evidence/submodules.txt"
cmake --build "$build" --parallel 4 --target qe_pw_exe qe_phonon_ph_exe > "$evidence/build-original.log" 2>&1 || {
  tail -80 "$evidence/build-original.log"; exit 1;
}
cp -L "$build/bin/ph.x" "$out/ph-original"
if [[ "${QE_COVERAGE:-0}" == 1 ]]; then snapshot_coverage original; fi
git -C "$src" apply "$comparison_patch"
if [[ "${QE_DVANQQ_STAGE_ONLY:-0}" == 1 ]]; then
  git -C "$src" diff --binary -- . ':(exclude)PHonon/PH/dvanqq.f90' > "$evidence/candidate-common-stage.patch"
  cmp "$evidence/common-stage.patch" "$evidence/candidate-common-stage.patch"
  git -C "$src" diff --name-only > "$evidence/changed-files.txt"
  test "$(cat "$evidence/changed-files.txt")" = "$(printf 'PHonon/PH/dvanqq.f90\nPHonon/PH/phq_init.f90')"
fi
cmake --build "$build" --parallel 4 --target qe_phonon_ph_exe > "$evidence/build-candidate.log" 2>&1 || {
  tail -80 "$evidence/build-candidate.log"; exit 1;
}
if [[ "${QE_COVERAGE:-0}" == 1 ]]; then snapshot_coverage candidate; fi
sha256sum "$out/ph-original" "$build/bin/ph.x" > "$evidence/binary-checksums.txt"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
physical="$out/physical"
mkdir -p "$physical/pseudo"
pseudopotentials=(C.pz-rrkjus.UPF Ni.pbe-spn-kjpaw_psl.1.0.0.UPF)
physical_cases=('c c.phG.in Cg.dyn' 'nipaw nipaw.phX.in niX.dyn')
if [[ "${QE_PH_SPINOR:-0}" == 1 ]]; then
  test "${QE_COVERAGE:-0}" != 1
  pseudopotentials=(Ni.rel-pbe-nd-rrkjus.UPF)
  physical_cases=('ni-spinor Ni.ph.in nix.dyn')
fi
if [[ "${QE_DVANQQ_STAGE_ONLY:-0}" == 1 ]]; then
  test "${QE_PH_SPINOR:-0}" != 1
  pseudopotentials=(C.pz-rrkjus.UPF)
  physical_cases=('c c.phG.in Cg.dyn')
fi
for pp in "${pseudopotentials[@]}"; do
  curl -fsSL --retry 2 --max-time 60 "https://pseudopotentials.quantum-espresso.org/upf_files/$pp" -o "$physical/pseudo/$pp"
done
sha256sum "$physical"/pseudo/* > "$evidence/pseudopotentials.txt"
for spec in "${physical_cases[@]}"; do
  read -r label ph dyn <<< "$spec"
  a="$physical/original/$label"
  b="$physical/candidate/$label"
  mkdir -p "$a/scratch" "$b"
  if [[ "$label" == ni-spinor ]]; then
    for deck in scf ph; do
      python -B "$repo/research/dvanqq/qa/spinor_deck.py" "$src/test-suite/ph_Ni_nc_spinorbit_mag/Ni.$deck.in" "$a/$deck.in"
      cp "$a/$deck.in" "$evidence/$label-$deck.in"
    done
  else
  cp "$src/test-suite/ph_base/$label.scf.in" "$a/scf.in"
  cp "$src/test-suite/ph_base/$ph" "$a/ph.in"
  fi
  cp "$a/ph.in" "$b/ph.in"
  (cd "$a"; export ESPRESSO_TMPDIR="$a/scratch"; mpirun -np 2 "$build/bin/pw.x" -in scf.in > "$evidence/$label-scf.log" 2>&1)
  grep -q 'convergence has been achieved' "$evidence/$label-scf.log"
  grep -q 'JOB DONE.' "$evidence/$label-scf.log"
  cp -a "$a/scratch" "$b/scratch"
  (cd "$a"; export ESPRESSO_TMPDIR="$a/scratch"; GCOV_PREFIX="$out/counters-original" GCOV_PREFIX_STRIP=0 mpirun -np 2 "$out/ph-original" -in ph.in > "$evidence/$label-original.log" 2>&1)
  cp "$evidence/$label-original.log" "$a/ph.out"
  (cd "$b"; export ESPRESSO_TMPDIR="$b/scratch"; GCOV_PREFIX="$out/counters-candidate" GCOV_PREFIX_STRIP=0 mpirun -np 2 "$build/bin/ph.x" -in ph.in > "$evidence/$label-candidate.log" 2>&1)
  cp "$evidence/$label-candidate.log" "$b/ph.out"
  if [[ "${QE_DVANQQ_STAGE_ONLY:-0}" == 1 ]]; then
    for variant in original candidate; do
      log="$evidence/$label-$variant.log"
      test "$(grep -c '^THESEUS_DVANQQ_STAGE_COMPLETE$' "$log")" = 1
      grep -Eq '^ *dvanqq +:.*WALL *\( *1 calls?\)' "$log"
    done
    echo "PASS: diagnostic stage exit on both carbon controls; not full PH convergence" | tee "$evidence/stage-smoke.log"
    exit 0
  fi
  cp "$a/$dyn" "$evidence/$label-original.dyn"
  cp "$b/$dyn" "$evidence/$label-candidate.dyn"
  python "$repo/research/dvanqq/compare_physical.py" "$a" "$b" "$dyn" | tee -a "$evidence/physical.log"
done

if [[ "${QE_COVERAGE:-0}" == 1 ]]; then
  for label in original candidate; do
    dest="$out/cov-$label"
    mapfile -t counters < <(find "$out/counters-$label" -name "*$coverage_name*.gcda")
    test "${#counters[@]}" = 1
    cp "${counters[0]}" "$dest/"
    (cd "$dest"; gcov -b -c -j ./*.gcno)
    mapfile -t reports < <(find "$dest" -name '*.gcov.json.gz')
    test "${#reports[@]}" = 1
    cp "${reports[0]}" "$evidence/coverage-$label/"
  done
  # Persist both raw reports before scoring either one.
  for label in original candidate; do
    python "$repo/research/dvanqq/qa/fortran_crap.py" "$evidence/coverage-$label/$coverage_name" "$evidence/coverage-$label/$coverage_name.gcov.json.gz" "$coverage_target" "$coverage_proc" | tee "$evidence/coverage-$label/crap.json"
  done
  if [[ "$mode" == upstream-overlap ]] && grep -q '^   SUBROUTINE prepare_overlap_cache(' "$evidence/coverage-candidate/$coverage_name"; then
    python "$repo/research/dvanqq/qa/fortran_crap.py" "$evidence/coverage-candidate/$coverage_name" "$evidence/coverage-candidate/$coverage_name.gcov.json.gz" "$coverage_target" prepare_overlap_cache | tee "$evidence/coverage-candidate/crap-cache.json"
  fi
fi
