# Experimental BLAS-3 optimization of Quantum ESPRESSO dvanqq

This is a research candidate, not an accepted QE change. See Materials Lab #24; the YAG dielectric calculation remains separately tracked in #6. No upstream submission yet.

## Evidence and scope

Recovered Codespaces archive SHA256 eb12590ea9e9246381bf23b7796cdd1b99f2599235fb53d9d1d994722e2f7a70: all 32 automatic GDB samples include dvanqq. Last output was still at representation 240 after 18m22s; workspace shutdown preceded final solver status. This is a sampled hot stage, not a proven deadlock or crash.

Target: QE develop commit 61569eb480231b649c47f631df9c5c83537df461, PHonon/PH/dvanqq.f90. It retains the FIXME about ZGEMM and performs 128-G-vector tiled ZGEMV. The patch is derived from QE's GPL-covered code and retains that upstream licensing. Source: https://github.com/QEF/q-e/blob/61569eb480231b649c47f631df9c5c83537df461/PHonon/PH/dvanqq.f90 .

## Algebra

For fixed augmentation species and projector pair, let a label moving atoms and b label augmentation atoms, k = G+q. Define
- A[(a,r),G] = conjugate(vlocq[G,type(a)] * phase[G,a]) * monomial_r(k), r=1..9, ordered x,y,z,xx,xy,xz,yy,yz,zz;
- B[G,b] = qgmq[G] * phase[G,b];
- Z[(a,r),b] = sum_G A[(a,r),G] B[G,b].

The current loop computes nine entries of Z for each a,b using GEMV. The candidate builds A once per G tile and projector pair, B once per tile and partner, accumulates Z with ZGEMM, then applies the unchanged complex phase factors, scaling and 9-element symmetric scatter into int2/int5. The conjugation is in A, not in BLAS. The separate int1/int4 contraction still uses qgm (not qgmq), and the MPI reductions, qvan2 and other paths remain intact. This is equality in exact arithmetic, not bitwise equivalence in floating-point. Summation order changes.

With 80 moving atoms, 48 partners and 256 G vectors per tile, A/B/Z scratch totals 3,698,688 bytes per rank (3.53 MiB), independent of the total G count. A is still recomputed across different projector pairs; not yet a cross-pair caching optimization. This reduces repeated packing work but does not reduce the classical multiplication's asymptotic arithmetic count. Fortran memory order, thread scaling, cache packing, allocation and real QE end-to-end effects require measurement.

Repo Search: structural discovery DEGRADED (one recovered lexical timeout, 54 corpora), targeted Matrix.mul_apply FOUND, 54 corpora, zero unavailable. Exact context of anthropic-3sum-apsp, ThreeSumApsp.Corollary40.mul_apply_eq_blockOfRows_mul, source commit e1a4e6508154ea59f030480661590a9fe3018011, Corollary40.lean:93–103, supports row-block decomposition over integers; it is not a floating-point or QE proof. The actual complex identity follows directly by expanding the finite sum. OpenAI Nov 24 2026 matrix exponent manuscript (https://github.com/openai/math/tree/main/preprints/The-matrix-multiplication-exponent-is-nine-fourths-November-24-2026) motivated exploring matrix structure; no new asymptotic algorithm used.

## Reproduce

    curl -fsSL https://raw.githubusercontent.com/QEF/q-e/61569eb480231b649c47f631df9c5c83537df461/PHonon/PH/dvanqq.f90 -o /tmp/dvanqq.f90
    python3 research/dvanqq/make_patch.py /tmp/dvanqq.f90 > /tmp/dvanqq.patch
    # In a clean checkout of the exact upstream revision:
    git apply --check /tmp/dvanqq.patch
    git apply /tmp/dvanqq.patch

The generator rejects unexpected source hashes. The committed patch contains original upstream context/whitespace; do not strip it. No full QE compilation or physical regression yet.

With NumPy 1.26.4 on exe.dev, single thread, execute:

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B research/dvanqq/benchmark.py
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B -c 'import sys; sys.path.insert(0,"research/dvanqq"); from benchmark import case; print(case(80,48,49204,True,17))'

Synthetic complex FP64, one projector pair; includes Gamma, non-Gamma and partial final G tiles. G count 49,204 approximates one quarter of 196,814 dense G vectors reported in YAG log, not a measured rank-local distribution. Reference and candidate NumPy contractions and postprocessed outputs checked. Observed timings: 80/48/2049: 0.522 vs 0.166 s; 80/48/49204: 20.086 vs 3.608 s, ratio 5.567, relative L2 9.54e-16. Single illustrative timing, not a fair native Fortran performance comparison; Python loop overhead and BLAS backend affect ratio. Random sk/B inputs are not QE wavefunctions or physical augmentation data. Atom subset indices, MPI, noncollinear spin, real QE tensor layouts and full solver integration are NOT yet runtime-validated.

Next: compile exact patched QE or an extracted Fortran harness, compare all affected integral tensors against original using identical inputs (Gamma/non-Gamma, selected atoms, noncollinear, MPI), benchmark native code with repeated timings/memory, and run dielectric/phonon regressions. Only then consider upstream review. Do not equate synthetic contraction agreement with dielectric tensor validation.

## Native extracted-loop regression (2026-12-07)

GitHub Actions run 47850494618, exact project commit 2f1d4275c581890969788f165091e1b3cb3a9b59. GFortran 13.3.0, OpenBLAS 0.3.26, bounds checks, OpenMP. The native harness extracts the actual integral-loop regions of both pinned source files into the same synthetic Fortran fixture. It checks all four tensors, 6 cases at 1 and 2 OpenMP threads, best of 3 timings. All passed. Largest case (80 atoms, two species, one projector/species, 49204 G vectors) 5.363617 vs 0.587719 s (1 thread), 4.243165 vs 0.474122 s (2 threads); worst normalized maximum error across all four tensors and cases approximately 1.04e-15. Fixture does not execute real qvan2, MPI reductions or noncollinear postprocessing. These are native extracted-loop timings, not full QE speedup. Single/two log SHA256 e2cdcf2d4abdf3fe27e566532b5fabbd22889392e854714efa59e3f73138773b / 816774d5e03b8ef88afab37257340d8c6330a8d74f713cf3e13e293af25db440.

The next workflow builds full original and patched QE at the same upstream revision on an ephemeral runner. It uses QE's own ph_base carbon US Gamma and nickel PAW finite-q fixtures, same converged SCF scratch copied before PH, 2 MPI ranks, and compares final frequencies and dynamical-matrix numeric data. Full QE run is not yet a verified result.

## Full QE physical regression PASS

Run 47859981376 (head 7b66f02b82a95562ccb0b0f1b849779ff9c544aa), exact pinned upstream develop commit. Two complete QE builds, identical converged SCF scratch for each original/candidate pair, 2 MPI ranks. Carbon US Gamma: 6 frequencies, 133 pre-diagonalization numeric values; nickel PAW finite-q: 3 frequencies, 85 pre-diagonalization values. Maximum absolute differences zero at printed output precision in both cases. Gauge-dependent eigenvectors excluded from comparison, retained in raw artifacts; negative controls reject true matrix changes and incomplete matrix blocks. This is not a bitwise equivalence claim or comprehensive QE coverage.

The next separate workflow dvanqq-yag.yml runs the original 80-atom YAG fixture from #6 on both complete binaries, following the small physical regressions in the same runner. SSSP 1.3.0 efficiency archive and exact three UPF MD5 checks, one cold-start SCF, copy the same wavefunctions before each PH run, 4 MPI ranks, separate 1500 s outer limits and original 1200 s QE internal limits. Candidate first to preserve its result even if original times out. A timeout is censored/incomplete evidence, not a successful speed ratio. Record dvanqq timing, exit, dielectric tensor and logs. No new optimization or physical input changes in the first patch. All large downloads/builds remain on disposable runner. No changes to the main #6 worktree or Codespace.
