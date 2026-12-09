# Independent Quantum ESPRESSO upstream candidates (draft)
Official GitLab develop read 2026-12-07:
083f60e1ea5d85c19f0621e6040d5aab460028e9. GitHub mirror develop was
61569eb480231b649c47f631df9c5c83537df461. Three exact upstream files
retrieved by pinned GitLab API revision; source.sha256 binds base files.
Only differences in target source: qvan2 now takes omega explicitly,
and addusddens_pulay imports omega. Rebased by preserving those changes
on the previous verified candidates. All three apply cleanly to the
current exact files; incdrhous patch is byte-identical to earlier patch.
No full build of new base yet.

| Candidate | Scope | Prior evidence |
|---|---|---|
| incdrhous.patch | Independent 5-line addition, 3-line deletion; ZGEMM N,T | Native speedup 5.835x in largest fixture, normalized error 4.04e-15, physical controls, 3 targeted mutants rejected, advisory CRAP |
| dvanqq.patch | v1 and v2 squashed into one self-contained diff | Native comparisons, physical controls, matched traced YAG v1 390.579s vs v2 248.656s (one run, 1.571x) |
| addusddens_pulay.patch | Independent atom-major phase and displacement cache | Native 7-case PASS; 2.016x sparse and 1.757x dense 80-atom G8193 fixtures; matched physical controls on previous base |

Prior evidence links:
- https://github.com/TeaShaman-cyber/theseus-materials-lab/actions/runs/47896674905
- https://github.com/TeaShaman-cyber/theseus-materials-lab/actions/runs/47898944067
- https://github.com/TeaShaman-cyber/theseus-materials-lab/actions/runs/47877558577
- https://github.com/TeaShaman-cyber/theseus-materials-lab/actions/runs/47904054424

New matrix compares pristine pinned official GitLab QE against each patch
independently, not against a stack of local optimizations. Source identities
verified before patching; identical SCF scratch for each pair, existing
US carbon Gamma and PAW nickel finite-q physical oracle. Full noncollinear,
restart and end-to-end YAG convergence remain unverified. Pulay changes
summation order and adds ngm*npe complex scratch; no bitwise-equivalence
or universal acceleration claim. dvanqq grouping is not a new asymptotic
matrix multiplication algorithm. No upstream submission or merge yet.

## Current readiness refresh

Official GitLab develop 209587e2908406990d24ba7b706f5ce3988827cd checked
2026-12-08. All three SHA-256-bound input files unchanged from prior
official develop; all three independent patches apply cleanly. The
previous independent build/physical controls at 083f60e are verified
run 47918968835, not a new-base build. Only incdrhous is being requalified
in this branch, with separate normal/coverage builds and a native
binary128 sample oracle on six cases (including near cancellation).
The production patch is unchanged. Current-build receipts pending.

Upstream issue https://gitlab.com/QEF/q-e/-/work_items/919 is open with
no notes at readback. This is a proposal, not an accepted MR.
Prior isolated native speedup is not an isolated YAG total speedup.
The completed later YAG runs validate a combined stack, not this
patch alone. Unsupported backend configurations, independent real-workload
attribution, review and current-revision gates remain explicit.
The Pulay patch in this directory is the earlier cache-only candidate,
not the newer factorized implementation; overlap has not yet been
rebased and qualified against official GitLab develop.
## Maintainability evidence: distinguish CRAP from its compiler proxies

The original Savoia/Evans CRAP1 (2007) uses basis-path coverage.
Our Fortran adapter pairs Lizard source CCN with GCC compiler-branch
coverage; that is an advisory proxy, not a basis-path measurement.
Reference: https://www.artima.com/weblogs/viewpost.jsp?thread=210575
and https://testing.googleblog.com/2011/02/this-code-is-crap.html .
GCC branch attribution caveats:
https://gcc.gnu.org/onlinedocs/gcc-13.2.0/gcc/Invoking-Gcov.html .

Keep the original coverage/crap fields and raw source/gcov hashes.
The report additionally names crap_compiler_branch, line_coverage,
crap_line, unique reported line counts, and the branch counts on
source lines starting with allocate/deallocate/end subroutine.
The last category is line attribution only, not a classification of
compiler-generated or infeasible CFG edges. No edges are removed.
Canonical CRAP1, basis-path coverage and source-decision coverage
are unknown (null), not zero. Line-based CRAP is sensitivity evidence,
not a replacement gate. Compare like procedures with the same test
scope and toolchain. Investigate actual source decisions, memory bounds,
allocation/lifetime, concurrency, numerical contracts and physical
fallbacks. Do not introduce needless recovery code or split routines
only to improve a metric. No Sonar gate or numerical tolerance is relaxed.

Replay of dvanqq official coverage artifact 48164820720:
CCN 49 -> 57; compiler branches 215/372 -> 303/530;
compiler branch proxy 229.4938 -> 312.2699; line hits
116/137 -> 146/166; line proxy 57.6475 -> 62.6822;
memory-lifecycle-line branches 101/202 -> 164/328.
The 126 of 158 extra branch records associated with these source
lines are evidence of denominator confounding, not proof that all
these edges are compiler-only. Review the real source complexity.

## dvanqq final review: exact standalone patch

Production patch SHA256 06860fe5bbd2232e06d58075b1e813d8e92731409e7c80cb6bbc85ed62f0cfa0.
Official develop 209587e2908406990d24ba7b706f5ce3988827cd;
source identity unchanged across the following experiments. Preserve
the original spin-dependent int1/int4 contraction, MPI reduction and
symmetry handling. For int2/int5, pack nine Cartesian monomials times
conjugated atom-local potential/phase into A, pack augmentation Q times
partner phase into B, and accumulate A B using ZGEMM('N','N').
Groups of four projector pairs share A; G tiles contain at most 256
vectors. Tail groups/tiles, empty local dimensions and species subsets
are covered. No conjugate transpose is implied by the pre-conjugated A.
Packing loops write disjoint rows/columns per OpenMP iteration;
ZGEMM runs after each parallel region. All new arrays are local and
deallocated per species, no persistent cache. Floating-point addition
is reordered; exact algebra is not a bitwise or universal FP64 proof.
GPU and arbitrary extreme dimensions are not established.

Evidence (immutable revisions and archived CI logs):
- 48164241227 and 48164820720: actual original vs candidate extracted
  kernel; 9 cases each OMP1/2, largest 10.6–12.7x across repeated runs.
- 48165658766: independent binary128 witnesses for int1/2/4/5,
  1512 sampled values across the two thread counts, max scaled
  error 4.49731e-16; three compiled wrong conjugation/phase/sign
  mutants rejected numerically.
- 48164820720: separate normal and instrumented complete official
  QE C USPP Gamma / Ni PAW finite-q physical controls, zero printed deltas.
- 48172461625: Ni noncollinear/SOC physical regression, three
  frequencies and 109 matrix values unchanged at printed precision.
- 48188218721, head 1eb52f2896701bd1c569ef0f14ef8d22e8a8cec5:
  matched 80-atom YAG, pristine official vs patch alone, identical
  common diagnostic exit after dvanqq before drho. 2866.84 -> 446.85 s
  (6.415665x, one paired run); both exit0 with one completion marker,
  no remaining observed ranks. Common diagnostic patches identical.
  This is the completed stage, NOT full DFPT or dielectric convergence.
  Sampled rank RSS sum 2546832 -> 2618728 KiB (+2.82%), may double-count
  shared pages; max sampled rank RSS 637136 -> 654944 KiB. No exact peak
  or universal memory bound asserted.
- Source CCN 49 -> 57, compiler branch proxy 229.49 -> 312.27,
  line proxy 57.65 -> 62.68; canonical CRAP1 unknown. Compiler branch
  attribution and source-level risk audit in issue #24. Do not waive
  complexity review or alter solver merely to improve proxy.
- Illustrative scratch at nat_l80, nb48, local G49204, nh18, group4,
  tile256: 11.68 MiB new explicit arrays per rank, net 10.93 MiB
  after removing sk, excluding implicit temporaries/allocator overhead.

The diagnostic runner and its 3 tests remain at the stage benchmark
revision above rather than duplicating a long run in final-review CI.
The separate research branches retain original logs and provenance.
Final review PR measures supported Python QA code; Fortran is assessed
through the native builds, numerical witnesses, mutation and source
audit. No change to production patch or numerical tolerance.

## Pulay factor candidate: standalone official transfer

Official develop 209587e2908406990d24ba7b706f5ce3988827cd;
patch SHA256 4f5ec6a2516f320a2fe2388b02f6c4f1f5260ebec3e132918ce100ba66c9b47d.
This is the factorized atom-local GEMM patch, not the earlier
atom-cache-only proposal. Preserve the FP64 displacement activity
threshold, PAW becsumort side effect, species-specific contiguous Q
columns, complex phases and downstream inverse FFT. Factor the common
atom phase outside the projector sum and use the mode-independent
becsum coefficient once for all active perturbations. No persistent
cache. For inactive modes the alpha vector is not read. Empty GEMM
dimensions are guarded and the upstream species ordering invariant is
checked via the normal QE error handler. See the exact-source audit
in issue #24 comment 7532879616.

- Native evidence 48039601989: eight cases including all-zero
  displacements and cancellation, binary128 sampled oracle; largest
  dense extracted kernel 1.957617 -> 0.147547 s (13.27x), not solver
  speedup. Native mutation campaign 48115731310.
- Real YAG run 48061519918 at 3519899: common earlier grouped dvanqq,
  incdrhous and atom-cache background, factor replaces atom cache.
  Both converge in five iterations, same printed tensor diagonal
  3.684395141. Monitored elapsed 3814.539 -> 3152.791 s (17.35% less).
  Pulay stage 868.622 -> 226.648 s; contraction 808.289 -> 170.453 s.
  This is a marginal contribution relative to atom cache on the
  earlier mirror, NOT a pristine full-QE speedup on official develop.
- Exact original contraction between anchors and factored.inc are
  identical between the earlier campaign and current official transfer,
  except the production error handler and empty-GEMM guard. Actual
  standalone official C/Ni tests (normal and coverage) passed in
  48166543079; official spinor test passed in 48172461625.
- CCN26->36; compiler branch proxy70.36->127.41; line proxy26->36.01.
  The two unexecuted reported lines were reviewed against actual
  upstream species construction and all-zero displacement oracle.
  Canonical CRAP1 is unknown. Illustrative new scratch 6.03 MiB per
  rank, net4.53 MiB at local G49204, entries378, npe3, spin1;
  excludes implicit temporaries, not measured RSS.
  GPU execution and universal size bounds not established.

The exact official generator is exercised under Research QA, with the
source hash gate and byte-identical patch regeneration. Prior physical
and large-workload evidence is preserved, not repeated solely for
coverage. No numerical tolerance change.

## Sternheimer overlap reuse: independent official candidate

Patch SHA256 fcedb832888ebc5fe98c513b8cd0697fb558c72a7da6ab7fa004fb8e19070774.
Official develop 209587e2908406990d24ba7b706f5ce3988827cd.
Reuse W=S E and B=V^H E immediately after orthogonalize, before the
initial guess overwrites dpsi. Keep the existing reduced coefficients
and update becp as B*ps. Original external ch_psi_all ABI remains.
Cache lifetime is one CG solve, no persistent/global state. A collective
guard restricts it to the tested CPU collinear insulating Gamma-q path,
ordinary k storage, single band group, US/PAW, matching occupied extent
and a 128 MiB explicit per-rank cache budget. GPU macros, real space,
hybrid, Hubbard, time reversal, metallic occupation, noncollinear and
constrained DFPT fall back. The official cDFPT guard is more restrictive
than the earlier mirror prototype.

- Native 48092767508: four-rank extracted algebra, binary128 reference
  (explicit rank-ordered quad reduction), largest 4.037x amortized over
  35 calls, setup 2.019737 s, 63.73 MiB/rank, max scaled error 7.47e-15.
- Matched full YAG 48113067924 on earlier mirror candidate: both five
  iterations and identical printed epsilon diagonal 3.684395058.
  PHONON 2501.37 -> 2313.63 s (7.51% less), ch_psi_all_k 354.57 ->
  165.08 s (2.15x), calbec calls 527 -> 150. One pair on common earlier
  optimized background; not a new whole-solver timing for official patch.
- Official transfer: extracted guard fixture 23 cases in each CPU,
  OpenACC-macro and CUDA-macro build (69 total); no actual GPU execution.
  Actual ordinary and instrumented independent C/Ni comparisons
  48284511458 and original successful overlap coverage job 48166543079:
  zero printed deltas, cache active on carbon, absent on finite-q Ni.
  Spinor compatibility 48172461625 passed with cache disabled.
- Source CCN of sternheimer_kernel 23->24, compiler branch proxy
  108.31->112.15, line proxy 23.47->24.43. Separate helper CCN25,
  line proxy25, compiler branch proxy74.88. Canonical CRAP1 unknown.
  Existing source-level guard audit retained; no metric waiver.
- Exact official source hashes and three-file regeneration checked.
  The source generator reads one known source name on stdin; it cannot
  open a caller-selected path. Prior tested production patch unchanged.
  Final ordinary regression and supported-code QA gates run independently
  of all other optimizations. No full YAG repeat for the previous
  prototype measurement; official performance scope remains limited.

## Joint effect: all four submitted patches versus pristine QE

This experiment compares the pinned official revision 209587e with the
exact four submitted patches (!3064, !3065, !3067, !3070) applied together.
No stage-exit diagnostic or earlier cache-only patch is added. Only six
source files may change. The original source hashes are checked and
the concatenated patch is retained. The same runner builds both PH
binaries, runs small complete C and Ni regressions, and prepares one
common converged 80-atom YAG SCF scratch. Both full PH workloads run
with four MPI ranks, one OMP and BLAS thread, identical decks and
solver deadline (10800 s plus 600 s outer grace). A completed candidate
is required before the pristine run. The job limit is 350 minutes;
a timeout is an incomplete result, never extrapolated to a speedup.
The established dielectric comparison tolerances remain 1e-7 absolute
and 1e-8 relative. The paired receipt additionally requires finite tensor
values, successful solver and monitor exit, no remaining observed ranks,
and finite positive monitored elapsed times. Single paired measurement,
candidate first; no inference of universal speedup or individual
attribution from the joint result. Existing raw clocks and memory
samples are preserved for later analysis.
