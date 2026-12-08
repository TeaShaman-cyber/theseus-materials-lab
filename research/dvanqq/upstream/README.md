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

## Parallel qualification: Pulay factor and Sternheimer

Both patches target pristine official QE 209587e independently. Pulay
uses the validated factorized kernel instead of the earlier cache-only
patch; preserves explicit omega import and qvan2 ABI. Sternheimer
retains upstream real-space okvan correction and constrained-DFPT
code; explicitly disables cache reuse for cDFPT. Guard fixture extends
22 to 23 cases per CPU/GPU-macro configuration. Actual GPU computations
and constrained-DFPT physical regressions are not asserted.
Source hashes and exact regeneration are checked before compilation.
Separate normal and instrumented physical jobs run for both candidates
with fail-fast disabled, no shared mutable solver data. Coverage is
procedure-specific, not whole Fortran. No large runs are duplicated.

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

## Direct dvanqq YAG stage comparison

The diagnostic benchmark uses pristine official QE 209587e for the
control, and only the independent grouped dvanqq patch for the candidate.
Both builds contain an identical, source-hash-bound phq_init hook
after the return from dvanqq, before drho: print the completed stage
clock and marker, then finalize MPI and stop. No full PH result or
dielectric convergence is asserted. The existing carbon input checks
both diagnostic exits before the large workload. The same converged
YAG SCF scratch is copied to each arm; 4 MPI ranks, OMP/BLAS threads 1,
identical pseudopotentials and physical input. The original stage has a
bounded deadline; a timeout or nonzero exit is not accepted. The
receipt requires one marker, one positive stage timer, exit 0 and no
remaining observed ranks. Prior uninstrumented full C/Ni/spinor physical
tests and native FP128 witnesses remain separate correctness evidence.
