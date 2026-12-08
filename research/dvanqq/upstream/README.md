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

## Matched real-workload attribution

The separate incdrhous-yag branch uses the verified common grouped
dvanqq and atom-cache Pulay patches identically in both official QE
209587e builds. Only the standalone incdrhous patch differs between
arms. The existing incdrhous clock is printed in both arms using an
identical diagnostic change. The workflow retains common and complete
candidate source diffs, and checks common diffs for exact equality.
The matched YAG SCF is copied for both runs; four MPI ranks, one BLAS
and OpenMP thread each. The report rejects incomplete responses or
unmatched/absent procedure call counts. This measures marginal
contribution in the stated common background, not a fully pristine
YAG speedup or a factorial interaction study. No upstream dependency
on the common patches is proposed; pristine independent C/Ni tests
were already accepted in run 48156516726.
