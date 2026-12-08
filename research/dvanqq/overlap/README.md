# Lifetime-qualified overlap-weighted valence basis

Source revision 61569eb480231b649c47f631df9c5c83537df461.
Motivation and exact small pilot: Materials Lab #24 comment 7521287902.
Math Lab #241 pilot 3 and 6: retain shared evaluation identity;
conditional FP64 reduction bounds, not vendor BLAS certification.

## Source lifetime audit

- LR_Modules/response_kernels.f90:155–204 selects k/q, reads E (evq,
  possibly alias of evc) and initializes vkb; 206–260 forms each RHS,
  orthogonalizes, reads the initial guess, calls cgsolve_all.
- LR_Modules/cgsolve_all.f90:124–154 sets band-group ownership and
  disables inner h_psi band-group splitting; 154 and 248 call ch_psi,
  with varying active columns; 320–end restores band-group setting.
- LR_Modules/ch_psi_all.f90:102–103 applies H and S, 150–244 forms
  E^H Sh, intra-bgrp reduction, E times coefficients, calbec and S again.
- PW/src/s_psi.f90:275–361 uses V, block Q (qq_at), and previously
  computed becp. It applies S=I+V Q V^H for the collinear k-point path.
  Q is real; Hermitian symmetry must be verified for bilateral variant.
- The narrow candidate lifetime is one explicit CG invocation after
  RHS orthogonalization; do not key a persistent cache by ik alone.
  Audit all transitive writes/aliases and becp side effects before
  production implementation. E/vkb may be refreshed at every k/q;
  do not infer cross-perturbation or cross-SCF validity.
  Keep gamma-only, real-space, noncollinear, offloaded and hybrid paths
  out of the first implementation until qualified.

## Two variants

Existing projection is alpha S E (E^H Sh).
Left-only: precompute W=SE, reuse the existing computed Sh, return
alpha W(E^H Sh). No Hermitian assumption for the exact identity.
Bilateral: alpha W(W^H h) if S is Hermitian. Both remove the second
overlap application. Keep initial Sh for H-eS in both cases.
Left-only is preferred if comparable timing: fewer new numerical
assumptions, shared right-hand contraction with baseline. Audit
actual alpha scaling placement; fixture fixes alpha=1.
Use explicit ownership (per solve), no global persistent cache.

## Native experiment

Standalone model, not extracted QE. Distributed local rows and
MPI allreduce on projector overlaps and occupied-state products.
OpenBLAS ZGEMM; positive Hermitian real block Q, complex synthetic
V/E/h, padded rows; small two-rank and four-rank full comparison.
The largest case n=17400 local, k=m=240, r=960 is a proxy, not
observed exact QE rank shape. Q blocks 32x18 and 48x8 model species
projector counts; dense block copies are fixture implementation.
Timings exclude common Sh; W setup separately; best of 3 rotated
orders, max rank wall per call, amortization over 35 calls
(527 ch_psi calls / 15 CG invocations inferred from YAG).
No total solve_e speed claim. Compare all FP64 elements, independent
binary128 scalar/vector reference on middle column across all rows,
relative max error (not cancellation-safe worst-case bound).
Negative controls: wrong adjoint must fail numerical oracle, changed
E must invalidate stale W. Native MPI_COMPLEX32 required and checked
for 32-byte width; no full IEEE or vendor BLAS proof.
No local compiler on exe.dev; runner owns compilation and testing.
No upstream mutation.
