# Rust/Lean projection of addusddens_pulay (research only)

Source: QE develop 61569eb480231b649c47f631df9c5c83537df461,
PHonon/PH/addusddens_pulay.f90:166–219. For each projector/atom term t
and spin/perturbation, let S(G,t) be the existing complex structure
factor times qgm, Z(t) the existing zsum including alpha terms only
when the displacement threshold is met, and W_k(t)=fact*bb*u_k
when the same threshold is met, else zero. Then

    aux(G) = sum_t S(G,t)*Z(t) + sum_k qpg(k,G)*sum_t S(G,t)*W_k(t).

Prepared coefficients are independent of G and can be reused across
G tiles; qpg is real and fact=-i*tpiba. PAW becsumort retains Z(t),
not the factored auxiliary density. Preserve original complex
displacements, the >=1e-12 sum-of-magnitudes mask, spin/perturbation
lanes and species/projector mapping. Rust models one lane and a supplied
S row, not qvan2, MPI, FFT, or QE state. No Rust dependency for QE.
Potential implementation: pack S in bounded tiles, Z and W as
columns; compare dense GEMM vs sparse displacement coefficients.
Four contractions may be more expensive than the original in sparse
cases; no performance claim until native measurements.

Repo Search evidence: Finset.mul_sum FOUND across 55 corpora, zero
unavailable. Exact context request 896f73d55c164d6492950526d01a58bd,
anthropic-eth, revision 16a5ce41304fcdaea4e0be7c132e1c361dc26da5,
proof/rates/ClauseBound/ParityChecks/Approx.lean:97–111 uses
Finset.mul_sum and sum_add_distrib. Structural analogy, not a proof of
QE. Local Factor.lean proves distributivity over a finite list with
explicit assumptions; Lean 4.28 reports no axioms. The Rust fixture
checks 420 small integral complex cases, 5 floating-point batches,
threshold boundary, and coefficient reuse for 257 G rows. Rust 1.75,
debug and/or optimized test receipts; exact small integers are
representable in f64. Tolerances are for test data, not a global FP64 bound.

Reproduce: rustc --edition=2021 --test -D warnings -O projection.rs -o /tmp/pulay-test
then /tmp/pulay-test. lean Factor.lean. No new packages on exe.dev.

## Native alternatives and atom-major candidate

Pinned source SHA256 92775e30842e7326647901ad4a7399846f44dad450b16be7198dfaffd90e2d08. The extracted original loop and dense/hybrid candidates ran in the isolated ChatGPT Linux container after GitHub Actions run 47900217988 at 532327c reported startup_failure (no job). Exact transferred three-way harness SHA256 54b8d87a26c7998c3193435422b85f158ffd69708e76c8d449045ca5c9305af2. GFortran 14.2.0, existing OpenBLAS from opencv_python.libs (libopenblasp-r0-59ffcd50.3.15.so), 1 thread, -O2 -g -fcheck=bounds -fopenmp. No installs on exe.dev. All seven cases passed, both aux and entire PAW state compared. Relative max threshold 1e-11, PAW absolute threshold 1e-14. Best of two timings; not a controlled full solver benchmark.

For the atom-major experiment, cache the phase and active alpha(G,ipert) once per atom. Preserve threshold, ZAXPY, PAW zsum, qgm and FFT; reorder summands, so no bitwise-equivalence claim. The exact cached.inc SHA256 ee27c42166d12068eac4b71abd36f6911a4d2e5b54a79f56b55740bf0b7b400b matches local native body. Four-way local harness SHA256 7c0dd32b822985e226f1dc9c25ae3a21f8794ef3deef9ec8aa41ef2b7c82b182; case 7-only SHA256 3895837cfc1ce33a59a62d7c190af9f07c9f5c4e63199eb0d6375703549ac465. First bounded run stopped during case 7; separate case 7 passed. No claim of single uninterrupted four-way run. All seven cases independently passed. Candidate results:

|case|nat|G|active fraction (fixture target)|original s|dense s|hybrid s|atom-cache s|atom-cache ratio|atom-cache error|
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|1|5|257|.25|.000067|.000096|.000119|.000044|1.518|2.6958e-18|
|2|5|257|0|.000038|.000092|.000048|.000020|1.903|2.7450e-18|
|3|80|2049|.02|.148747|.233057|.173841|.064004|2.324|5.9953e-15|
|4|80|2049|.25|.252623|.234440|.404993|.132247|1.910|4.4464e-15|
|5|80|2049|1|.612963|.250449|1.088251|.359169|1.707|6.2373e-15|
|6|80|8193|.02|.649344|1.006641|.731393|.348194|1.865|5.9953e-15|
|7|80|8193|1|2.484699|1.066599|4.643585|1.591100|1.562|7.0920e-15|

Dense wins at full density; hybrid did not beat original on these cases. No universal crossover or YAG mask density claim. Select atom-cache for first physical validation: simpler and favorable in both measured regimes. Extra complex storage vs original alpha/sk arrays: ngm*npe*16 bytes, e.g. ~6.0 MiB at 49204 G and npe=8, plus logical mask. Real npe can be larger. No additional persistent data. Generated atom-cache.patch preserves existing upstream compute_auxiliary clock call (not a speed claim from stubbed clocks). It is not yet a full QE build result. Physical comparison mode pulay compares v2+incdrhous with same plus atom-cache, using existing controls. No upstream submission.

## Active update fusion (experimental branch)

Real matched YAG still spends 943.361 seconds in the cached Pulay
contraction, out of 1011.613 seconds for 30 Pulay batches. The cached
kernel currently updates aux once for the displacement contribution and
again through ZAXPY for zsum. For active displacements, use distributivity
to replace a += b*c*s; a += z*s by a += (z+b*c)*s. This removes one
complex multiplication and a separate read/write traversal of aux per
active lane. Inactive lanes keep the original ZAXPY; PAW zsum, displacement
threshold, phase, qgm and FFT remain unchanged. The change is exact over
complex arithmetic, not bitwise in FP64. Repo Search context
anthropic-eth::lean:ClauseBound.ParityChecks.Approx.compute
(commit 16a5ce41304fcdaea4e0be7c132e1c361dc26da5, Approx.lean:97-111)
reuses mul_add and finite sum distributivity; structural precedent,
not proof of floating point accuracy. Existing native 7-case fixture now
compares original, dense, hybrid, cached and fused against the exact
upstream loop and complete PAW state, same threshold. Performance of
fused vs cached must be established before choosing a QE patch.

## Atom-local factored contraction and independent precision witness

Donor: Semantic Evidence PR #20, merged 57662f543b16, specifically
memory_prefix.py: parent identity + sufficient observations, invocation-local
cache, finite-domain lifetime and bounded retained state. PR #21 at
ba65a63b7e6e uses width-qualified operations and explicit unknown state.
Transfer the design principle, not the Python replay implementation.

For a fixed atom a, spin s and perturbation p:
  A(G,s,p) += phase_a(G) * [ (Q_type Z_a)(G,s,p)
                         + alpha_a(G,p) * (Q_type B_a)(G,s) ].
Here Z is the original dbecsum + active alphasum*u (also exactly the
PAW coefficient assignment), B is fact*becsum, alpha is qpg dot u.
Inactive lanes omit the second term. Q columns are already contiguous
within the species by source construction. No packed phase*Q matrix.
One GEMM per atom, additional nspin columns only when an active lane exists.
B is independent of p. Further possible reuse across drho batches must
first establish lifetime of q, G grid, projector tables, geometry, and
becsum; no persistent cache added in this experiment.

FP64 research references:
- Jeannerod/Rump, Improved Error Bounds for Inner Products in Floating-Point
  Arithmetic, DOI 10.1137/120894488 (real inner products, assumptions).
- Brent/Percival/Zimmermann and the FMA extension, DOI 10.1090/mcom/3123:
  complex multiply error analysis; no underflow/overflow assumed.
- Ogita/Rump/Oishi, Accurate Sum and Dot Product, DOI 10.1137/030601818.
- Higham, Stability of a Method for Multiplying Complex Matrices with Three
  Real Matrix Multiplications, DOI 10.1137/0613043.
- Higham/Mary, Numerical Stability of Algorithms at Extreme Scale and Low
  Precisions, https://eprints.maths.manchester.ac.uk/2833/.
For classical real inner products with nearest rounding and no underflow
or overflow, |fl(x^T y)-x^T y| <= n*u*|x|^T|y|. Splitting each complex
output into two ordinary real sums of 2n terms gives the corresponding
conditional component bounds for that evaluation, not a certificate
of arbitrary vendor ZGEMM, MPI reductions, or the whole DFPT process.

New actual Fortran fixture compares six algorithms and eight cases,
including exact cancellation by paired identical Q columns with opposite
dbecsum and zero unpaired terms. The independent binary128 witness
samples first/middle/last G, all spin and perturbation lanes, evaluates
unfactored expression from identical FP64 input values and checks
absolute error divided by sum of uncancelled contribution magnitudes
(scale=0 requires exact zero); empirical 1e-12 threshold, not a theorem.
Full FP64 differential and PAW state checks remain. No claims of bitwise
equality, full-system error bound, or demonstrated performance yet.
Repo Search query "roundoff floating point error bound" covered 55 corpora,
0 unavailable, returned weak candidates, no applicable FP theorem identified.
Native compilation delegated to Actions because gfortran absent on exe.dev.

Preceding fused benchmark run 48038327590 all 7 PASS: cached -> fused
large sparse 0.280331 -> 0.272961 s (1.027x), dense 1.589130 -> 1.280663 s
(1.241x); max normalized differential 8.0864e-15. Dense all-term GEMM
still faster in dense fixture. No general winner assumed.

## QE integration: factor vs previous cache

Run 48039601989 completed all 8 native cases and 48 per-case/variant
sampled binary128 witnesses. Factor max scaled error 1.45006e-16
(on samples; not a universal bound), full FP64 differential maximum
8.7729e-15. Dense 80-atom G8193 original 1.957617s, cache 1.251586s,
fusion 1.022887s, factor 0.147547s (13.268x vs original, 8.482x vs cache).
Sparse case factor 0.123366s vs cache 0.271488s; small all-inactive case
factor slower than cache (0.000028 vs 0.000020s).
Previous matched YAG candidate with cache converged in run 48038162614,
5 iterations, residual 2.200e-13, diagonal epsilon 3.684395048.
The restart branch succeeded without exercising native restart.

Generate direct atom-factor.patch and cache-to-factor.patch from
SHA-bound old source; both paths produce identical Fortran source.
Use the exact tested factored body, with empty GEMM dimension guard
and QE errore for invalid species contiguity. Scope the existing
previously unbalanced compute_auxiliary clock to the entire contraction
(one start and stop). Actual independent trace markers remain comparable.
The fixture is not the full implementation; complete build and physical
regression are required. No cross-batch cache. Additional result and
coefficient arrays bounded by local G count, lanes, projector entries.
Matched comparison holds dvanqq v2 and incdrhous fixed, changing
only Pulay cache to atom factor, same SCF scratch, 4 MPI ranks,
OMP/OpenBLAS one thread, internal 5400s + 900s grace per variant,
staged evidence uploads. No upstream submission yet.
