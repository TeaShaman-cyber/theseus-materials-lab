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
