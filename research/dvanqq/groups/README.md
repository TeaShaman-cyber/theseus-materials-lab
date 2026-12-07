# Incremental projector grouping (v2, experimental)

Separate branch based on v1 commit 405b830. Do not mix with the running v1 YAG benchmark. Reuse issue #24.

For each species and group of at most four projector pairs p, the first contraction is
Z[(a,r),(p,b)] = sum_G A[(a,r),G] B[G,(p,b)],
where A is independent of p and B contains Q_p(G+q) and the phase of b. Concatenating B columns preserves each output column in exact arithmetic. A is packed once per G tile and group, rather than once per pair; the phase for b is also shared. The separate effective-potential contraction still uses Q_p(G), and its operations and final scatter are retained. The source calls qvan2 exactly once for each required Q vector as before. No floating-point bitwise equivalence claimed.

Memory tradeoff: two caches of at most four full G vectors, plus 256-G A tile, B tile and C for at most four pairs. At 80 moving atoms, 48 partners and 49,204 local G, scratch 11.68 MiB vs 3.53 MiB in v1, excluding the existing arrays. Thus memory does grow linearly with G for Q cache, but not a full A matrix (about 540 MiB at that size); group count is bounded. An alternative tiled qvan2 needs a distinct evaluation, not part of this patch.

Reuse previous Repo Search block-multiplication identity: column concatenation is the transpose counterpart of row-block decomposition, and expanding each finite sum gives the same complex contraction. No new asymptotic algorithm. Native fixture compares actual v1 and v2 extracted loops, all four tensors, with group tails, non-Gamma and subset conditions, 1 and 2 OpenMP threads. Largest case uses 80 atoms, 8193 G and four projectors (10 pairs/species), not a full YAG simulation. Native test and speedup not yet verified.
