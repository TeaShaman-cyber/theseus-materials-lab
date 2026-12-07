# Upstream-oriented incdrhous contraction

Pinned QE develop 61569eb480231b649c47f631df9c5c83537df461. Independent incremental patch on v2: replace only the nested band ZAXPY accumulation in PHonon/PH/incdrhous.f90 with ZGEMM('N','T'). Preserve zero padding, occupied band extent, MPI sum, FFT, addusdbec, and all other physics. No complex conjugation of ps1, no change to physical inputs. Source SHA256 verified by generator. Do not mix with dielectric-only pruning.

Exact identity: D[G,i] = sum_j P[i,j] E[G,j] = (E P^T)[G,i]. Wolfram symbolic 3x4 by 2x4 check returned a zero 3x2 difference and False for equality with conjugate transpose. BandContraction.lean compiled with Lean 4.28.0; print axioms [propext], no sorry. It proves exact algebraic sequential accumulation with associativity, additive identities and commuting scalar multiplication; does not formalize BLAS, floating-point, pointer aliases, compiler, MPI or FFT behavior. Repo Search discovery DEGRADED (55 corpora, zero unavailable); exact targeted graph FOUND request 5d12f0ccd39c46fb86f2cdb02f71579a, Kusto internal edge to blockOfRows, context FOUND request fb7531156009472da242e095954a2f68, Layerbase DuckDB backend (database engine confirmed by list_databases), source anthropic-3sum-apsp revision e1a4e6508154ea59f030480661590a9fe3018011, Corollary40.lean:93-103. That integer block lemma motivates structure, not a proof of complex floating-point correctness.

Native run 47893146586 at 73ad1df: all five cases passed, including zero local plane waves, zero occupied bands, rectangular occupied subset, padding, complex coefficients. Largest synthetic case npwq=17400, nbnd=240, nocc=240: 0.907881 -> 0.155582 s, 5.835x, normalized maximum difference 4.03611e-15, best of three single-thread timings. Full QE physical comparison in same run initially pending. No claim of full incdrhous/drho or solver speedup.

## Dependency investigation

Source-audited graph in dependencies.sql, read-only recursive CTE executed in existing Layerbase DuckDB 1.5. Six paths returned, including:
- drho -> compute_drhous -> incdrhous.
- drho -> iudrhous -> zstar_eu_us.
- drho -> addusddens_pulay -> becsumort -> zstar_eu_us.
- phescf -> solve_e -> dfpt_kernel.
- phescf -> dielec.
- phescf -> zstar_eu -> zstar_eu_us.

The latter branches are conditional. This is a bounded mixed call/dataflow graph, NOT an exhaustive whole-program analysis. It proves the listed direct dependencies from audited source; absence of a path does not prove a skip safe. drho also writes shared becsum and alphasum; further PAW, USPP, restart, noncollinear, Hubbard and electric-field dataflow audit required. LR_Modules/lr_addusddens.f90 distinguishes Sternheimer self-consistent augmentation from phonon-specific Pulay contributions. dfpt_kernels.f90 adds dbecsum_pulay only if allocated. For pure dielectric mode, evaluate a separately guarded experiment after tracing dependencies; no skip implemented.

Physics sources: Dal Corso, Phys Rev B 56 R11369 (1997), DOI 10.1103/PhysRevB.56.R11369 (ultrasoft DFPT accounts for position-dependent overlap and density augmentation); Hubbard-corrected DFPT, DOI 10.1103/PhysRevB.101.064305. These support separating displacement and electric-field response but do not validate removal of any QE stage. The OpenAI matrix exponent 9/4 work motivates structural exploration, not an algorithm used here.

For upstream: keep patches minimal and separate, share source-linked evidence, native and full physical tests, instrumented YAG stage timings. Further review includes independent original/v1/v2 regression, noncollinear counterpart, small-memory/rank cases and repeat representative native benchmarks. No upstream post yet.

## Semantic Evidence donor

Read-only review of TeaShaman-cyber/theseus-semantic-evidence at
187cd8cad3e31bdce2baac2b10b23b7d81031326: docs/qa.md, test_fusion_properties.py
and test_partition_cache_properties.py. Reuse scoped evidence, independent
oracle and explicit mutation disposition; do not import the CFG/SSA framework
or expand the research scope. Native Fortran CI now deliberately changes
T to C, negates GEMM alpha, and expands the occupied-band extent. Each must
compile and be rejected by the existing numerical oracle (STOP 1), not
merely fail to compile or time out. These are three targeted negative
controls, not general mutation coverage. The production QE patch is unchanged.

Full physical regression run 47893146586 and repeat 47893945392 both
completed successfully (native and physical jobs). First run: zero printed
frequency and pre-diagonalization differences for carbon US Gamma (6/133)
and nickel PAW finite-q (3/85). No full-YAG timing yet for incdrhous.
