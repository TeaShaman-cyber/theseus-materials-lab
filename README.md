# Theseus Materials Lab

Reproducible materials, photonics and thermal-transport research.
Initial research question: can a solid-state transducer extract CPU heat
as optical energy and transport it to a remote sink?

Scientific coordination: [Theseus Research #154](https://github.com/TeaShaman-cyber/theseus-research/issues/154).

## Reproduce

Python 3.12; baseline model uses only the standard library. From repository root:

```sh
python3 -B -m unittest discover -s tests -v
python3 -B -m experiments.baseline
```

The reference is an idealized energy balance, not a material simulation or
proof of feasible cooling. It excludes parasitic heat, incoming photons,
current-dependent yield and entropy constraints. Negative results denote
heating, not cooling. The passive model assumes a full-view black enclosure.
The single-junction model assumes at most one guided photon per electron.

## Execution and evidence

- Git is canonical for source, small inputs, manifests and compact results.
- GitHub-hosted Linux runners execute QA/replay. External solver runs use
  provider-hosted services or separate opt-in jobs with explicit resource
  admission, timeouts, pinned inputs/dependencies and model/data hashes.
- Access surfaces and the current solver inventory are documented in
  [Research platforms and solver access](docs/research-platforms.md).
- Use runner temporary directories, no persistent heavy caches on exe.dev.
- Each substantial experiment records input identity, source revision,
  software versions, resource use, numerical tolerances, limitations and
  artifact owner/retention. CI artifacts expire after 7 days; archive only
  compact reproducible evidence needed for accepted conclusions.
- No paid compute or additional service accounts provisioned by bootstrap.
- Initial QA: pinned Ruff, branch coverage, unit tests, deterministic replay
  and whitespace. Mutation/fuzzing, type checking, solver-specific benchmark
  suites and independent model review are not yet accepted gates. Before any
  solver output supports a scientific conclusion, add a reference benchmark,
  energy-balance check and convergence evidence appropriate to that solver.
- Donor: Theseus Math Research Lab QA and Model Usage Lab CPU pilot.
  Research-line registry membership is a separate program-level decision.

## First research direction

Heat-to-photon transduction, spectral material properties and guided extraction.
External materials, optical, phonon-transport and device-simulation routes are
now available; discovery or authentication alone is not numerical validation.
Use them only for a bounded experiment with an independent reference. The
analytical baseline remains offline and does not require network access.

## Quality evidence

Issue #2 extends the baseline with advisory Radon/coverage CRAP, using branch
coverage when available and line coverage only for functions without branch
points. Missing or ambiguous function coverage remains UNKNOWN. Coverage
gate (90%) applies to materials_lab only; QA tooling and replay driver are
explicitly unmeasured, not credited as covered. The donor adapter and its
tests are reused from Math Research Lab commit
494917594716f2e44d6fbb1e24817c406403b056 (schema names preserved).
Sonar consumes the same coverage XML only after independent revision,
tree, file hash and JSON/XML point agreement checks. OIDC is used for
authentication; fork PRs do not run the authenticated scanner.
The Sonar gate is read separately; scanner success alone is not gate success.

Both QA and Sonar check out the exact PR head (or event SHA on main).
Before promotion verify the current base is incorporated; main runs QA again.

## Optical extraction screen (#4)

`python3 -B -m experiments.optical_screen` runs offline using a small CC0
fixture from refractiveindex.info (source revision, file SHA256, interpolation
brackets and sample notes in `data/optical_screen.json`). No solver downloads.
The calculation uses normal-incidence complex Fresnel reflection and bulk
absorption separately from the transparent multilayer proxy. For the latter,
coherent recursive amplitudes are equivalent to transfer matrices (Byrnes,
https://arxiv.org/abs/1603.02720). The isotropic one-face/one-encounter integral
averages s and p over solid angle, not Lambertian incident flux. Midpoint
quadrature at 512 and 2048 samples reports a convergence diagnostic, not a
certified error bound. Intermediate evanescent propagation is unsupported.
All films use real-index proxies; measured/tabulated k is reported separately.
No extrapolation, actual guide-mode coupling, recycling, temperature sweep,
or net cooling inference. Thickness is set independently at each design
wavelength, not a broadband optimization. Near-edge optical constants differ
by source and neither semiconductor record here establishes operating CPU
temperature. Film data describe specific samples, not a fabrication recipe.

The central result: an approximately quarter-wave TiO2 layer can largely
remove normal reflection at the design wavelength, but a planar interface
still restricts accessible transverse optical momentum. The one-encounter
isotropic escape fractions remain only around 4%. Next: model extraction
geometry and photon recycling with internal yield/absorption; no assertion
that an anti-reflection film alone enables practical CPU cooling.

## Coupled heat extraction screen (#6)

Run `python3 -B -m experiments.coupled_screen` offline. Two isothermal
regions with constant conductances G (interface) and H (receiver to ambient),
external load L, drive W treated as ideal work, cold parasitic fraction f,
and active extraction Q. No optical output or direct cold-to-ambient path
in this deliberately reduced model; all remaining drive is rejected hot.

Stored-energy rates:
- cold: L + f W + G(Th - Tc) - Q
- hot: Q + (1-f) W - G(Th - Tc) - H(Th - Ta)

Sum = L + W - H(Th - Ta). At steady state,
Th = Ta + (L+W)/H and Q_required = L + f W + G(Th-Tc).
The signed load capacity for a fixed Q is
(Q - f W - G(Ta-Tc+W/H))/(1+G/H). Negative capacity does not represent
a realizable positive load. Negative required transfer means passive
transfer already exceeds target cooling, not a negative pump.

Necessary ideal-work entropy check for active stage:
(Q+(1-f)W)/Th - Q/Tc >= 0. Negative rejects that stage operating point;
nonnegative is not a feasibility proof. For an optical drive this
zero-entropy work idealization is optimistic and does not model photon entropy.
Passive interface entropy is G(Th-Tc)^2/(Th Tc), nonnegative for G>=0.
For fixed powers and G,H>0, positive thermal capacities Cc,Ch, deviations
x,y from equilibrium have Lyapunov function V=(Cc*x^2+Ch*y^2)/2 and
dV/dt=-G(x-y)^2-H*y^2<0 away from equilibrium. This does not establish
stability of a temperature-dependent active stage.

Fig. 2g of Lin et al., Nature (2026),
https://doi.org/10.1038/s41586-026-10662-w ; institutional copy
https://itcc.nju.edu.cn/interface/publications/40.pdf :
NEMD effective conductivity 1.08e-3 W/m/K at 0.66 nm and
9.29e-7 at 1.30 nm. Convert g=k/d and G=g*A. No interpolation or
new NEMD solver calculation. Hypothetical 4 cm2 area, pump 100 W,
cold parasitic fraction 0.01, H=5 W/K, Tc=310 K, Ta=300 K.
At L=30 W, Th=326 K. Q_required ~10503.73 W versus 35.57 W;
the former violates the ideal-work stage entropy inequality.
These are conditional design screens, not a prediction of actual active
transfer, heat lift, area scaling or measured device efficiency.
Source-data fit, active rate model, direct optical export, NFRHT solver
replay and nonlinear stability remain open.

With Q=alpha*(1-f)*W and constant coefficients, extra drive increases
signed load capacity iff alpha*(1-f) > f+G/H. This is an algebraic
sensitivity condition, not evidence of a realizable constant alpha.
For the illustrative load 30 W and alpha=0.4, the interface needs
G <= 0.5375 W/K (1343.75 W/m2/K over 4 cm2), conditional on the other
fixed assumptions and Th>Tc. Actual rate and entropy constraints also
need to hold. Increasing pump can otherwise heat the receiver enough
to reduce useful cooling.


## Three-state kinetic proxy (#6)

`python3 -B -m experiments.kinetic_screen` scans an independent-site
classical Markov cycle 0 -> 1 -> 2 -> 0. Cold transition absorbs ec;
symmetric ideal work edge supplies ew; hot transition rejects ec+ew.
Reverse thermal rates obey local detailed balance. The matrix-tree
stationary current is (a*c*e-b*d*f)/sum(all nine rooted tree weights),
with forward rates a,c,e and reverse b,d,f. Bath entropy per forward
cycle is (ec+ew)/Th-ec/Tc (in eV/K). Hence current and entropy have the
same sign, and the cycle stalls at the reversible boundary. References:
https://doi.org/10.1038/srep03949 and https://doi.org/10.1103/PhysRevE.101.062121
for the general three-level refrigerator family, not this parameterization.
This is a classical rate proxy, not a coherent quantum simulation.

The scan holds downward and symmetric drive rates at 1e12/s and site
density at 1e16/m2, entirely assumed independent parameters. The cold
gap is NOT the measured Arrhenius activation barrier of Lin et al.
Scan 1–300 meV and compare 50 meV ideal work with 1.5 eV energy supplied
per net cycle (one absorbed optical quantum in a hypothetical no-reuse
scheme). Limit active site count to available 99 W work; unused work is
rejected hot as in the earlier fixed 100 W budget. This produces a capacity
screen at the target temperatures, not a solved operating equilibrium for
all candidate designs. No direct optical export, measured rate density,
saturation, fabrication, or optical entropy model. A feasible grid point
only identifies a conditional design requirement.

## Unified passive-graph and driven-cycle model (#6)

`python3 -B -m experiments.unified_screen` replays the coupled passive/active
screen. It extends the three-state proxy with explicit state weights,
reservoir-labelled rates, stationary probabilities, cycle affinity, and a
separate entropy balance. The output is deterministic JSON; all rates and
state weights remain hypothetical until measured spectral data are supplied.

For a closed passive thermal graph with node heat capacities `C_i > 0` and
symmetric edge conductances `G_ij = G_ji >= 0`:

- `C_i dT_i/dt = sum_j G_ij (T_j - T_i)`;
- the continuous-time generator has `q_ij = G_ij/C_i` and zero row sums;
- `pi_i = C_i/sum_j C_j` is reversible because
  `pi_i q_ij = G_ij/sum(C) = pi_j q_ji`;
- its normalized Dirichlet form is
  `E(f,f) = sum_edges G_ij (f_i-f_j)^2 / sum_i C_i`;
- the capacity-weighted temperature-variance derivative is
  `-sum_edges G_ij (T_i-T_j)^2 <= 0`;
- passive edge entropy production is
  `sum_edges G_ij (T_i-T_j)^2/(T_i*T_j) >= 0`.
- the reversible generator is similar to the symmetric operator
  `S = diag(sqrt(pi)) Q diag(1/sqrt(pi))`; off diagonal,
  `S_ij = sqrt(q_ij*q_ji) = G_ij/sqrt(C_i*C_j)`;
- `S sqrt(pi) = 0`, and `-S` is positive semidefinite. For a connected
  graph, its smallest positive eigenvalue `lambda_1` gives
  `dV/dt <= -2*lambda_1*V` for the capacity-weighted temperature variance
  `V`; its nonzero spectrum controls passive relaxation. A disconnected
  graph has additional zero modes.

The coupled screen uses conductance inferred from the reported NEMD
effective-conductivity endpoint for its cold-to-receiver edge. Actual node heat capacities have not been supplied,
so the experiment reports the reversible generator parametrically and does
not invent a numeric transient generator. Receiver-to-ambient rejection is
an open reservoir boundary, not part of the closed reversible graph.

The active proxy has states `0 -> 1 -> 2 -> 0`: cold-bath absorption,
ideal work input, and hot-bath rejection. With effective state weights
`g_0,g_1,g_2`, its rate ratios are:

- `k_01/k_10 = (g_1/g_0) exp(-E_c/(k_B T_c))`;
- `k_12/k_21 = g_2/g_1` for the ideal zero-entropy work edge;
- `k_20/k_02 = (g_0/g_2) exp((E_c+E_w)/(k_B T_h))`.

The state weights cancel from the cycle affinity
`A = log(k_01 k_12 k_20/(k_10 k_21 k_02))`
`  = (E_c+E_w)/(k_B T_h) - E_c/(k_B T_c)`.
They still change the stationary state probabilities and throughput. The
stationary distribution is computed from the three rooted spanning-tree
weights; the same rates define a row-generator and equal stationary current
on all three edges. For signed cycle current `J` per site and `N` sites:

- cold extraction `Q_c = J N E_c`;
- work draw `W = J N E_w`;
- hot rejection `Q_h = J N (E_c+E_w) = Q_c + W`;
- cycle reservoir entropy production `Sdot = k_B J N A = Q_h/T_h - Q_c/T_c`.

The experiment caps the active site fraction so positive cycle work does not
exceed the available pump-work budget. Unused work is explicitly dumped at
the hot receiver; it is not counted a second time as active-cycle work.
The active-stage entropy check includes that unused-work dump and is reported
separately from cycle entropy and passive-link entropy production. Reverse
cycles are not dispatched and recovered work is not credited.

The cross-disciplinary bridge is explicit in Repo Search. In the
`openai-ten-proofs-metric-codes` corpus at source revision
`94bc0feb6a9ff12c7d31d6de640a725c9d43d2b6`,
`HigherHierarchyBoxChannels.symmetric_probability_eq_trueGrid`
(`MetricCodes.lean`, lines 54657–54732) identifies
`sqrt(P_ij*P_ji)` with a symmetric graph adjacency. The associated
`actualYoungHilbertGraph` constructor (lines 55612–55740) requires
nonnegativity and weighted balance, plus a positive unit eigenvector for that
symmetric operator; it does not require row normalization of its `probability`
weights. Its other Hilbert-space and Clebsch conditions remain specific to
the representation construction. The box-level
`BoxRepresentationData.detailed_balance` theorem (lines 55913–55932) uses
Young-space dimensions as the reversible vertex weights; that is the source
of the state-weight/multiplicity analogy, not a claim that those dimensions
are physical densities of states.

For our thermal graph, choose `tau <= 1/max_i(-q_ii)` and uniformize the
continuous-time generator: `P = I + tau*Q`. Then `P` is nonnegative,
row-stochastic and reversible. Its symmetric conjugate is exactly
`A_ij = sqrt(P_ij*P_ji)`, with positive unit eigenvector `sqrt(pi)` and
eigenvalue `1`. This matches the positive eigenvector equation in the
representation-theory construction, now with an explicitly normalized
physical kernel. The remaining Hilbert-space and Clebsch conditions of that
theorem are domain-specific and are not claimed for the thermal graph. The continuous
symmetric generator above retains the diagonal and carries the relaxation
spectrum. This is a structural correspondence, not a claim that the
representation probabilities are a thermal transition kernel.

The `(1,2,4)` state-weight case is only a synthetic multiplicity sensitivity,
not a fitted density of states. The unit-weight case preserves the earlier
three-state screen. The model remains a classical kinetic proxy: no coherent
dynamics, saturation, measured rate density, photon export, or device-scale
validation is claimed. The representation-theory Repo Search result supplies
a weighted detailed-balance identity, not a row-normalized Markov kernel;
that distinction is retained rather than inferred from the theorem name.

## MoSe2 harmonic sheet heat capacity (#6)

Phonon Olympics (https://doi.org/10.1063/5.0289819), pinned upstream revision
`0640f07735059be9717a7565c2a0f22dc0da7a17`, phono3py expert user's
8x8x1 harmonic force constants. Run `python -B -m experiments.phonon_capacity`
with the separate hash-locked Linux Python 3.12 environment on CI. Public
upstream inputs are downloaded and hash-checked, not vendored (no declared
repository license). No DFT or third-order calculation. The full 20, 40,
80 mesh sequence compares NAC off/on; conventional slab NAC is a sensitivity,
not a validated isolated-2D long-range correction. Independent harmonic sum
checks Phonopy's molar Cv converted per primitive-cell area. Nonpositive modes
are excluded from both estimates; their maximum classical contribution is
reported, not interpreted as physical imaginary-mode heat capacity. A screen
passes only if the final mesh difference is below 1% and no sampled frequency
is below -0.1 THz. This is a diagnostic, not a certified error bound.
Isolated harmonic monolayer Cv does not establish the heat capacity of
supported heterostructures, CPU or receiving nodes. No device spectral gap
is inferred from this dataset alone.

## WSe2 archived DFPT mesh (#6)

Lin, Poncé and Marzari, https://doi.org/10.1038/s41524-022-00920-6;
Materials Cloud https://doi.org/10.24435/materialscloud:gf-3n.
Use `python -B -m experiments.wse2_capacity /path/to/2D_database.aiida`.
The script checks the archive SHA-256, reads the pinned WSe2 force-constant
node's cell/identity, and parses its linked original DFPT dynamical matrices.
All 10 irreducible stars are expanded by their listed Cartesian wavevectors,
with the 64 distinct 8x8x1 points verified. This avoids integrating a
high-symmetry band path as though it were a Brillouin-zone mesh. The
three raw negative `Gamma` acoustic frequencies are treated as zero only
in the `Gamma`-corrected estimate (the authors' corrected band-path output
independently reports three `Gamma` zeros); the excluded-mode estimate is
also reported. Negative modes elsewhere are rejected, not repaired.
This is a local correction, not the authors' full invariance-corrected
spectrum. The nested 4x4 subset is a quadrature diagnostic, not a dense-grid
convergence guarantee. The maximum sampled phonon energy is not a certified
global spectral maximum. The output is a harmonic isolated-sheet estimate,
not a supported heterostructure or processor heat capacity.

CI downloads the 52.5 MiB archive transiently and retains only compact
derived output and replay receipts for seven days; no upstream archive
is vendored or redistributed. No new runtime dependencies.

## Selective three-phonon occupation balance (#6)

Johnson et al., Science Advances 2024, https://doi.org/10.1126/sciadv.adj8819,
report a 10–30 ps interlayer heating component in MoSe2/WSe2 at 40–50 K,
versus 190–350 ps in initially equilibrated MD. Their mode-resolved
third-order IFC calculation at 0-degree twist identifies a representative
decay of a MoSe2 near-K phonon into a WSe2 near-K phonon plus a low-energy
MoSe2 near-`Gamma` phonon. The calculation yields fast interfacial channels
on 15–40 ps scales. These are distinct observables, not interchangeable
room-temperature rate constants. Raw experimental traces were not
separately retrieved; no experimental fit is claimed.

For resonant distinct bosonic modes A -> B+C, with E_A=E_B+E_C and
momentum conservation assumed, the independent-population collision
approximation gives
J/R = n_A(1+n_B)(1+n_C)-(1+n_A)n_B n_C
    = n_A(1+n_B+n_C)-n_B n_C.
The inverse channel consumes B when n_A < n_B n_C/(1+n_B+n_C).
It vanishes at a common Bose temperature. This is a reversible collision,
not itself an active refrigerator. To maintain the inverse process,
an external sink must hold the parent occupation below that threshold.

With fixed daughter occupations, linear parent bath replenishment gamma,
imposed zero-target sink kappa, and scattering prefactor R,
dn_A/dt=gamma(n_eq-n_A)-kappa*n_A-J.
The stationary occupation is
(gamma*n_eq+R*n_B*n_C)/(gamma+kappa+R*(1+n_B+n_C)).
For gamma,R>0 and n_crit>0, reversal requires
kappa/gamma > n_eq/n_crit-1. This is a necessary conditional design
screen, not a prediction of a physically available sink. Maintaining
the sink and fixed baths has energy/entropy costs not modeled here.

Run `python -B -m experiments.mode_balance_screen`. The 18/16/2 meV
triplet and normalized rates are illustrative, not a matched measured
triplet. No calibrated matrix elements, pump, photon conversion, actual
cooling power or COP are inferred. For realistic use, resolve resonant
triplets, mode densities, replenishment and extraction rates under the
same temperature and drive conditions.

## Finite Stokes/anti-Stokes sink (#6)

Run `python -B -m experiments.optical_sink_screen`.
The fixed daughter-bath proxy now removes parent phonons at A_minus*n
and creates them at A_plus*(n+1). This is a weak-scattering rate model,
inspired by sideband cooling (https://doi.org/10.1103/PhysRevX.12.021062,
https://doi.org/10.1038/s42005-021-00599-z), not proof of optical coupling
to an atomic K-point phonon. With nonnegative net optical damping,
stationary n=(gamma*neq+R*nB*nC+A_plus)/
(gamma+R*(1+nB+nC)+A_minus-A_plus).
For gamma,R,ncrit>0, reversal requires
A_minus*ncrit-A_plus*(ncrit+1)>gamma*(neq-ncrit).
For neq>ncrit no drive amplitude with fixed A_plus/A_minus >=
ncrit/(1+ncrit) can reverse the channel.

Each anti-Stokes event consumes one pump quantum Ep and emits Ep+EA;
each Stokes event consumes Ep and emits Ep-EA. The cold heat extraction
is -EB*J, and gross hot bath extraction is EA*gamma*(neq-n)-EC*J.
Escaped output equals escape fraction times emitted power; the rest
thermalizes at the receiver. The signed cold+net hot heat+scattered
pump equals escaped output at steady occupation. No unscattered pump
absorption, electrical conversion losses, reabsorption cycles, photon
entropy or source work accounting are included. This is a necessary
energy screen, not a second-law certification or COP prediction.

For cooling n<ncrit<neq, net inverse events cannot exceed anti-Stokes
events, since replenishment and Stokes creation also feed the parent.
Consequently Qcold/P_scattered <= EB/Ep (single-pass, no reuse).
The 35.57 W target is retained only for comparison with the earlier
thermal screen; optical escape changes receiver rejection, so that
earlier receiver balance is NOT a solved operating point here.
The 50 meV pump is a hypothetical low-frequency quantum, not an
established coupling mechanism. Energies 18/16/2 meV, fixed baths
310/326 K, R/gamma=.2 and all rate/escape ratios are illustrative.
The output reports normalized mode rates and required mode-count
times gamma, not a measured density of resonant modes.

## Thermal carrier ladder and separate energy export (#6)

The proposed quantum cascade cooler (simulation,
https://doi.org/10.1103/PhysRevApplied.21.054010) and cascading double
quantum well electron-temperature experiment
(https://doi.org/10.1103/PhysRevApplied.22.034012) motivate a minimal
reversible thermal ladder. Neither establishes this device architecture.

Run `python -B -m experiments.carrier_ladder_screen`.
States 0..N are separated by a fixed energy gap epsilon. Thermal up/down
rates u,d obey u/d=exp(-epsilon/(kB*Tc)). A driven terminal reset N->0
at rate r takes ideal work W0 and exports energy N*epsilon+W0.
Its one-way assumption is optimistic: this is not a realized optical
transition. At stationarity the same cycle current J traverses all
edges, u*p_i-d*p_(i+1)=J=r*p_N. Backward recurrence and normalization
give the exact stationary current. In particular p_N <= (u/d)^N*p_0,
so J <= r*exp(-N*epsilon/(kB*Tc)). Accumulated heat per completed cycle
grows linearly but the throughput upper bound decays exponentially.

For a separate two-bath thermodynamic reference, allow the reverse reset
0->N with rate r*exp(-(N*epsilon+W0)/(kB*Th)), assuming an ideal work
source and hot thermal reservoir. The resulting signed cycle affinity is
(N*epsilon+W0)/(kB*Th)-N*epsilon/(kB*Tc).
Writing a=u/d, b=reverse_reset/r and S_N=sum_(i=0)^(N-1) a^i,
the stationary current satisfies
J/p_0=d*r*(a^N-b)/(d+r*S_N).
Obtain p_N/p_0=(d*a^N+r*b*S_N)/(d+r*S_N) and all intermediate
weights by positive interpolation. Normalizing yields the finite-reset
current. This reference obeys detailed balance at zero affinity, and
reverses on negative affinity; it is NOT a guided photon rate model.

The illustrative 100 W work budget is enforced by scaling active site
count, not by assuming that excess energy can be recovered. In the
one-way screen Qcold+W=escaped+local_dump, with unescaped energy
thermalized at the receiver. If both optical termination and local dump
are thermalized at Th, entropy per cycle of the two baths must be
nonnegative: (N*epsilon+W0)/Th-N*epsilon/Tc >= 0.
No entropy of traveling light or actual optical output coupling is
computed. The separate finite thermal-reset reference does not imply
the same guided export efficiency. Negative currents are not dispatched.

The grid uses Tc=310 K, Th=326 K, epsilon=16 meV, d=r=1e12/s,
4e12 independent sites, W0=50 or 1500 meV, N=1..100, escape=.99.
All rate/density/work values are hypothetical; the old 35.57 W active
target is a comparison only. At W0=50 meV the best sampled budgeted
one-way and finite-reference heat lift is 192 W at N=6, with 146 meV
output quantum in the one-way screen (mid-IR, NOT a visible photon).
At W0=1500 meV both best values are 12.8 W at N=12, below target.
Climbing to a 1.5 eV output with 50 meV work would need at least
91 steps, far beyond the useful throughput and entropy window of
this model. Independent upward steps are not a generic bound on
coherently driven or differently structured cascades. No real device
equilibrium, rate calibration, parasitic leakage, saturation, momentum
selection or physical output mechanism is claimed.

## Cavity photon balance of the thermal ladder (#6)

Run `python -B -m experiments.cavity_balance_screen`.
Inspired by Sandner & Ritsch, https://doi.org/10.1103/PhysRevLett.109.193601,
and the Einstein rate description of emission and absorption in
https://doi.org/10.1002/lpor.202300366. This is our own mean-field
stationary model, not a reproduction of the six-level coherent system.

For an N-step equal-degeneracy thermal ladder, a=exp(-gap/(kB*Tc)).
Its terminal reset supplies ideal work W0 (reverse events recover it)
and releases E=N*gap+W0. At mean photon number n, forward and backward
rates are r=B*(n+1)+L and s=B*n+L*b, respectively, with nonradiative
hot-bath rate L and b=exp(-E/(kB*Th)). With S=sum a^i, i=0..N-1,
the stationary terminal/bottom population ratio is
pN/p0=(d*a^N+s*S)/(d+r*S). This is a convex combination of a^N and s/r,
both below one for positive energies, so this ladder cannot invert its
terminal transition. Increasing photon occupancy is NOT equivalent to
creating laser gain. An independently pumped multilevel architecture
or a different population mechanism would be required.

For M independent sites per photon mode, Jrad=M*B*((n+1)*pN-n*p0)
and Jnr=M*L*(pN-b*p0). The photon residual is
Jrad-(kout+kloss)*(n-nhot), where nhot is the Bose occupation at E, Th.
The stationary root is bracketed between zero and the larger of nhot
and Bose(N*gap,Tc). Substitution shows Jrad(n) is a linear-fractional
function with positive intercept and negative numerator slope, and a
positive nondecreasing denominator: strictly decreasing for ordinary
positive parameters. Bisection determines its unique intersection
with the increasing port-loss line. This establishes stationary
uniqueness, not stability of the full dynamical equations.

Qcold=N*gap*(Jrad+Jnr), W=W0*(Jrad+Jnr),
Qguide=E*kout*(n-nhot), Qlocal=E*(kloss*(n-nhot)+Jnr).
All rates signed, per independent photon mode. Qcold+W=Qguide+Qlocal.
Both output ports and nonradiative rejection are thermalized at Th;
bath entropy rate=(Qguide+Qlocal)/Th-Qcold/Tc. This is not entropy
of a coherent beam, nor proof of dynamical stability or actual
optical coupling. The ideal reversible work exchange is imposed.

The 90-point screen uses N=6, gap=16meV, W0=50meV, Tc/Th=310/326K,
d=1e12/s, B/d=.1, M=1/10/100, kout/d=.001/.01/.1/1/10,
kloss/d=0/.01/.1, L/d=0/.1. All rates/site densities are hypothetical.
At M=10 without parasitic loss or nonradiative decay, increasing
kout/d from .001 to 10 reduces n from .02821 to .00637 and increases
cold heat per mode from 3.48e-13 to 1.24e-10 W.
No point exhibits inversion. Scaling independent modes to device
power requires physical mode-count and oscillator-strength evidence;
do not extrapolate to watts by assuming unlimited independent modes.
No diffraction/mode-volume, coherent-field or material calibration.

## Four-state carrier cycle: separate lower-level evacuation (#6)

Run `python -B -m experiments.four_level_screen`. The model separates
cold heat absorption, ideal work, optical emission, and hot reset.
Related physical motivation: https://pmc.ncbi.nlm.nih.gov/articles/PMC3649417/
and https://doi.org/10.1103/PhysRevLett.98.240601. This is a stationary
hypothetical rate model, not a reproduced experimental laser.

```mermaid
flowchart LR
 A["Ground"] <-->|"Cold heat Q"| B["Intermediate"]
 B <-->|"Ideal work W"| C["Upper optical state"]
 C <-->|"Photon E"| D["Lower optical state"]
 D <-->|"Hot reset H"| A
```

Energies are 0,Q,Q+W,H, with E=Q+W-H>0. Q is an aggregate cold
energy gap, not a single measured phonon. The equal-degeneracy
cycle has cold upward ratio a=exp(-Q/kTc), symmetric work rates,
hot reverse ratio b=exp(-H/kTh), and optical rates B(n+1), B*n.
The three nonoptical reference rates are one, B=.01. The stationary
probabilities follow from the directed spanning-tree sum.
For per-site current j the nonoptical edges give p1=a*p0-j,
p2=a*p0-2j and p3=b*p0+j. Thus inversion p2-p3=(a-b)*p0-3j.
Inversion implies positive optical current, hence a>b and necessarily
H>Q*Th/Tc. This is not a sufficient condition, nor a bound on all
multilevel architectures.

The photon port exchanges with a thermal reservoir at Th.
The signed steady currents satisfy Q*j+W*j=H*j+E*j, with net work
recovery assumed for reverse cycles. Both output channels terminate
at Th, so the reservoir entropy rate is (H+E)*j/Th-Q*j/Tc.
No coherence, actual transition rates, or device power is inferred.

The 72-point grid uses Q=96 meV, Tc/Th=310/326 K, ten independent
sites per mode, nine hot reset gaps, two work choices and four
output rates. Positive inversion occurs in 32 points; the necessary
reset energy exceeds 100.95484 meV. For fixed W=50 meV inversion
requires E<45.04516 meV; for E=146 meV it requires W>150.95484 meV.
At Qcold=35.57 W this means hot reset heat above 37.40587 W.
These are scaled energy ratios, not demonstrated power levels.
Validated scope is the sampled parameter range and unit-test cases;
arbitrarily extreme finite floating-point inputs are not certified.
The noninverted radiative-export architecture remains an alternative.

## Continuous Purcell drain with Stokes backflow (#6)

Run `python -B -m experiments.purcell_cooling_screen`.
This joins the two-level CW anti-Stokes rate proxy to a cavity-assisted
radiative drain while keeping useful optical outcoupling separate from
internal cavity and nonradiative losses. It is a bath-clamped, weak-coupling
rate model, not a simulation of a particular fabricated cooler.

Physical starting points: Bashkirov's extended-crystal model
(https://www1.jinr.ru/Pepan_letters/panl_2_2007/17_bashk.pdf),
Stupatskaya & Tarelnik (2010, full text)
(https://www.mathnet.ru/links/6e5c78d0bc5636a6cc87df3bc349a4ae/vsgu205.pdf),
and the cavity-emitter rate/outcoupling review
(https://doi.org/10.1002/adfm.202315936). The 2010 paper explicitly says
its Eq. (1) is not closed until equations for the optical coherences
are added; those equations are omitted from the publication. Its reduced
Eq. (2) is a further approximation, not a complete numerical closure.
The body explicitly says the equations for the optical coherences are
omitted, while the abstract/conclusion describe the system as closed; this
internal inconsistency is retained. The paper defines W_c through the mean
raising/lowering operator (optical coherence), not as the inversion itself,
so the same sign in dW_c/dt and dn/dt alone does not prove an energy-balance
violation. Bashkirov (2007) calls its reduced equations (7)–(9) closed and
drops noncollective terms in Eq. (9); the extracted definition of W as a
sum of R+ operators conflicts with its interpretation as population
inversion and initial condition W(0)=N. Resolve the original notation before
claiming an exact reproduction of the collective model.

For a two-level emitter with excited fraction p and fixed phonon occupation n,
let A=sigma_eff*I/Ep be the pump-induced sideband rate, where
Ep=E0-Omega. Anti-Stokes absorption is R_AS=A*n*(1-p), and reverse
Stokes emission is R_S=A*(n+1)*p. The stationary population obeys

`dp/dt = R_AS - R_S - `Gamma`*p`,

`p = A*n / (A*(2*n+1) + `Gamma`)`,

`J = R_AS - R_S = `Gamma`*p`.

Split the total decay into bare radiative gamma_r, cavity-assisted
radiative gamma_c=F_eff*gamma_r, and nonradiative gamma_nr:
``Gamma`=gamma_r+gamma_c+gamma_nr`. The useful photon rate is
``Gamma`_use=eta_bg*gamma_r+eta_c*gamma_c`, where
`eta_c=kappa_out/(kappa_out+kappa_internal)`.
The effective useful yield is `eta_eff=`Gamma`_use/`Gamma``.

At steady state each net sideband cycle absorbs one pump quantum Ep,
removes one phonon Omega and produces one transition-energy quantum E0.
If non-useful optical decay thermalizes in the cold body, then
`P_cold=Omega*J`, `P_pump=Ep*J`,
`P_out=E0*`Gamma`_use*p`, and
`P_local=E0*(`Gamma`-`Gamma`_use)*p` (multiply by ion density for W/cm3).
The signed ledger closes: `P_cold+P_pump=P_out+P_local`.
Net cooling is `P_net=P_cold-P_local=P_out-P_pump` and requires

`eta_eff > Ep/E0 = 1 - Omega/E0`.

This is the central invariant: increasing the Purcell-assisted decay
can raise gross phonon depletion but cannot guarantee net cooling if the
cavity output port or quantum yield is poor. For `E0=1.24 eV` and
`Omega=50 meV`, the total useful external yield must exceed 95.9677%.
The screen assumes the uncavitied radiative channel has ideal extraction
`eta_bg=1`, so it is an optimistic reference. At effective F=1e4,
`eta_c=.99` and `gamma_nr=0`, gross cold extraction is 1418.44 W/cm3
and net cooling 1066.70 W/cm3; at eta_c=.95 the same gross extraction
produces net heating of 340.25 W/cm3. With gamma_nr/gamma_r=1000,
F=1e4 cannot reach the cooling threshold even with eta_c=1.

The Alice-relayed illustrative Yb-like parameters reproduce her CW
screen: `E0=1.24 eV`, `Omega=50 meV`, n(300K)=0.168984,
`gamma_r=625 s^-1`, `sigma_eff=1e-22 cm2` and ion density=2e20 cm-3.
At pump intensities 1e3..1e7 W/cm2, gross cold depletion is
0.141844, 1.404266, 12.766852, 66.893874 and 116.128198 W/cm3.
The cross-section and rate are estimates, not independently measured
Yb material parameters. The pump intensity is an extreme hypothetical
screen, not a practical device design.

The cavity-assisted rate is supplied as an effective enhancement after
spectral overlap. In weak coupling, a review gives
`R=4*g^2/(kappa+`Gamma`_e)` and the canonical Purcell limit
`F_P=4*g^2/(kappa*gamma_r)` only when `kappa >> `Gamma`_e`.
Thus `F_eff=F_P*kappa/(kappa+`Gamma`_e)` on resonance under those
linewidth conventions. Strong coupling, detuning, emitter inhomogeneous
broadening, dipole overlap, cavity reabsorption and spatially varying
losses are not modeled. A room-temperature hBN/SiN microresonator
experiment reports Purcell factor 0.86 and 46% cavity coupling, a
useful photonic benchmark but not a cooling demonstration:
https://pmc.ncbi.nlm.nih.gov/articles/PMC9756340/.

No phonon rethermalization is solved here: n is clamped by a bath.
No SR term is included: a collective burst depends on time-dependent
coherences/correlators and cannot be represented by merely adding a
constant spontaneous-decay rate. The next model step is to add phonon
replenishment with an explicit ions-per-mode and thermalization time,
then compare continuous Purcell drain to a separately energy-balanced
SR pulse map. All material and cavity rates remain uncalibrated.

```mermaid
flowchart TD
 P["Pump photon Ep"] --> A["Anti-Stokes absorption"]
 H["Thermal phonon Omega"] --> A
 A --> X["Excited ion p"]
 X --> S["Reverse Stokes: return Ep + create phonon"]
 X --> R["Bare radiative gamma_r"]
 X --> C["Cavity-assisted gamma_c"]
 X --> N["Nonradiative gamma_nr"]
 R --> O["Useful background output eta_bg"]
 C --> O2["Useful cavity port eta_c"]
 R --> L["Local optical loss"]
 C --> L
 N --> L
 O --> B["Net cooling ledger"]
 O2 --> B
 L --> B
```

## Finite phonon-mode replenishment (#6)

Run `python -B -m experiments.phonon_bath_screen`.
This replaces the fixed phonon occupation in the CW–Purcell screen with one
explicit resonant phonon mode coupled to a thermal bath. The bath temperature
is held fixed, but the mode occupation is dynamic. `M` is the effective number
of active ions sharing one modeled phonon mode; it is a sensitivity parameter,
not a measured resonant-mode density.

Let `E0` be the ion transition, `Omega` the phonon energy, `Ep=E0-Omega`,
`A=sigma_eff*I/(Ep*EV_J)`, `p` the excited fraction, `n` the mode occupation,
`nB=bose(Omega,Tb)`, `gamma_v=1/`tau_v``, and `M` ions per mode. With
``Gamma`=gamma_r+gamma_cavity+gamma_nr`, the independent-ion mean-field rates are

`R_AS=A*n*(1-p)`, `R_S=A*(n+1)*p`, `J=R_AS-R_S`,

`dp/dt = J - `Gamma`*p`,

`dn/dt = gamma_v*(nB-n) - M*J`.

The first term in the phonon equation is the standard thermal-bath relaxation
of a bosonic mode; the second is the net phonon drain/creation by the ion
ensemble. This structure is consistent with the Fock-state master equation
for optical anti-Stokes/Stokes transitions plus a thermal oscillator bath in
Wang, *Chinese Physics B* 30, 024204 (2021), DOI
https://doi.org/10.1088/1674-1056/abc159, especially Eqs. (16)–(21).
That paper is a cavity-optomechanical model, not this material system; we use
its bath-plus-sideband rate structure, not its cavity-specific coefficients.

At steady state,

`p(n)=A*n/(A*(2*n+1)+`Gamma`)`,

`0=gamma_v*(nB-n)-M*`Gamma`*p(n)`.

The scalar balance is strictly decreasing on `[0,nB]`; for positive drive,
`M`, and `nB`, it has one root in that interval. The implementation solves
that root by deterministic bisection. For the two-state mean-field dynamics,
the stationary Jacobian has

`trace = -[A*(2*n+1)+`Gamma`] - gamma_v - M*A*(1-2*p)`,

`det = gamma_v*[A*(2*n+1)+`Gamma`] + M*A*(1-2*p)*`Gamma``.

Since the stationary `p<1/2`, trace is negative and determinant positive:
the fixed point is linearly asymptotically stable within this reduced model.
This is a model result, not a stability claim for a spatially resolved device.

The bath temperature is fixed, so this is a finite mode-to-bath exchange model,
not yet a finite-heat-capacity cold-body model. `P_bath` is the heat drawn from
the cold bath into the resonant mode; `P_local` assumes every non-useful
radiative or nonradiative decay thermalizes back into the cold body. If cavity
absorption or nonradiative heat is deposited in a separate receiver, that
channel must be moved to the receiver balance rather than counted as cold-side
loss. The reported `P_net` is therefore a per-mode cold-bath extraction screen,
not yet a whole-device processor heat-lift or COP result.

The transient signed energy ledger is evaluated per phonon mode:

`P_bath=Omega*EV_J*gamma_v*(nB-n)`,
`P_pump=Ep*EV_J*M*J`,
`P_useful=E0*EV_J*`Gamma`_use*M*p`,
`P_local=E0*EV_J*(`Gamma`-`Gamma`_use)*M*p`,

`dU_mode/dt=Omega*EV_J*dn/dt`,
`dU_ions/dt=E0*EV_J*M*dp/dt`,

`P_bath+P_pump=P_useful+P_local+dU_mode/dt+dU_ions/dt`.

At steady state, `P_bath=Omega*EV_J*M*J` and
`P_net=P_bath-P_local=P_useful-P_pump`. The useful-yield condition remains
``Gamma`_use/`Gamma` > Ep/E0`; finite replenishment limits the attainable power,
not the sign threshold. A hard per-mode ceiling follows directly:

`P_bath <= Omega*EV_J*nB/`tau_v``.

### Time-scale and loading screen

A material-specific first-order reference is now available from the Phonix
YAG archive. In the 49-51 meV band at 300 K, the 7x7x7 q-point-weighted
median RTA lifetime is 1.18885 ps for the unrelaxed structure and 1.17995 ps
for the volume-relaxed structure. The screen uses their midpoint,
`tau_v=1.1844 ps`, as a first-order mode-to-bath proxy, not as a direct
measurement of the effective `tau_v`. The archive contains 3-phonon LASSO
results only; no 4-phonon calculation is present. A small set of anomalous
isotope linewidths is flagged, although excluding those rows changes the
300 K median by less than 0.7%. The data, parser, hashes, mesh study and
experimental comparison are recorded in
`data/phonix-yag-audit.md` and `data/phonix-yag-audit.json`.

The YAG RTA proxy is not a full collision-operator result. Specific q/branch
selection, mode symmetry, Yb doping, spatial overlap and the relation between
an RTA population lifetime and the effective thermal-bath replenishment time
remain unresolved. An independent pure-YAG Optical Kerr Effect measurement
near 401 cm^-1 gives an energy-decay comparison of about 1.36 ps after
converting the reported coherent-amplitude decay convention; this supports
the order of magnitude but is not yet a strict mode-by-mode match.

Other time constants remain sensitivity comparators, not YAG measurements:
7.99287 ps is a 50 meV silicon scattering proxy; 15-40 ps are fast
interfacial scattering anchors in MoSe2/WSe2; 0.85 +/- 0.2 ns is a separate
near-40 GHz longitudinal-acoustic lifetime in MoSe2/WSe2; and 1 us is a pure
sensitivity point. These are different materials, branches and processes.

With the illustrative, uncalibrated `E0=1.24 eV`, `Omega=50 meV`,
`T=300 K`, `gamma_r=625 s^-1`, `sigma_eff=1e-22 cm2`, `I=1e7 W/cm2`,
`gamma_nr=0`, and optimistic `eta_bg=1`, the hypothetical `F_eff=1e4`,
`eta_c=.99`, `M=1e8` case gives:

- At `tau_v=1.1844 ps` (YAG RTA proxy): `n/nB=0.61706`, gross bath
  extraction 4.3768e-10 W/mode, net cooling 3.2915e-10 W/mode, and about
  9.11e10 effective modes for a 30 W target. The idealized mode-count floor
  at the finite-bath ceiling is 3.49e10.
- At `tau_v=15 ps`: `n/nB=0.11286`, gross bath extraction
  8.006e-11 W/mode, net cooling 6.021e-11 W/mode, and about
  4.98e11 effective modes for a 30 W target.
- At `tau_v=0.85 ns`: net cooling 1.195e-12 W/mode, about
  2.51e13 modes for 30 W.
- At `tau_v=1 us`: net cooling 1.018e-15 W/mode, about
  2.95e16 modes for 30 W.

At 15 ps, increasing M from 1e4 to 1e10 moves the mode from almost
thermal (`n/nB=0.99921`) toward depletion (`n/nB=0.00127`), but gross cooling
saturates at the bath-supply ceiling 9.025e-11 W/mode. More ions per mode
cannot evade the finite replenishment rate. The corresponding idealized
net-cooling mode-count floor is 4.42e11 for the 99% optical-output case.

The separate room-temperature hBN/SiN photonic benchmark reports a Purcell
factor of 0.86 and 46% cavity coupling; it is not a cooling demonstration and
is not a matched emitter/material calibration. Under this model's already
optimistic unit-extraction background channel, that pair still has effective
useful yield below the 95.9677% threshold and gives net heating. Likewise,
`F_eff=1e4` with 95% cavity output gives net heating. A high Purcell factor
alone is insufficient.

The 90-point screen sweeps six `tau_v` anchors, five M values and three
optical scenarios. It reports per-mode powers and the conditional number of
modes needed for 30 W; no mode density, volume, spatial overlap, electrical
pump efficiency, cavity storage, reabsorption, receiver heat rejection or
SR coherence is modeled. These mode counts are scale indicators, not a
fabricated-device prediction. The next system-level step is to connect this
mode power to the existing two-region `coupled.py` heat balance and give the
cold body a finite heat capacity; only then can we report a whole-device
processor heat-lift. The separate SR branch remains an explicitly
energy-balanced pulse map; SR is not approximated by adding a constant term
to `Gamma`.
