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
- GitHub-hosted Linux runners execute QA/replay; heavy simulations will use
  separate opt-in jobs with resource admission, explicit timeouts, locked
  dependencies and model/data hashes.
- Use runner temporary directories, no persistent heavy caches on exe.dev.
- Each substantial experiment records input identity, source revision,
  software versions, resource use, numerical tolerances, limitations and
  artifact owner/retention. CI artifacts expire after 7 days; archive only
  compact reproducible evidence needed for accepted conclusions.
- No paid compute or additional service accounts provisioned by bootstrap.
- Initial QA: pinned Ruff, branch coverage, unit tests, deterministic replay
  and whitespace. Mutation/fuzzing, type checking, solver-specific
  verification and independent model review are not yet enabled; adopt
  proportionally when the first real simulator lands. No claim of those gates.
- Donor: Theseus Math Research Lab QA and Model Usage Lab CPU pilot.
  Research-line registry membership is a separate program-level decision.

## First research direction

Heat-to-photon transduction, spectral material properties and guided extraction.
Molecular/atomistic and optical simulation environments will be added only
when an experiment requires them. The baseline does not require network access.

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
