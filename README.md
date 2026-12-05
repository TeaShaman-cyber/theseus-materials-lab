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
  and whitespace. Mutation/fuzzing, CRAP, Sonar, type checking, solver-specific
  verification and independent model review are not yet enabled; adopt
  proportionally when the first real simulator lands. No claim of those gates.
- Donor: Theseus Math Research Lab QA and Model Usage Lab CPU pilot.
  Research-line registry membership is a separate program-level decision.

## First research direction

Heat-to-photon transduction, spectral material properties and guided extraction.
Molecular/atomistic and optical simulation environments will be added only
when an experiment requires them. The baseline does not require network access.
