"""Conditional occupation-depletion screen, not a fitted material model."""
import json

from materials_lab.mode_balance import (
    bose,
    collision,
    depletion_threshold,
    steady_parent,
)


def run():
    a, b, c = 18, 16, 2
    cold, hot = 310, 326
    nb, nc = bose(b, cold), bose(c, hot)
    equilibrium_a = bose(a, hot)
    threshold = depletion_threshold(nb, nc)
    rows = []
    for fraction in (1, .98, .95, .9, .5, 0):
        na = equilibrium_a * fraction
        j = collision(na, nb, nc)
        rows.append({"parent_fraction_of_thermal": fraction,
                     "net_decay_per_prefactor": j,
                     "cold_extraction_mev_per_prefactor": -b*j,
                     "hot_daughter_extraction_mev_per_prefactor": -c*j,
                     "parent_energy_gain_mev_per_prefactor": -a*j})
    steady = []
    for sink in (0, .02, .05, .063, .064, .1, .5, 1):
        parent = steady_parent(equilibrium_a, nb, nc, 1, sink, .2)
        j = .2 * collision(parent, nb, nc)
        steady.append({"sink_over_replenishment": sink, "parent_occupation": parent,
                       "net_decay_per_replenishment": j,
                       "cold_extraction_mev_per_replenishment": -b*j,
                       "sink_energy_mev_per_replenishment": a*sink*parent,
                       "balance_residual": equilibrium_a-parent-sink*parent-j})
    return {"schema": 1, "scope": "hypothetical resonant three-mode proxy",
            "energy_mev": [a, b, c], "temperatures_k": [hot, cold, hot],
            "thermal_occupations": [equilibrium_a, nb, nc],
            "parent_threshold": threshold,
            "minimum_relative_depletion": 1-threshold/equilibrium_a,
            "rows": rows, "steady_replenishment_normalized": steady,
            "critical_sink_over_replenishment": equilibrium_a/threshold-1,
            "collision_prefactor_over_replenishment": .2,
            "limitations": "fixed daughter populations, imposed sink, illustrative dimensionless rate ratios, no calibrated scattering prefactor, no pump or export mechanism, no device power or COP"}


if __name__ == "__main__":
    print(json.dumps(run(), sort_keys=True, indent=2, allow_nan=False))
