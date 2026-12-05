"""Necessary-condition screen using model endpoints from Lin et al. Fig. 2g."""
import json

from materials_lab.coupled import active_entropy, required_active, thermal_rates


def run():
    area = 0.0004
    pump, fraction, rejection = 100, 0.01, 5
    cold, ambient = 310, 300
    rows = []
    for gap_nm, conductivity in ((0.66, 1.08e-3), (1.30, 9.29e-7)):
        g = conductivity / (gap_nm * 1e-9)
        for load in (1, 10, 30, 60):
            hot, active = required_active(load, pump, fraction, g * area,
                                          rejection, cold, ambient)
            rates = thermal_rates(cold, hot, ambient, load, pump, fraction,
                                  g * area, rejection, active)
            entropy = active_entropy(cold, hot, active, (1 - fraction) * pump)
            rows.append({
                "gap_nm": gap_nm, "conductance_w_m2_k": g, "load_w": load,
                "receiver_k": hot, "required_active_w": active,
                "backflow_w": g * area * (hot - cold),
                "required_active_per_work": active / ((1 - fraction) * pump),
                "ideal_work_entropy_w_k": entropy,
                "energy_residual_w": max(map(abs, rates)),
            })
    return {"schema": 1, "scope": "conditional scaling, not device prediction",
            "source": "https://doi.org/10.1038/s41586-026-10662-w Fig. 2g",
            "assumptions": {"area_m2": area, "pump_w": pump, "cold_loss_fraction": fraction,
                            "receiver_rejection_w_k": rejection, "cold_k": cold, "ambient_k": ambient},
            "results": rows}


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, sort_keys=True, allow_nan=False))
