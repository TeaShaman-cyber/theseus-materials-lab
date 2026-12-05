"""Toy design-space scan, not a fit to an activation barrier."""
import json

from materials_lab.coupled import required_active
from materials_lab.kinetics import cycle_current, cycle_powers


def run():
    area, pump, fraction = .0004, 100, .01
    cold, ambient, rejection, load = 310, 300, 5, 30
    g = 9.29e-7/1.30e-9*area
    hot, required = required_active(load, pump, fraction, g, rejection, cold, ambient)
    sites = area*1e16
    rows = []
    for ew in (.05, 1.5):
        for mev in range(1, 301):
            ec = mev/1000
            current = cycle_current(ec, ew, cold, hot, 1e12, 1e12, 1e12)
            q, w, h, sigma = cycle_powers(current, ec, ew, cold, hot, sites)
            # Number of sites can be reduced to meet a fixed drive budget.
            usable = min(1, (1-fraction)*pump/w) if w > 0 else 0
            rows.append({"work_gap_ev": ew, "cold_gap_mev": mev, "current_per_site_s": current,
                         "cold_w": q, "work_w": w, "hot_w": h, "entropy_w_k": sigma,
                         "budgeted_cold_w": q*usable,
                         "meets_required": q*usable >= required})
    return {"schema": 1, "scope": "hypothetical independent three-state cycles",
            "assumptions": {"area_m2": area, "site_density_m2": 1e16,
                            "downward_and_work_rates_s": 1e12, "work_gaps_ev": [.05, 1.5],
                            "cold_k": cold, "receiver_k": hot, "pump_w": pump,
                            "cold_fraction": fraction, "required_active_w": required},
            "results": rows}


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, sort_keys=True, allow_nan=False))
