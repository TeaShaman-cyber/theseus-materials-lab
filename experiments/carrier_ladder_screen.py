"""Compare energy accumulation to the throughput penalty of thermal reversal."""
import json

from materials_lab.carrier_ladder import MEV_J, screen_point, thermal_reset_current


def run():
    target = 35.57
    rows = []
    for work in (50, 1500):
        for n in range(1, 101):
            row = screen_point(n, 16, 310, 326, 1e12, 1e12, 4e12, work, .99, 100)
            reference_flux = thermal_reset_current(n, 16, 310, 326, 1e12, 1e12, work)*4e12
            reference_cold = reference_flux*MEV_J*16*n
            # A reversed current is not dispatched and recovered work is not credited.
            row["thermal_reference_signed_uncapped_cold_w"] = reference_cold
            row["thermal_reference_budgeted_cold_w"] = min(
                max(0, reference_cold), 100*16*n/work)
            row.update({"steps": n, "work_mev": work,
                        "meets_target": row["cold_w"] >= target and row["entropy_admissible"]})
            rows.append(row)
    return {"schema": 1, "scope": "hypothetical equal-gap thermal ladder and ideal reset",
            "assumptions": {"cold_k": 310, "termination_k": 326, "gap_mev": 16,
                            "down_and_reset_s": 1e12, "sites": 4e12,
                            "work_budget_w": 100, "escape_fraction": .99,
                            "target_w": target},
            "rows": rows,
            "limitations": "one-way reset upper screen plus finite thermal-reset reference; no actual material rates, photon coupling, internal leakage, reverse radiative transitions or device equilibrium"}


if __name__ == "__main__":
    print(json.dumps(run(), sort_keys=True, indent=2, allow_nan=False))
