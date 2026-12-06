"""Compare photon trapping and output coupling of a noninverted ladder."""
import json

from materials_lab.carrier_ladder import MEV_J
from materials_lab.cavity_balance import cavity_balance


def run():
    rows = []
    for sites in (1, 10, 100):
        for out in (.001, .01, .1, 1, 10):
            for loss in (0, .01, .1):
                for nr in (0, .1):
                    result = cavity_balance(6, 16, 310, 326, 50, 1, .1, nr, sites, out, loss)
                    result.update({"sites_per_mode": sites, "out_over_down": out,
                                   "loss_over_down": loss, "nr_over_down": nr,
                                   "cold_w_per_mode": result["cold"]*1e12*MEV_J,
                                   "closure": result["cold"]+result["work"]-result["guided"]-result["local"]})
                    rows.append(result)
    return {"schema": 1, "scope": "stationary mean-field proxy, not laser coherence",
            "assumptions": {"steps": 6, "gap_mev": 16, "cold_k": 310, "hot_k": 326,
                            "work_mev": 50, "down_s": 1e12, "radiative_over_down": .1},
            "rows": rows}


if __name__ == "__main__":
    print(json.dumps(run(), sort_keys=True, indent=2, allow_nan=False))
