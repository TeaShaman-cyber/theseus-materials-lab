"""Compare independent lower-state evacuation with net optical heat export."""
import json

from materials_lab.four_level import four_level


def run():
    q, cold, hot = 96, 310, 326
    rows = []
    for dump in (16, 50, 90, 96, 101, 105, 110, 120, 140):
        for work in (50, dump+50):
            for out in (.01, .1, 1, 10):
                x = four_level(q, work, dump, cold, hot, 10, out)
                x.update({"dump_mev": dump, "work_mev": work, "out_over_reference": out,
                          "closure": x["cold"]+x["work"]-x["hot"]-x["optical"],
                          "target_hot_w": 35.57*dump/q,
                          "target_work_w": 35.57*work/q,
                          "target_optical_w": 35.57*x["optical_mev"]/q})
                rows.append(x)
    return {"schema": 1, "scope": "hypothetical four-level thermal ring with thermal photon port",
            "cold_gap_mev": q, "cold_k": cold, "hot_k": hot,
            "necessary_dump_for_gain_mev": q*hot/cold,
            "maximum_optical_gap_at_50mev_work_mev": q+50-q*hot/cold,
            "necessary_work_for_146mev_output_and_gain_mev": 146-q+q*hot/cold,
            "rows": rows}


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, sort_keys=True, allow_nan=False))
