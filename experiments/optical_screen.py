"""Offline comparison: transparent planar proxies, not device extraction."""
import json
import math
from pathlib import Path

from materials_lab.optics import (
    absorption_per_um,
    escape_fraction,
    interpolate_nk,
    planar_rt,
    reflectance,
)

DATA = Path(__file__).resolve().parents[1] / "data/optical_screen.json"


def silica_index(record, w):
    formula = record["formula"]
    low, high = map(float, formula["wavelength_range"].split())
    if not low <= w <= high:
        raise ValueError("outside silica formula domain")
    coefficients = list(map(float, formula["coefficients"].split()))
    return math.sqrt(1+coefficients[0]+sum(
        b*w*w/(w*w-c*c) for b,c in zip(coefficients[1::2],coefficients[2::2],strict=True)
    ))


def run():
    fixture = json.loads(DATA.read_text())
    records = fixture["records"]
    results = []
    for source in records[:3]:
        point = source["points"][0]
        w = point["wavelength_um"]
        n,k = interpolate_nk(point["brackets"],w)
        ns = silica_index(records[-1],w)
        ideal = math.sqrt(n*ns)
        designs = [("bare",[],None),("ideal quarter wave",[(ideal,w/(4*ideal))],0.0)]
        for film in records[3:5]:
            fp = next(p for p in film["points"] if p["wavelength_um"] == w)
            nf,kf = interpolate_nk(fp["brackets"],w)
            designs.append((film["material"],[(nf,w/(4*nf))],kf))
        for name,layers,kf in designs:
            r,t = planar_rt(n,ns,layers,w,0,"s")
            coarse = escape_fraction(n,ns,layers,w,512)
            fine = escape_fraction(n,ns,layers,w,2048)
            results.append({
                "material": source["material"], "source": source["source"], "wavelength_um": w,
                "semiconductor_n": n, "semiconductor_k": k, "silica_n": ns,
                "bulk_absorption_per_um": absorption_per_um(w, k),
                "absorbing_bare_normal_r": reflectance(n, k, ns),
                "design": name, "layers_um": layers, "film_k_data": kf,
                "transparent_normal_r": r, "transparent_normal_t": t,
                "one_face_escape_fraction": fine, "quadrature_delta": abs(fine-coarse),
            })
    return {"schema": 1, "revision": fixture["revision"],
            "scope": "transparent proxy, isotropic directions, one face/encounter; no recycling, guide modes, material gain or heat lift",
            "results": results}


if __name__ == "__main__":
    print(json.dumps(run(),indent=2,sort_keys=True,allow_nan=False))
