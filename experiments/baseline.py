"""Replay the energy-only screen from theseus-research#154."""
import json

from materials_lab.baseline import junction_cooling_w, radiation_w

print(json.dumps({
    "schema": 1,
    "scope": "illustrative energy balance, not measured material properties",
    "inputs": {"hot_k": 333.15, "sink_k": 298.15, "area_m2": 0.0004,
               "current_a": 10, "voltage_v": 1.2, "photon_ev": 1.42,
               "guided_yield": 0.95},
    "results": {"passive_w": radiation_w(333.15, 298.15, 0.0004),
                "junction_net_w": junction_cooling_w(10, 1.2, 1.42, 0.95)}
}, indent=2, sort_keys=True, allow_nan=False))
