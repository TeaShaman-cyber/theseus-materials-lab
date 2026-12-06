"""Recompute isolated MoSe2 harmonic sheet Cv from pinned published IFCs."""
import hashlib
import json
import tempfile
from pathlib import Path
from urllib.parse import quote
from urllib.request import urlopen

from materials_lab.heat_capacity import KB, mode_cv

REV = "0640f07735059be9717a7565c2a0f22dc0da7a17"
ROOT = "https://raw.githubusercontent.com/McGaughey-Lab/Phonon-Olympics/"
FOLDER = "Monolayer MoSe2/phono3py-Expert-User/MoSe2_Phonons/"
INPUTS = {
    "FORCE_CONSTANTS_881": "d174be680930217416dc26177ed22e4a7a3c03b7c8d6d3e481d564ae5e0ae8ba",
    "BORN": "7526e8006f0f243505c0bcf1eb056a8409b200278c5cbfcad8c285d7ac016ec0",
    "phonopy_disp.yaml": "a39bfd7d3e73d26e0ce0237447f8e64ddf0d91e9d37760678fe55fa8f49ea0e3",
}
TEMPS = [200, 250, 300, 310, 326, 360]
NA = 6.02214076e23


def fetch_inputs(path):
    for name, digest in INPUTS.items():
        with urlopen(ROOT + REV + "/" + quote(FOLDER + name), timeout=30) as response:
            data = response.read(200_001)
        if len(data) > 200_000 or hashlib.sha256(data).hexdigest() != digest:
            raise ValueError(f"source size or digest mismatch: {name}")
        (path / name).write_bytes(data)


def mesh_result(phonon, n, area):
    import numpy as np

    phonon.run_mesh([n, n, 1], is_mesh_symmetry=False, is_gamma_center=True)
    mesh = phonon.get_mesh_dict()
    freq = mesh["frequencies"]
    if freq.shape != (n*n, 9) or not np.all(mesh["weights"] == 1):
        raise ValueError("expected complete equally weighted nine-branch mesh")
    if not np.isfinite(freq).all():
        raise ValueError("nonfinite frequencies")
    positive = freq[freq > 0]
    excluded = freq.size - positive.size
    phonon.run_thermal_properties(temperatures=TEMPS, cutoff_frequency=0)
    ref = phonon.get_thermal_properties_dict()["heat_capacity"]
    rows = []
    for temperature, cv_mol in zip(TEMPS, ref):
        cv = sum(mode_cv(float(f), temperature) for f in positive) / (n*n*area)
        ref_cv = float(cv_mol) / NA / area
        if abs(cv-ref_cv) > 2e-5 * cv:
            raise ValueError("independent harmonic sum disagrees with Phonopy")
        rows.append({"temperature_k": temperature, "sheet_cv_j_m2_k": cv,
                     "phonopy_cv_j_m2_k": ref_cv,
                     "excluded_mode_classical_bound_j_m2_k": excluded*KB/(n*n*area)})
    return {"mesh": [n, n, 1], "frequency_min_thz": float(freq.min()),
            "frequency_max_thz": float(freq.max()), "nonpositive_modes": int(excluded),
            "imaginary_below_minus_0_1_thz": int((freq < -.1).sum()), "rows": rows}


def run(path):
    import numpy as np
    import phonopy

    results = []
    for nac in (False, True):
        phonon = phonopy.load(path / "phonopy_disp.yaml",
                              force_constants_filename=str(path / "FORCE_CONSTANTS_881"),
                              born_filename=str(path / "BORN") if nac else None,
                              is_nac=nac, symmetrize_fc=False)
        if len(phonon.primitive) != 3 or bool(phonon.nac_params is not None) != nac:
            raise ValueError("unexpected primitive cell or NAC state")
        area = float(np.linalg.norm(np.cross(*phonon.primitive.cell[:2]))) * 1e-20
        meshes = [mesh_result(phonon, n, area) for n in (20, 40, 80)]
        delta = max(abs(a["sheet_cv_j_m2_k"]/b["sheet_cv_j_m2_k"]-1)
                    for a, b in zip(meshes[-2]["rows"], meshes[-1]["rows"]))
        results.append({"nac": nac, "area_m2": area, "meshes": meshes,
                        "relative_mesh_delta_40_to_80": delta,
                        "screen_pass": delta < .01 and all(
                            m["imaginary_below_minus_0_1_thz"] == 0 for m in meshes)})
    return {"source_revision": REV, "source_sha256": INPUTS,
            "phonopy_version": phonopy.__version__, "scope": "harmonic isolated monolayer, not device",
            "results": results}


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp)
        fetch_inputs(path)
        print(json.dumps(run(path), indent=2, sort_keys=True, allow_nan=False))
