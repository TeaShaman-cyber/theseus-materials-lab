"""Read archived WSe2 DFPT q stars, without executing upstream software."""
import argparse
import hashlib
import json
from math import sqrt
from pathlib import Path
from zipfile import ZipFile

from materials_lab.heat_capacity import KB, PLANCK, mode_cv, sheet_cv
from materials_lab.qe_mesh import gamma_zero_mesh, parse_star

ARCHIVE_SHA = "a47a828a526c8b200eb64a8036acb6ba1723c77745db039ec8baedf71d046b86"
FC_ID = "2f96d60f-e66e-43b1-8861-b4496fe8076a"
DYN_ID = "d8cc5c42-9668-4e6c-aedc-0ded8b516390"
CORRECTED_GAMMA = "nodes/79/26/16c9-7384-42d7-bf0c-85e3765900ef/path/phonon_frequencies.dat"
TEMPS = (200, 250, 300, 310, 326, 360)


def run(path):
    with path.open("rb") as source:
        if hashlib.file_digest(source, "sha256").hexdigest() != ARCHIVE_SHA:
            raise ValueError("source archive hash mismatch")
    with ZipFile(path) as archive:
        data = json.loads(archive.read("data.json"))
        nodes = data["export_data"]["Node"]
        key = next(k for k, v in nodes.items() if v["uuid"] == FC_ID)
        attrs = data["node_attributes"][key]
        if (attrs["number_of_atoms"] != 3 or attrs["qpoints_mesh"] != [8, 8, 1]
                or sorted(a[0] for a in attrs["atom_list"]) != ["Se", "Se", "W"]):
            raise ValueError("unexpected source structure")
        a, b, _ = attrs["cell"]
        area = sqrt(sum((a[i]*b[j]-a[j]*b[i])**2
                        for i, j in ((0, 1), (0, 2), (1, 2)))) * 1e-20
        mesh = {}
        prefix = "nodes/" + DYN_ID[:2] + "/" + DYN_ID[2:4] + "/" + DYN_ID[4:]
        for index in range(1, 11):
            filename = prefix + f"/path/DYN_MAT/dynamical-matrix-{index}"
            star = parse_star(archive.read(filename).decode())
            if mesh.keys() & star.keys():
                raise ValueError("overlapping irreducible q stars")
            mesh.update(star)
        if mesh.keys() != {(i, j) for i in range(8) for j in range(8)}:
            raise ValueError("incomplete Brillouin zone mesh")
        # The authors' matdyn output is along a band path, not a full mesh.
        lines = archive.read(CORRECTED_GAMMA).decode().splitlines()
        published_gamma = tuple(map(float, (lines[2] + " " + lines[3]).split()))
        if (tuple(map(float, lines[1].split())) != (0, 0, 0)
                or len(published_gamma) != 9 or published_gamma[:3] != (0, 0, 0)):
            raise ValueError("published corrected Gamma does not show translation zeros")
    corrected = gamma_zero_mesh(mesh)
    fine = list(corrected.values())
    coarse = [row for (i, j), row in corrected.items() if i % 2 == 0 and j % 2 == 0]
    negative = [v for row in mesh.values() for v in row if v < 0]
    rows = []
    for t in TEMPS:
        cv = sheet_cv(fine, area, t)
        cv_coarse = sheet_cv(coarse, area, t)
        excluded = sum(mode_cv(v, t) for row in mesh.values() for v in row if v >= 0)
        rows.append({"temperature_k": t, "gamma_zero_cv_j_m2_k": cv,
                     "raw_excluding_negative_cv_j_m2_k": excluded/64/area,
                     "subset_4x4_cv_j_m2_k": cv_coarse,
                     "relative_subset_difference": abs(cv_coarse/cv-1),
                     "illustrative_4cm2_capacity_j_k": cv*.0004})
    max_f = max(v for row in fine for v in row)
    return {"schema": 1, "source": "https://doi.org/10.24435/materialscloud:gf-3n",
            "archive_sha256": ARCHIVE_SHA, "force_constants_uuid": FC_ID,
            "dynamical_matrices_uuid": DYN_ID, "primitive_area_m2": area,
            "grid": [8, 8, 1], "q_points": len(mesh), "branches": 9,
            "raw_negative_frequencies_thz": negative, "raw_gamma_thz": mesh[(0, 0)],
            "published_corrected_gamma_cm_inv": published_gamma,
            "max_sampled_frequency_thz": max_f,
            "max_sampled_phonon_energy_mev": PLANCK*1e12*max_f/1.602176634e-22,
            "classical_limit_j_m2_k": 9*KB/area, "rows": rows,
            "scope": "isolated monolayer harmonic raw DFPT grid with Gamma-only zero correction; not a full invariance-corrected mesh or converged device heat capacity"}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    args = parser.parse_args()
    print(json.dumps(run(args.archive), indent=2, sort_keys=True, allow_nan=False))
