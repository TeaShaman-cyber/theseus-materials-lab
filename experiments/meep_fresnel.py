"""Independent 1D FDTD check of a lossless dielectric interface."""
import json
import math
import sys
from pathlib import Path

from materials_lab.optics import planar_rt


def check(rows):
    expected_r, expected_t = planar_rt(1, 2, [], 0.87, 0, "s")
    for row in rows:
        r, t = row["R"], row["T"]
        if not all(math.isfinite(x) for x in (r, t)):
            raise ValueError("nonfinite flux")
        if max(abs(r - expected_r), abs(t - expected_t), abs(r + t - 1)) > 0.003:
            raise ValueError(f"Fresnel benchmark failed: {row}")
    if max(abs(rows[0][key] - rows[1][key]) for key in ("R", "T")) > 0.002:
        raise ValueError("resolution sensitivity exceeds tolerance")


def simulate(mp, resolution):
    freq = 1 / 0.87
    def setup(geometry):
        sim = mp.Simulation(
            cell_size=mp.Vector3(0, 0, 12), dimensions=1,
            boundary_layers=[mp.PML(2)], resolution=resolution,
            geometry=geometry,
            sources=[mp.Source(mp.GaussianSource(freq, fwidth=0.15 * freq),
                               component=mp.Ex, center=mp.Vector3(z=-3))],
        )
        refl = sim.add_flux(freq, 0, 1, mp.FluxRegion(center=mp.Vector3(z=-2)))
        tran = sim.add_flux(freq, 0, 1, mp.FluxRegion(center=mp.Vector3(z=2)))
        return sim, refl, tran

    sim, refl, tran = setup([])
    sim.run(until_after_sources=100)
    incident = mp.get_fluxes(tran)[0]
    reflected_data = sim.get_flux_data(refl)
    sim.reset_meep()
    sim, refl, tran = setup([
        mp.Block(center=mp.Vector3(z=3), size=mp.Vector3(mp.inf, mp.inf, 6),
                 material=mp.Medium(index=2)),
    ])
    sim.load_minus_flux_data(refl, reflected_data)
    sim.run(until_after_sources=100)
    r = -mp.get_fluxes(refl)[0] / incident
    t = mp.get_fluxes(tran)[0] / incident
    sim.reset_meep()
    return {"resolution": resolution, "R": r, "T": t, "closure": r + t - 1}


def main():
    import meep as mp

    rows = [simulate(mp, resolution) for resolution in (40, 80)]
    expected = planar_rt(1, 2, [], 0.87, 0, "s")
    Path(sys.argv[1]).write_text(json.dumps({
        "meep_version": mp.__version__, "wavelength_um": 0.87,
        "expected_R": expected[0], "expected_T": expected[1], "runs": rows,
    }, indent=2) + "\n")
    check(rows)


if __name__ == "__main__":
    main()
