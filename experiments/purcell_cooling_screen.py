"""Reproduce the Alice CW proxy and screen Purcell/output-loss tradeoffs."""
import json

from materials_lab.mode_balance import bose
from materials_lab.purcell_cooling import purcell_cooling


def _row(phi, fp, eta_c, nr_ratio, params):
    row = purcell_cooling(
        **{**params, "pump_intensity_w_cm2": phi,
           "gamma_nr_s": params["gamma_r_s"] * nr_ratio},
        purcell_factor=fp,
        cavity_outcoupling=eta_c,
    )
    threshold = row["cooling_yield_threshold"]
    required_eta = None if fp == 0 else (
        threshold * (1 + fp + nr_ratio) - params["background_outcoupling"]
    ) / fp
    return {
        "pump_intensity_w_cm2": phi,
        "purcell_factor_effective": fp,
        "cavity_outcoupling": eta_c,
        "nonradiative_over_bare_radiative": nr_ratio,
        "excited_fraction": row["excited_fraction"],
        "net_cycle_rate_s": row["net_cycle_rate_s"],
        "effective_external_yield": row["effective_external_yield"],
        "cooling_yield_threshold": threshold,
        "required_cavity_outcoupling": required_eta,
        "gross_cold_w_cm3": row["gross_cold_w_cm3"],
        "local_optical_heat_w_cm3": row["local_optical_heat_w_cm3"],
        "useful_optical_w_cm3": row["useful_optical_w_cm3"],
        "net_pump_w_cm3": row["net_pump_w_cm3"],
        "net_cooling_w_cm3": row["net_cooling_w_cm3"],
        "energy_closure_w_cm3": row["energy_closure_w_cm3"],
    }


def run():
    params = {
        "pump_intensity_w_cm2": 1e7,
        "sigma_eff_cm2": 1e-22,
        "transition_energy_ev": 1.24,
        "phonon_energy_ev": 0.05,
        "phonon_occupation": bose(50, 300),
        "gamma_r_s": 625,
        "gamma_nr_s": 0,
        "ion_density_cm3": 2e20,
        "background_outcoupling": 1.0,
    }
    cw = [
        _row(phi, 0, 1, 0, params)
        for phi in (1e3, 1e4, 1e5, 1e6, 1e7)
    ]
    grid = [
        _row(1e7, fp, eta, nr, params)
        for nr in (0, 1, 100, 1000)
        for fp in (0, 1, 10, 100, 1000, 10000)
        for eta in (.95, .96, .98, .99, 1.0)
    ]
    return {
        "schema": 1,
        "scope": "fixed phonon bath, single-ion CW rate model; no SR, cavity storage or phonon replenishment",
        "parameters": {
            **params,
            "pump_energy_ev": params["transition_energy_ev"] - params["phonon_energy_ev"],
            "temperature_k_for_bose_occupation": 300,
            "pump_cross_section_status": "Alice's estimate, not independently measured",
            "gamma_r_status": "Alice's Yb-like illustrative value, not material-validated",
            "purcell_factor_status": "effective rate ratio after linewidth overlap, swept hypothetically",
            "background_outcoupling": "optimistic unit-extraction reference channel",
        },
        "alice_cw_reproduction": cw,
        "purcell_outcoupling_grid_at_1e7_w_cm2": grid,
        "cooling_condition": "(eta_bg*gamma_r + eta_c*gamma_cav)/(gamma_r+gamma_cav+gamma_nr) > pump_energy/transition_energy",
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, sort_keys=True, allow_nan=False))
