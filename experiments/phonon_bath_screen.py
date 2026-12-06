"""Screen finite phonon replenishment against ions-per-mode and optical yield."""
import json

from materials_lab.phonon_bath import purcell_bath_cooling

TARGET_W = 30.0
TAU_SCENARIOS = (
    ("1_184_ps_YAG_50meV_3ph_RTA_proxy", 1.1844e-12),
    ("7_99_ps_Si_50meV_scattering_proxy", 7.99287e-12),
    ("15_ps_interlayer_anchor", 15e-12),
    ("40_ps_interlayer_anchor", 40e-12),
    ("0_85_ns_40GHz_LA_anchor", .85e-9),
    ("1_us_sensitivity_only", 1e-6),
)
ION_LOADINGS = (1e4, 1e6, 1e8, 1e10, 1e12)
OPTICAL_SCENARIOS = (
    {"name": "hBN_SiN_photonic_benchmark", "purcell_factor": .86,
     "cavity_outcoupling": .46},
    {"name": "hypothetical_high_Purcell_99pct_output", "purcell_factor": 1e4,
     "cavity_outcoupling": .99},
    {"name": "hypothetical_high_Purcell_95pct_output", "purcell_factor": 1e4,
     "cavity_outcoupling": .95},
)


def run():
    base = {
        "pump_intensity_w_cm2": 1e7,
        "sigma_eff_cm2": 1e-22,
        "transition_energy_ev": 1.24,
        "phonon_energy_ev": .05,
        "phonon_bath_temperature_k": 300,
        "gamma_r_s": 625,
        "gamma_nr_s": 0,
        "background_outcoupling": 1.0,
    }
    rows = []
    for tau_name, tau in TAU_SCENARIOS:
        for ions_per_mode in ION_LOADINGS:
            for optical in OPTICAL_SCENARIOS:
                row = purcell_bath_cooling(
                    **base,
                    phonon_thermalization_time_s=tau,
                    ions_per_mode=ions_per_mode,
                    purcell_factor=optical["purcell_factor"],
                    cavity_outcoupling=optical["cavity_outcoupling"],
                )
                eta = row["effective_external_yield"]
                net_fraction = (1 - base["transition_energy_ev"]
                                * (1 - eta) / base["phonon_energy_ev"])
                net_ceiling = row["phonon_bath_ceiling_w_per_mode"] * net_fraction
                net_power = row["net_cooling_w_per_mode"]
                rows.append({
                    "thermalization_scenario": tau_name,
                    "phonon_thermalization_time_s": tau,
                    "ions_per_mode": ions_per_mode,
                    "optical_scenario": optical["name"],
                    "purcell_factor_effective": optical["purcell_factor"],
                    "cavity_outcoupling": optical["cavity_outcoupling"],
                    "phonon_occupation": row["phonon_occupation"],
                    "bath_occupation": row["bath_occupation"],
                    "phonon_depletion_fraction": row["phonon_depletion_fraction"],
                    "excited_fraction": row["excited_fraction"],
                    "net_cycle_rate_s_per_ion": row["net_cycle_rate_s_per_ion"],
                    "gross_cold_w_per_mode": row["gross_cold_w_per_mode"],
                    "net_pump_power_w_per_mode": row["net_pump_power_w_per_mode"],
                    "useful_optical_power_w_per_mode": row["useful_optical_power_w_per_mode"],
                    "local_optical_heat_w_per_mode": row["local_optical_heat_w_per_mode"],
                    "phonon_storage_rate_w_per_mode": row["phonon_storage_rate_w_per_mode"],
                    "excited_storage_rate_w_per_mode": row["excited_storage_rate_w_per_mode"],
                    "net_cooling_w_per_mode": net_power,
                    "effective_external_yield": eta,
                    "cooling_yield_threshold": row["cooling_yield_threshold"],
                    "phonon_bath_ceiling_w_per_mode": row["phonon_bath_ceiling_w_per_mode"],
                    "net_cooling_ceiling_w_per_mode": net_ceiling,
                    "required_modes_for_30w": TARGET_W / net_power if net_power > 0 else None,
                    "minimum_modes_at_bath_ceiling_for_30w": (
                        TARGET_W / net_ceiling if net_ceiling > 0 else None
                    ),
                    "energy_closure_w_per_mode": row["energy_closure_w_per_mode"],
                    "population_residual_s": row["population_residual_s"],
                    "phonon_residual_s": row["phonon_residual_s"],
                    "linearly_stable": row["linearly_stable"],
                })
    return {
        "schema": 1,
        "scope": "one effective resonant phonon mode shared by M identical ions; Markovian bath; CW weak-coupling rate model",
        "target_load_w": TARGET_W,
        "parameters": {
            **base,
            "pump_energy_ev": base["transition_energy_ev"] - base["phonon_energy_ev"],
            "pump_cross_section_status": "Alice-relayed estimate; not independently measured",
            "bare_radiative_rate_status": "Alice-relayed illustrative value; not material-calibrated",
            "background_outcoupling": "optimistic unit-extraction reference channel",
            "ions_per_mode": "sensitivity variable; no measured resonant mode density supplied",
        },
        "thermalization_time_provenance": {
            "1_184_ps_YAG_50meV_3ph_RTA_proxy": (
                "Phonix v2026.03.28.1 Y3Al5O12 mp-3050 and mp-3050-volrelax; "
                "7x7x7 49-51 meV band q-point-weighted medians at 300 K are "
                "1.1888467 ps and 1.1799544 ps; central representative 1.1844 ps. "
                "This is an ALAMODE three-phonon LASSO RTA mode lifetime with "
                "isotope scattering; clean-isotope medians are 1.1963443 and "
                "1.1853333 ps, and 3ph-only medians are 1.2048726 and "
                "1.2006598 ps. 15/180 and 13/175 band rows have suspicious "
                "isotope linewidths above 1e3 cm^-1; no four-phonon calculation "
                "is present. Used as a first-order proxy, not a direct measurement "
                "of tau_v. Specific q/branch selection, Yb doping, full collision-operator "
                "coupling and mode overlap remain unresolved."
            ),
            "7_99_ps_Si_50meV_scattering_proxy": (
                "Median intrinsic 3+4-phonon scattering lifetime 7.99287 ps "
                "for 41 Si phonon branches/q-points in the 49-51 meV band at "
                "300 K; calculated from Materials Cloud record 3ennk-7qq54 "
                "using the conversion in its figure-imse.ipynb. Cross-material "
                "proxy only: Si is not YAG/Yb:YAG, and a mode lifetime is not "
                "identical to the effective bath-relaxation time tau_v."
            ),
            "15_ps_interlayer_anchor": "15 ps fastest effective interfacial phonon scattering channel in MoSe2/WSe2; not the lifetime of this 50 meV mode",
            "40_ps_interlayer_anchor": "40 ps upper end of fastest interfacial phonon scattering channels; not the lifetime of this 50 meV mode",
            "0_85_ns_40GHz_LA_anchor": "0.85 ± 0.2 ns measured lifetime of near-40 GHz longitudinal acoustic phonons in MoSe2/WSe2; different branch/frequency",
            "1_us_sensitivity_only": "chosen sensitivity point; no material measurement claimed",
        },
        "optical_scenarios": OPTICAL_SCENARIOS,
        "rows": rows,
        "limitations": (
            "Thermalization-time anchors are not calibrated for the 50 meV mode. "
            "The hBN/SiN Purcell/coupling benchmark is from a different system, not a cooling device. "
            "No mode density, volume, pump electrical efficiency, spatial overlap, cavity storage, "
            "reabsorption, receiver heat rejection, or SR coherence is modeled. "
            "Required mode counts are conditional scale indicators, not device predictions."
        ),
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, sort_keys=True, allow_nan=False))
