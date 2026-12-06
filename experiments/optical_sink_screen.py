"""Conditional rate/energy screen for a driven three-phonon sideband sink."""
import json

from materials_lab.mode_balance import bose, depletion_threshold
from materials_lab.optical_sink import sideband_ledger

MEV_J = 1.602176634e-22


def run():
    energies = (18, 16, 2)
    populations = tuple(bose(e, t) for e, t in zip(energies, (326, 310, 326)))
    _, b, c = populations
    crit = depletion_threshold(b, c)
    target = 35.57  # comparison target only, not a solved thermal equilibrium
    rows = []
    for anti in (.1, 1, 10):
        for ratio in (0, .05, .25, .5):
            stokes = ratio*anti
            for pump in (50, 1500):
                for escape in (1, .999, .99):
                    ledger = sideband_ledger(energies, pump, populations,
                                             (1, .2, anti, stokes), escape)
                    cold, hot = ledger.cold_heat, ledger.hot_heat
                    extracted = cold+hot
                    rows.append({
                        "anti_over_gamma": anti, "stokes_over_anti": ratio,
                        "pump_mev": pump, "escape": escape,
                        "parent": ledger.parent,
                        "cold_mev_per_gamma": cold, "hot_mev_per_gamma": hot,
                        "pump_mev_per_gamma": ledger.pump,
                        "escaped_mev_per_gamma": ledger.escaped,
                        "total_heat_extracted_mev_per_gamma": extracted,
                        "closure_mev_per_gamma": extracted+ledger.pump-ledger.escaped,
                        "escape_threshold_for_total_extraction": ledger.pump/ledger.emitted,
                        "scattered_pump_w_for_target": target*ledger.pump/cold if cold > 0 else None,
                        "required_mode_count_times_gamma_s_inv": target/(cold*MEV_J) if cold > 0 else None,
                    })
    return {"schema": 1, "scope": "hypothetical normalized rates, fixed daughter baths",
            "energies_mev": energies, "temperatures_k": [326, 310, 326],
            "target_cold_w": target, "parent_threshold": crit,
            "critical_stokes_to_anti_ratio_at_infinite_drive": crit/(1+crit),
            "necessary_net_reverse_events_s": target/(energies[1]*MEV_J),
            "ideal_single_pass_pump_lower_bound_w": {
                str(pump): target*pump/energies[1] for pump in (50, 1500)},
            "rows": rows,
            "limitations": "scattered pump only; no photon recycling, entropy, physical K coupling, rate density or device equilibrium; loss thermalized at hot receiver"}


if __name__ == "__main__":
    print(json.dumps(run(), sort_keys=True, indent=2, allow_nan=False))
