"""Replay the passive-graph plus driven-cycle coupled design screen."""
import json

from materials_lab.coupled import active_entropy, required_active, thermal_rates
from materials_lab.kinetics import (
    cycle_affinity_from_energies,
    cycle_current_from_rates,
    cycle_powers,
    cycle_rates,
    cycle_stationary_distribution,
)
from materials_lab.passive import passive_entropy_production, passive_heat_flows


def _evaluate(ec, ew, degeneracies, cold, hot, ambient, load, pump,
              cold_fraction, conductance, rejection, sites, kc, kw, kh):
    rates = cycle_rates(ec, ew, cold, hot, kc, kw, kh, degeneracies)
    current = cycle_current_from_rates(rates)
    affinity = cycle_affinity_from_energies(ec, ew, cold, hot)
    stationary = cycle_stationary_distribution(rates)
    q, work, hot_rejection, cycle_entropy = cycle_powers(
        current, ec, ew, cold, hot, sites)
    available_work = (1 - cold_fraction) * pump
    active_fraction = min(1, available_work / work) if q > 0 and work > 0 else 0
    active = q * active_fraction
    used_work = work * active_fraction
    rejected = hot_rejection * active_fraction
    unused_work = max(0.0, available_work - used_work)
    cycle_entropy_used = cycle_entropy * active_fraction
    stage_entropy = active_entropy(cold, hot, active, available_work)
    entropy_residual = cycle_entropy_used + unused_work / hot - stage_entropy
    cold_rate, hot_rate = thermal_rates(
        cold, hot, ambient, load, pump, cold_fraction, conductance, rejection, active)
    return {
        "cold_gap_ev": ec,
        "work_gap_ev": ew,
        "state_degeneracies": list(degeneracies),
        "transition_rates_s_inv": dict(zip(
            ("cold_up", "cold_down", "work_forward", "work_reverse", "hot_down", "hot_up"),
            rates)),
        "stationary_state_probabilities": list(stationary),
        "cycle_current_per_site_s": current,
        "cycle_affinity_dimensionless": affinity,
        "cycle_entropy_production_w_k": cycle_entropy_used,
        "active_site_fraction": active_fraction,
        "cold_extraction_w": active,
        "work_draw_w": used_work,
        "hot_cycle_rejection_w": rejected,
        "unused_work_dump_w": unused_work,
        "active_stage_entropy_w_k": stage_entropy,
        "entropy_decomposition_residual_w_k": entropy_residual,
        "cold_energy_rate_w": cold_rate,
        "receiver_energy_rate_w": hot_rate,
        "whole_device_energy_closure_w": cold_rate + hot_rate,
    }


def _scenario(degeneracies, label, cold, hot, ambient, load, pump,
              cold_fraction, conductance, rejection, sites, required, kc, kw, kh):
    results = []
    for work_gap in (0.05, 1.5):
        rows = []
        for cold_gap_mev in range(1, 301):
            row = _evaluate(
                cold_gap_mev / 1000, work_gap, degeneracies, cold, hot, ambient,
                load, pump, cold_fraction, conductance, rejection, sites, kc, kw, kh)
            row["meets_required_active"] = row["cold_extraction_w"] >= required
            rows.append(row)
        best = max(rows, key=lambda row: row["cold_extraction_w"])
        entropy_admissible = [row for row in rows if row["active_stage_entropy_w_k"] >= -1e-12]
        best_admissible = max(
            entropy_admissible, key=lambda row: row["cold_extraction_w"], default=None)
        feasible = [row for row in rows if row["meets_required_active"]
                    and row["active_stage_entropy_w_k"] >= -1e-12]
        results.append({
            "work_gap_ev": work_gap,
            "grid_points": len(rows),
            "best_throughput": best,
            "best_entropy_admissible": best_admissible,
            "feasible_grid_points": len(feasible),
        })
    return {"label": label, "state_degeneracies": list(degeneracies), "work_gap_results": results}


def run():
    area, pump, cold_fraction = 0.0004, 100, 0.01
    cold, ambient, rejection, load = 310, 300, 5, 30
    conductance = 9.29e-7 / 1.30e-9 * area
    hot, required = required_active(
        load, pump, cold_fraction, conductance, rejection, cold, ambient)
    sites = area * 1e16
    kc = kw = kh = 1e12
    available_work = (1 - cold_fraction) * pump
    interface_edges = ((0, 1, conductance),)
    receiver_edges = ((0, 1, rejection),)
    return {
        "schema": 1,
        "scope": "coupled thermal balance and classical three-state cycle proxy; not a material prediction",
        "assumptions": {
            "area_m2": area,
            "site_density_m2": 1e16,
            "sites": sites,
            "reference_rates_s_inv": {"cold_down": kc, "work_forward": kw, "hot_down": kh},
            "cold_k": cold,
            "receiver_k": hot,
            "ambient_k": ambient,
            "external_load_w": load,
            "pump_w": pump,
            "cold_parasitic_fraction": cold_fraction,
            "available_work_w": available_work,
            "interface_conductance_w_k": conductance,
            "receiver_rejection_conductance_w_k": rejection,
            "required_active_w": required,
            "spectral_rate_data": "not supplied; reference rates are hypothetical",
        },
        "passive_reversible_graph": {
            "nodes": ["cold_region", "receiver"],
            "internal_edge_conductance_w_k": conductance,
            "heat_capacity_data": None,
            "numeric_generator": None,
            "numeric_symmetric_generator": None,
            "numeric_uniformized_kernel": None,
            "uniformization_step_s": None,
            "numeric_symmetric_kernel": None,
            "spectral_gap_s_inv": None,
            "generator_rule": "q_ij=G_ij/C_i; q_ii=-sum_{j!=i}q_ij",
            "reversible_measure_rule": "pi_i=C_i/sum_j(C_j)",
            "detailed_balance_rule": "pi_i*q_ij=G_ij/sum(C)=pi_j*q_ji",
            "symmetric_operator_rule": "S=diag(sqrt(pi))*Q*diag(1/sqrt(pi)); S_ij=G_ij/sqrt(C_i*C_j) off diagonal",
            "symmetric_null_vector_rule": "u_i=sqrt(pi_i); S*u=0; -S is positive semidefinite",
            "uniformization_rule": "tau=1/max(1,max_i(-q_ii)); P=I+tau*Q; P is nonnegative, row-stochastic and reversible",
            "symmetric_probability_rule": "A_ij=sqrt(P_ij*P_ji)=sqrt(pi_i/pi_j)*P_ij; A*sqrt(pi)=sqrt(pi)",
            "positive_eigenvector_rule": "sum(pi)=1, so sqrt(pi) is strictly positive, unit length and has eigenvalue 1",
            "spectral_gap_rule": "for a connected graph, lambda_1 is the smallest positive eigenvalue of -S and V decays at least as exp(-2*lambda_1*t)",
            "internal_heat_flows_w": list(passive_heat_flows((cold, hot), interface_edges)),
            "interface_entropy_production_w_k": passive_entropy_production(
                (cold, hot), interface_edges),
            "receiver_to_ambient_entropy_production_w_k": passive_entropy_production(
                (hot, ambient), receiver_edges),
            "boundary_note": "receiver-to-ambient rejection is an open boundary, not part of the closed reversible generator",
        },
        "degeneracy_sensitivity": [
            _scenario((1, 1, 1), "unit_weights_baseline", cold, hot, ambient, load,
                      pump, cold_fraction, conductance, rejection, sites, required, kc, kw, kh),
            _scenario((1, 2, 4), "synthetic_multiplicity_sensitivity_only", cold, hot,
                      ambient, load, pump, cold_fraction, conductance, rejection,
                      sites, required, kc, kw, kh),
        ],
        "limitations": [
            "state weights are illustrative, not measured electronic or phononic densities of states",
            "transition prefactors are hypothetical and not fitted spectral rates",
            "work edge is an ideal zero-entropy work reservoir",
            "reverse cycles are not dispatched and work recovery is not credited",
            "heat capacities are unavailable, so the passive generator is retained parametrically",
            "no coherent dynamics, saturation, optical export or device-scale validation",
        ],
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, sort_keys=True, allow_nan=False))
