"""Purcell-assisted cooling coupled to a finitely replenished phonon mode."""
from math import isfinite

from materials_lab.kinetics import EV_J
from materials_lab.mode_balance import bose


def purcell_bath_dynamics(
    *,
    excited_fraction,
    phonon_occupation,
    pump_rate_s,
    gamma_total_s,
    gamma_useful_s,
    bath_occupation,
    phonon_thermalization_time_s,
    ions_per_mode,
    transition_energy_ev,
    phonon_energy_ev,
):
    """Evaluate the coupled population/mode ODE and its transient energy ledger.

    One effective phonon mode is shared by ``ions_per_mode`` identical ions.
    The anti-Stokes and reverse-Stokes event rates per ion are
    A*n*(1-p) and A*(n+1)*p. A thermal bath relaxes the mode occupation
    toward ``bath_occupation`` with time constant ``phonon_thermalization_time_s``.

    Positive bath power means heat leaves the cold bath and enters the mode.
    Positive storage rates mean energy accumulates in the mode or excited ions.
    The signed identity is
      P_bath + P_pump = P_useful + P_local + dU_mode/dt + dU_ions/dt.
    """
    values = (
        excited_fraction, phonon_occupation, pump_rate_s, gamma_total_s,
        gamma_useful_s, bath_occupation, phonon_thermalization_time_s,
        ions_per_mode, transition_energy_ev, phonon_energy_ev,
    )
    if not all(isfinite(value) for value in values):
        raise ValueError("finite dynamic state and model parameters required")
    if not 0 <= excited_fraction <= 1 or phonon_occupation < 0 or bath_occupation < 0:
        raise ValueError("invalid excited fraction or phonon occupation")
    if pump_rate_s < 0 or gamma_total_s <= 0 or not 0 <= gamma_useful_s <= gamma_total_s:
        raise ValueError("invalid optical transition rates")
    if phonon_thermalization_time_s <= 0 or ions_per_mode < 0:
        raise ValueError("positive thermalization time and nonnegative ions per mode required")
    if transition_energy_ev <= phonon_energy_ev or phonon_energy_ev <= 0:
        raise ValueError("positive pump and phonon energies required")

    bath_rate = (bath_occupation - phonon_occupation) / phonon_thermalization_time_s
    anti_stokes = pump_rate_s * phonon_occupation * (1 - excited_fraction)
    stokes = pump_rate_s * (phonon_occupation + 1) * excited_fraction
    net_cycles = anti_stokes - stokes
    population_rate = net_cycles - gamma_total_s * excited_fraction
    phonon_rate = bath_rate - ions_per_mode * net_cycles

    pump_energy_ev = transition_energy_ev - phonon_energy_ev
    cold_power = phonon_energy_ev * EV_J * bath_rate
    pump_power = pump_energy_ev * EV_J * ions_per_mode * net_cycles
    useful_power = transition_energy_ev * EV_J * gamma_useful_s * ions_per_mode * excited_fraction
    local_power = (transition_energy_ev * EV_J * (gamma_total_s - gamma_useful_s)
                   * ions_per_mode * excited_fraction)
    phonon_storage = phonon_energy_ev * EV_J * phonon_rate
    ion_storage = transition_energy_ev * EV_J * ions_per_mode * population_rate
    closure = cold_power + pump_power - useful_power - local_power - phonon_storage - ion_storage
    net_cooling = cold_power - local_power
    values = (
        bath_rate, anti_stokes, stokes, net_cycles, population_rate, phonon_rate,
        cold_power, pump_power, useful_power, local_power, phonon_storage,
        ion_storage, closure, net_cooling,
    )
    if not all(isfinite(value) for value in values):
        raise ValueError("dynamic rates or energy ledger exceed numeric range")
    return {
        "anti_stokes_rate_s_per_ion": anti_stokes,
        "stokes_rate_s_per_ion": stokes,
        "net_cycle_rate_s_per_ion": net_cycles,
        "phonon_bath_replenishment_rate_s_per_mode": bath_rate,
        "ion_net_phonon_drain_rate_s_per_mode": ions_per_mode * net_cycles,
        "population_derivative_s": population_rate,
        "phonon_derivative_s": phonon_rate,
        "cold_bath_power_w_per_mode": cold_power,
        "net_pump_power_w_per_mode": pump_power,
        "useful_optical_power_w_per_mode": useful_power,
        "local_optical_heat_w_per_mode": local_power,
        "phonon_storage_rate_w_per_mode": phonon_storage,
        "excited_storage_rate_w_per_mode": ion_storage,
        "energy_closure_w_per_mode": closure,
        "net_cooling_w_per_mode": net_cooling,
    }


def purcell_bath_cooling(
    *,
    pump_intensity_w_cm2,
    sigma_eff_cm2,
    transition_energy_ev,
    phonon_energy_ev,
    phonon_bath_temperature_k,
    phonon_thermalization_time_s,
    ions_per_mode,
    gamma_r_s,
    gamma_nr_s,
    purcell_factor,
    cavity_outcoupling,
    background_outcoupling=1.0,
):
    """Solve the stationary two-state-ion / finite-phonon-mode rate model.

    The mode is replenished by a thermal bath; it is not clamped to its Bose
    occupation. The ratio ``ions_per_mode`` converts per-ion transitions into
    the net depletion of one effective resonant phonon mode. The model assumes
    independent ions, one shared mode family, a Markovian linear bath, and
    weak-coupling Purcell-enhanced decay. It does not model cavity storage,
    reabsorption, spatial mode profiles, or collective SR coherences.
    """
    values = (
        pump_intensity_w_cm2, sigma_eff_cm2, transition_energy_ev,
        phonon_energy_ev, phonon_bath_temperature_k,
        phonon_thermalization_time_s, ions_per_mode, gamma_r_s,
        gamma_nr_s, purcell_factor, cavity_outcoupling,
        background_outcoupling,
    )
    if not all(isfinite(value) for value in values):
        raise ValueError("finite model inputs required")
    if (pump_intensity_w_cm2 < 0 or sigma_eff_cm2 <= 0
            or transition_energy_ev <= 0 or phonon_energy_ev <= 0
            or phonon_energy_ev >= transition_energy_ev
            or phonon_bath_temperature_k <= 0
            or phonon_thermalization_time_s <= 0 or ions_per_mode < 0
            or gamma_r_s <= 0 or gamma_nr_s < 0 or purcell_factor < 0):
        raise ValueError("invalid energies, rates, temperature or mode loading")
    if not 0 <= cavity_outcoupling <= 1 or not 0 <= background_outcoupling <= 1:
        raise ValueError("optical outcoupling fractions must lie in [0, 1]")

    bath_occupation = bose(phonon_energy_ev * 1000, phonon_bath_temperature_k)
    pump_energy_ev = transition_energy_ev - phonon_energy_ev
    pump_rate = sigma_eff_cm2 * pump_intensity_w_cm2 / (pump_energy_ev * EV_J)
    gamma_cavity = gamma_r_s * purcell_factor
    gamma_total = gamma_r_s + gamma_cavity + gamma_nr_s
    gamma_useful = background_outcoupling * gamma_r_s + cavity_outcoupling * gamma_cavity
    bath_rate = 1 / phonon_thermalization_time_s
    if not all(isfinite(value) for value in (pump_rate, gamma_cavity, gamma_total,
                                              gamma_useful, bath_rate)):
        raise ValueError("model rates exceed numeric range")

    def excited_at(occupation):
        denominator = pump_rate * (2 * occupation + 1) + gamma_total
        if not isfinite(denominator) or denominator <= 0:
            raise ValueError("unresolved optical population rate")
        return pump_rate * occupation / denominator

    def balance(occupation):
        excited = excited_at(occupation)
        drain = ions_per_mode * gamma_total * excited
        value = bath_rate * (bath_occupation - occupation) - drain
        if not isfinite(value):
            raise ValueError("unresolved phonon-mode balance")
        return value

    if bath_occupation == 0 or pump_rate == 0 or ions_per_mode == 0:
        phonon_occupation = bath_occupation
    else:
        lo, hi = 0.0, bath_occupation
        for _ in range(128):
            mid = lo + (hi - lo) / 2
            if mid == lo or mid == hi:
                break
            if balance(mid) > 0:
                lo = mid
            else:
                hi = mid
        phonon_occupation = lo + (hi - lo) / 2

    excited = excited_at(phonon_occupation)
    ledger = purcell_bath_dynamics(
        excited_fraction=excited,
        phonon_occupation=phonon_occupation,
        pump_rate_s=pump_rate,
        gamma_total_s=gamma_total,
        gamma_useful_s=gamma_useful,
        bath_occupation=bath_occupation,
        phonon_thermalization_time_s=phonon_thermalization_time_s,
        ions_per_mode=ions_per_mode,
        transition_energy_ev=transition_energy_ev,
        phonon_energy_ev=phonon_energy_ev,
    )

    # The 2x2 Jacobian has negative trace and positive determinant for
    # A>=0, Gamma>0, gamma_v>0, M>=0 and the stationary p<1/2.
    population_slope = pump_rate * (1 - 2 * excited)
    population_decay = pump_rate * (2 * phonon_occupation + 1) + gamma_total
    jacobian_trace = -population_decay - bath_rate - ions_per_mode * population_slope
    jacobian_determinant = (population_decay * bath_rate
                            + ions_per_mode * population_slope * gamma_total)
    if not isfinite(jacobian_trace) or not isfinite(jacobian_determinant):
        raise ValueError("linear stability coefficients exceed numeric range")

    phonon_ceiling = (phonon_energy_ev * EV_J * bath_occupation * bath_rate)
    result = {
        **ledger,
        "bath_occupation": bath_occupation,
        "phonon_occupation": phonon_occupation,
        "phonon_depletion_fraction": (
            (bath_occupation - phonon_occupation) / bath_occupation
            if bath_occupation > 0 else 0.0
        ),
        "excited_fraction": excited,
        "pump_rate_s": pump_rate,
        "gamma_total_s": gamma_total,
        "gamma_useful_s": gamma_useful,
        "gamma_cavity_s": gamma_cavity,
        "effective_external_yield": gamma_useful / gamma_total,
        "cooling_yield_threshold": pump_energy_ev / transition_energy_ev,
        "yield_margin": gamma_useful / gamma_total - pump_energy_ev / transition_energy_ev,
        "phonon_thermalization_rate_s": bath_rate,
        "phonon_thermalization_time_s": phonon_thermalization_time_s,
        "ions_per_mode": ions_per_mode,
        "gross_cold_w_per_mode": ledger["cold_bath_power_w_per_mode"],
        "phonon_bath_ceiling_w_per_mode": phonon_ceiling,
        "population_residual_s": ledger["population_derivative_s"],
        "phonon_residual_s": ledger["phonon_derivative_s"],
        "jacobian_trace_s": jacobian_trace,
        "jacobian_determinant_s2": jacobian_determinant,
        "linearly_stable": jacobian_trace < 0 and jacobian_determinant > 0,
    }
    if not all(isfinite(value) for value in result.values()):
        raise ValueError("stationary solution exceeds numeric range")
    return result
