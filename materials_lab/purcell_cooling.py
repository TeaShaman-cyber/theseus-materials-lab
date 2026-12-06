"""Bath-clamped anti-Stokes cycle with separate Purcell and extraction channels."""
from math import isfinite

from materials_lab.kinetics import EV_J


def purcell_cooling(
    *,
    pump_intensity_w_cm2,
    sigma_eff_cm2,
    transition_energy_ev,
    phonon_energy_ev,
    phonon_occupation,
    gamma_r_s,
    gamma_nr_s,
    purcell_factor,
    cavity_outcoupling,
    ion_density_cm3,
    background_outcoupling=1.0,
):
    """Return steady single-ion rates and a signed volumetric heat ledger.

    The resonant pump photon has energy transition_energy_ev-phonon_energy_ev.
    Its absorption with one phonon excites the ion at rate A*n*(1-p);
    the reverse Stokes event returns a pump photon and creates a phonon at
    rate A*(n+1)*p. Here A=sigma*intensity/E_pump.

    The excited ion decays through bare radiative, cavity-assisted radiative,
    and nonradiative channels. ``purcell_factor`` is an *effective* cavity
    rate enhancement after spectral overlap/dephasing, not necessarily the
    canonical Q/V Purcell factor. ``cavity_outcoupling`` is the fraction of
    cavity-mediated decay reaching the useful external optical port.

    Phonon occupation is clamped by a bath in this first screen; there is no
    phonon-replenishment dynamics, cavity storage, reabsorption, or SR burst.
    Non-useful optical decay is assumed to thermalize in the cold body.
    Positive net_cooling_w_cm3 means heat leaves that body.
    """
    values = (
        pump_intensity_w_cm2, sigma_eff_cm2, transition_energy_ev,
        phonon_energy_ev, phonon_occupation, gamma_r_s, gamma_nr_s,
        purcell_factor, cavity_outcoupling, ion_density_cm3,
        background_outcoupling,
    )
    if not all(isfinite(value) for value in values):
        raise ValueError("finite model inputs required")
    if (pump_intensity_w_cm2 < 0 or sigma_eff_cm2 <= 0
            or transition_energy_ev <= 0 or phonon_energy_ev <= 0
            or phonon_energy_ev >= transition_energy_ev
            or phonon_occupation < 0 or gamma_r_s <= 0
            or gamma_nr_s < 0 or purcell_factor < 0
            or ion_density_cm3 <= 0):
        raise ValueError("invalid energies, rates, occupation or density")
    if not 0 <= cavity_outcoupling <= 1 or not 0 <= background_outcoupling <= 1:
        raise ValueError("optical outcoupling fractions must lie in [0, 1]")

    pump_energy_ev = transition_energy_ev - phonon_energy_ev
    pump_rate = sigma_eff_cm2 * pump_intensity_w_cm2 / (pump_energy_ev * EV_J)
    cavity_rate = gamma_r_s * purcell_factor
    total_decay = gamma_r_s + cavity_rate + gamma_nr_s
    useful_decay = (background_outcoupling * gamma_r_s
                    + cavity_outcoupling * cavity_rate)
    denominator = pump_rate * (2 * phonon_occupation + 1) + total_decay
    if not all(isfinite(value) for value in (pump_rate, cavity_rate, total_decay,
                                              useful_decay, denominator)) or denominator <= 0:
        raise ValueError("model rates exceed numeric range")

    excited = pump_rate * phonon_occupation / denominator
    anti_stokes = pump_rate * phonon_occupation * (1 - excited)
    stokes = pump_rate * (phonon_occupation + 1) * excited
    net_cycles = anti_stokes - stokes
    decay_cycles = total_decay * excited
    useful_yield = useful_decay / total_decay
    threshold = pump_energy_ev / transition_energy_ev

    gross_cold = phonon_energy_ev * EV_J * net_cycles * ion_density_cm3
    net_pump = pump_energy_ev * EV_J * net_cycles * ion_density_cm3
    useful_optical = transition_energy_ev * EV_J * useful_decay * excited * ion_density_cm3
    local_optical_heat = (transition_energy_ev * EV_J
                          * (total_decay - useful_decay) * excited * ion_density_cm3)
    net_cooling = gross_cold - local_optical_heat
    energy_closure = gross_cold + net_pump - useful_optical - local_optical_heat
    population_residual = anti_stokes - stokes - decay_cycles
    if not all(isfinite(value) for value in (
        excited, anti_stokes, stokes, net_cycles, decay_cycles, useful_yield,
        gross_cold, net_pump, useful_optical, local_optical_heat,
        net_cooling, energy_closure, population_residual,
    )):
        raise ValueError("unresolved energy or population ledger")
    if not 0 <= excited < 0.5 or net_cycles < -1e-10:
        raise ValueError("unphysical stationary population or net cycle rate")

    return {
        "pump_energy_ev": pump_energy_ev,
        "pump_rate_s": pump_rate,
        "excited_fraction": excited,
        "anti_stokes_rate_s": anti_stokes,
        "stokes_rate_s": stokes,
        "net_cycle_rate_s": net_cycles,
        "gamma_r_s": gamma_r_s,
        "gamma_cavity_s": cavity_rate,
        "gamma_nr_s": gamma_nr_s,
        "gamma_total_s": total_decay,
        "gamma_useful_s": useful_decay,
        "effective_external_yield": useful_yield,
        "cooling_yield_threshold": threshold,
        "yield_margin": useful_yield - threshold,
        "gross_cold_w_cm3": gross_cold,
        "net_pump_w_cm3": net_pump,
        "useful_optical_w_cm3": useful_optical,
        "local_optical_heat_w_cm3": local_optical_heat,
        "net_cooling_w_cm3": net_cooling,
        "energy_closure_w_cm3": energy_closure,
        "population_residual_s": population_residual,
    }
