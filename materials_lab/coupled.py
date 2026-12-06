"""Two-region steady heat balances; ideal-work drive, no optical export yet."""
from math import isfinite

from materials_lab.passive import passive_heat_flows


def _check(pump, cold_fraction, conductance, rejection, *temps):
    values = (pump, cold_fraction, conductance, rejection, *temps)
    if not all(isfinite(x) for x in values):
        raise ValueError("finite values required")
    if pump < 0 or conductance < 0 or not 0 <= cold_fraction <= 1:
        raise ValueError("invalid pump, conductance or loss fraction")
    if rejection <= 0 or min(temps) <= 0:
        raise ValueError("positive rejection conductance and temperatures required")


def _nonnegative(value):
    if not isfinite(value) or value < 0:
        raise ValueError("finite nonnegative power required")


def required_active(load, pump, cold_fraction, conductance, rejection, cold, ambient):
    """Return receiver K and signed required active heat transfer W.

    Negative required transfer means passive cooling exceeds the target load
    at these boundary conditions, not a negative required pump.
    """
    _check(pump, cold_fraction, conductance, rejection, cold, ambient)
    _nonnegative(load)
    hot = ambient + (load + pump) / rejection
    return hot, load + cold_fraction * pump + conductance * (hot - cold)


def capacity(active, pump, cold_fraction, conductance, rejection, cold, ambient):
    """Signed steady external heat load W; not a material prediction."""
    _check(pump, cold_fraction, conductance, rejection, cold, ambient)
    _nonnegative(active)
    return (active - cold_fraction * pump - conductance *
            (ambient - cold + pump / rejection)) / (1 + conductance / rejection)


def thermal_rates(cold, hot, ambient, load, pump, cold_fraction, conductance,
                  rejection, active):
    """Return rates of stored energy (W), not temperature derivatives."""
    _check(pump, cold_fraction, conductance, rejection, cold, hot, ambient)
    _nonnegative(load)
    _nonnegative(active)
    cold_flow, hot_flow = passive_heat_flows((cold, hot), ((0, 1, conductance),))
    return (load + cold_fraction * pump + cold_flow - active,
            active + (1 - cold_fraction) * pump + hot_flow - rejection * (hot - ambient))


def active_entropy(cold, hot, active, work):
    """Necessary stage entropy production W/K for ideal work, all rejected hot."""
    _check(work, 0, 0, 1, cold, hot)
    _nonnegative(active)
    return (active + work) / hot - active / cold
