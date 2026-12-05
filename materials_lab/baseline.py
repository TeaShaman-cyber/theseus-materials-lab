"""Energy-only reference models; not predictions of material performance."""

from math import isfinite

STEFAN_BOLTZMANN = 5.670374419e-8


def radiation_w(hot_k: float, sink_k: float, area_m2: float) -> float:
    """Net blackbody exchange with a full-view black enclosure."""
    if not all(isfinite(x) for x in (hot_k, sink_k, area_m2)):
        raise ValueError("finite inputs required")
    if min(hot_k, sink_k) <= 0 or area_m2 < 0:
        raise ValueError("positive temperatures and nonnegative area required")
    return STEFAN_BOLTZMANN * area_m2 * (hot_k**4 - sink_k**4)


def junction_cooling_w(
    current_a: float, voltage_v: float, photon_ev: float, guided_yield: float
) -> float:
    """Idealized net extraction: guided optical output minus electrical input."""
    if not all(isfinite(x) for x in (current_a, voltage_v, photon_ev, guided_yield)):
        raise ValueError("finite inputs required")
    if min(current_a, voltage_v, photon_ev) < 0 or not 0 <= guided_yield <= 1:
        raise ValueError("nonnegative inputs and single-junction yield in [0, 1]")
    return current_a * (guided_yield * photon_ev - voltage_v)
