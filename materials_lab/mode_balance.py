"""Occupation balance for a resonant three-phonon decay and its inverse."""
from math import expm1, isfinite

from materials_lab.kinetics import KB_EV


def bose(energy_mev, temperature_k):
    """Bose occupation for a positive-energy mode at a positive temperature."""
    if not all(isfinite(x) and x > 0 for x in (energy_mev, temperature_k)):
        raise ValueError("positive finite energy and temperature required")
    x = (energy_mev / temperature_k) / (1000 * KB_EV)
    if x > 700:
        return 0.0
    if x == 0:
        raise ValueError("occupation exceeds numeric range")
    value = 1 / expm1(x)
    if not isfinite(value):
        raise ValueError("occupation exceeds numeric range")
    return value


def _validate(*occupations):
    if not all(isfinite(n) and n >= 0 for n in occupations):
        raise ValueError("finite nonnegative occupations required")


def depletion_threshold(b, c):
    """Critical parent occupation for A <-> B+C, with fixed daughters."""
    _validate(b, c)
    lo, hi = min(b, c), max(b, c)
    if hi == 0:
        return 0.0
    return lo / (1 + (1 + lo) / hi)


def collision(a, b, c):
    """Net forward event rate divided by the common scattering prefactor.

    Assumes energy and momentum matching and independent bosonic modes.
    Positive means decay A -> B+C, negative means inverse coalescence.
    """
    _validate(a, b, c)
    # Algebraic cancellation of the cubic stimulated terms.
    result = a * (1 + b + c) - b * c
    if not isfinite(result):
        raise ValueError("collision exceeds numeric range")
    return result

def steady_parent(equilibrium, b, c, replenishment, sink, prefactor):
    """Stationary A occupation with fixed daughters and linear replenishment/sink.

    Rates in a consistent inverse-time unit. The sink is imposed, not a
    thermodynamically specified refrigerator or photon converter.
    """
    _validate(equilibrium, b, c, replenishment, sink, prefactor)
    # Convex combination of bath equilibrium, zero sink target, and
    # collision equilibrium. Reject an unresolved numerical denominator.
    exchange = prefactor * (1 + b + c)
    denominator = replenishment + sink + exchange
    if not isfinite(denominator) or denominator <= 0:
        raise ValueError("unresolved steady-state rate")
    result = (replenishment / denominator * equilibrium
              + exchange / denominator * depletion_threshold(b, c))
    if not isfinite(result):
        raise ValueError("stationary occupation exceeds numeric range")
    return result
