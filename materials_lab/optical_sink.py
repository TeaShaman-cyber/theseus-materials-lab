"""Weak-scattering sideband sink coupled to a fixed-daughter phonon proxy."""
from math import isclose, isfinite
from typing import NamedTuple

from materials_lab.mode_balance import collision, depletion_threshold


class Ledger(NamedTuple):
    """Energy rates per mode, in meV per unit time; positive heat is extracted."""

    parent: float
    anti_events: float
    stokes_events: float
    cold_heat: float
    hot_heat: float
    pump: float
    emitted: float
    escaped: float


def optical_parent(eq, b, c, gamma, scattering, anti, stokes):
    """Stationary parent occupation for nonnegative net optical damping."""
    if not all(isfinite(v) and v >= 0 for v in (eq, b, c, gamma, scattering, anti, stokes)):
        raise ValueError("finite nonnegative populations and rates required")
    if anti < stokes:
        raise ValueError("negative optical damping outside this screen")
    exchange = scattering * (1+b+c)
    denominator = gamma + exchange + (anti-stokes)
    if not isfinite(denominator) or denominator <= 0:
        raise ValueError("unresolved stationary rate")
    parent = (gamma/denominator*eq + exchange/denominator*depletion_threshold(b, c)
              + stokes/denominator)
    if not isfinite(parent):
        raise ValueError("unresolved occupation")
    return parent


def sideband_ledger(energies, pump_energy, populations, rates, escape):
    """Scattered pump only; all unescaped sidebands heat the receiver.

    No pump recycling, unscattered absorption, optical entropy or rate calibration.
    The fixed cold/hot baths sustain daughter occupations.
    """
    ea, eb, ec = energies
    if not all(isfinite(v) and v > 0 for v in (*energies, pump_energy)):
        raise ValueError("positive finite energies required")
    if not isclose(ea, eb+ec, rel_tol=1e-12, abs_tol=0) or pump_energy <= ea:
        raise ValueError("resonance and positive Stokes photon energy required")
    if not 0 <= escape <= 1:
        raise ValueError("escape fraction outside unit interval")
    eq, b, c = populations
    gamma, scattering, anti, stokes = rates
    n = optical_parent(eq, b, c, *rates)
    j = scattering*collision(n, b, c)
    fas, fs = anti*n, stokes*(n+1)
    cold = -eb*j
    hot = ea*gamma*(eq-n)-ec*j
    pump = pump_energy*(fas+fs)
    emitted = (pump_energy+ea)*fas+(pump_energy-ea)*fs
    escaped = escape*emitted
    result = Ledger(n, fas, fs, cold, hot-(emitted-escaped), pump, emitted, escaped)
    if not all(isfinite(v) for v in result):
        raise ValueError("unresolved energy rate")
    return result
