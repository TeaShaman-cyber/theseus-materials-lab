"""Stationary mean-field cavity coupled to a thermal carrier ladder."""
from math import exp, isfinite

from materials_lab.kinetics import KB_EV
from materials_lab.mode_balance import bose


def _populations(powers, sums, down, forward, reverse):
    """Positive stationary weights of a ladder with a terminal reset pair."""
    steps = len(powers)-1
    span = sums[-1]
    bottom = down+forward*span
    top = down*powers[-1]+reverse*span
    weights = [(powers[i]*sums[steps-i]*bottom+sums[i]*top)/span
               for i in range(steps+1)]
    norm = sum(weights)
    if not isfinite(norm) or norm <= 0:
        raise ValueError("unresolved stationary populations")
    return tuple(w/norm for w in weights)


def cavity_balance(steps, gap, cold, hot, work, down, radiative, nonradiative,
                   sites, out, loss):
    """Per-mode net energy rates in meV/time; ideal work on each reset.

    All photon ports and the nonradiative bath have temperature hot.
    Equal-degeneracy, independent sites; mean-field population factorization.
    No coherent field or actual band/rate calibration.
    """
    if type(steps) is not int or not 1 <= steps <= 512:
        raise ValueError("invalid ladder length")
    if not all(isfinite(v) and v > 0 for v in (gap, cold, hot, down, radiative, sites)):
        raise ValueError("positive finite ladder parameters required")
    if not all(isfinite(v) and v >= 0 for v in (work, nonradiative, out, loss)):
        raise ValueError("nonnegative finite work and loss rates required")
    kappa = out+loss
    if not isfinite(kappa) or kappa <= 0:
        raise ValueError("positive finite photon damping required")
    heat = steps*gap
    energy = heat+work
    a = exp(-gap/(1000*KB_EV*cold))
    b = exp(-energy/(1000*KB_EV*hot))
    powers, sums = [1.0], [0.0]
    for _ in range(steps):
        sums.append(sums[-1]+powers[-1])
        powers.append(powers[-1]*a)
    bath = bose(energy, hot)
    upper = max(bath, bose(heat, cold))

    def state(n):
        forward = radiative*(n+1)+nonradiative
        reverse = radiative*n+nonradiative*b
        p = _populations(powers, sums, down, forward, reverse)
        rad = sites*radiative*((n+1)*p[-1]-n*p[0])
        nr = sites*nonradiative*(p[-1]-b*p[0])
        return p, rad, nr

    lo, hi = 0.0, upper
    for _ in range(80):
        n = (lo+hi)/2
        _, rad, _ = state(n)
        if rad > kappa*(n-bath):
            lo = n
        else:
            hi = n
    n = (lo+hi)/2
    p, rad, nr = state(n)
    current = rad+nr
    guided = energy*out*(n-bath)
    local = energy*(loss*(n-bath)+nr)
    result = {"photons": n, "bath_photons": bath, "inversion": p[-1]-p[0],
              "cold": heat*current, "work": work*current, "guided": guided,
              "local": local, "entropy": (guided+local)/hot-heat*current/cold,
              "radiative_events": rad, "nonradiative_events": nr,
              "photon_residual": rad-kappa*(n-bath)}
    if not all(isfinite(v) for v in result.values()):
        raise ValueError("unresolved cavity balance")
    return result
