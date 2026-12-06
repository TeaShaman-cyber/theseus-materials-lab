"""Reversible thermal ladder with an imposed terminal photon-producing reset."""
from math import exp, isfinite

from materials_lab.kinetics import KB_EV

MEV_J = 1.602176634e-22


def ladder(steps, gap_mev, cold, down, reset):
    """Return completed cycles/s/site and stationary occupations 0..steps.

    All thermal edges obey local detailed balance at cold. The terminal
    one-way reset is an optimistic imposed driven boundary, not a physical
    optical transition model.
    """
    if type(steps) is not int or not 1 <= steps <= 512:
        raise ValueError("integer ladder size in 1..512 required")
    if not all(isfinite(x) and x > 0 for x in (gap_mev, cold, down, reset)):
        raise ValueError("positive finite energies, temperature and rates required")
    scale = max(down, reset)
    d, r = down/scale, reset/scale
    u = d*exp(-gap_mev/(1000*KB_EV*cold))
    if min(u, r) == 0:
        raise ValueError("rate below numeric range")
    weights = [1/r]
    for _ in range(steps):
        weights.append((1+d*weights[-1])/u)
    total = sum(weights)
    if not isfinite(total):
        raise ValueError("unresolved ladder normalization")
    return scale/total, tuple(w/total for w in reversed(weights))


def screen_point(steps, gap_mev, cold, hot, down, reset, sites, work_mev,
                 escape, budget):
    """Energy ledger for a thermalized remote output, with ideal work input."""
    if not all(isfinite(x) and x > 0 for x in (hot, sites, work_mev, budget)):
        raise ValueError("positive finite screen parameters required")
    if not 0 <= escape <= 1:
        raise ValueError("escape fraction outside unit interval")
    current, probabilities = ladder(steps, gap_mev, cold, down, reset)
    heat_mev = steps*gap_mev
    full_flux = current*sites
    flux = min(full_flux, budget/(work_mev*MEV_J))
    q, work = flux*MEV_J*heat_mev, flux*MEV_J*work_mev
    output = q+work
    # Both local and remote dissipation are assumed thermalized at hot.
    # No assertion about entropy of photons in transit.
    entropy_per_cycle = (heat_mev+work_mev)/hot-heat_mev/cold
    result = {
        "cycles_per_site_s": current, "terminal_probability": probabilities[-1],
        "completed_cycles_s": flux, "full_site_cold_w": full_flux*MEV_J*heat_mev,
        "cold_w": q, "work_w": work, "escaped_w": escape*output,
        "local_dump_w": (1-escape)*output, "photon_mev": heat_mev+work_mev,
        "entropy_mev_k_per_cycle": entropy_per_cycle,
        "entropy_admissible": entropy_per_cycle >= 0,
        "ideal_heat_per_work": heat_mev/work_mev,
    }
    if not all(isfinite(v) for v in result.values()):
        raise ValueError("unresolved energy ledger")
    return result


def thermal_reset_current(steps, gap_mev, cold, hot, down, reset, work_mev):
    """Signed reference current with thermal reset reverse rate.

    This is a two-bath ideal-work transition, not a directed photon model.
    Its reverse/forward ratio is exp(-(steps*gap+work)/(kB*hot)).
    """
    ladder(steps, gap_mev, cold, down, reset)
    if not isfinite(hot) or hot <= 0 or not isfinite(work_mev) or work_mev < 0:
        raise ValueError("positive hot temperature and nonnegative finite work required")
    scale = max(down, reset)
    d, r = down/scale, reset/scale
    a = exp(-gap_mev/(1000*KB_EV*cold))
    b = exp(-(steps*gap_mev+work_mev)/(1000*KB_EV*hot))
    powers, sums = [1.0], [0.0]
    for _ in range(steps):
        sums.append(sums[-1]+powers[-1])
        powers.append(powers[-1]*a)
    denom = d+r*sums[-1]
    terminal_ratio = (d*powers[-1]+r*b*sums[-1])/denom
    # Positive interpolation between p0 and pN avoids cancellation.
    weights = [(powers[i]*sums[steps-i]+sums[i]*terminal_ratio)/sums[-1]
               for i in range(steps+1)]
    return scale*(d*r*(powers[-1]-b)/denom)/sum(weights)
