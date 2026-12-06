"""Four-state heat/work/light/reset cycle, with reversible thermal edges."""
from math import exp, isfinite, prod

from materials_lab.kinetics import KB_EV
from materials_lab.mode_balance import bose


def ring(forward, reverse):
    """Stationary current and probabilities of a four-state Markov ring."""
    if len(forward) != 4 or len(reverse) != 4:
        raise ValueError("four forward and reverse rates required")
    if not all(isfinite(v) and v >= 0 for v in (*forward, *reverse)):
        raise ValueError("finite nonnegative rates required")
    scale = max(*forward, *reverse)
    if scale == 0:
        raise ValueError("empty ring")
    f = tuple(v/scale for v in forward)
    b = tuple(v/scale for v in reverse)
    weights = [0.0]*4
    for cut in range(4):
        path = [(cut+i+1)%4 for i in range(3)]
        for root in range(4):
            weight = prod(f[i] for i in path[:root])*prod(b[i] for i in path[root:])
            weights[(cut+root+1)%4] += weight
    norm = sum(weights)
    if norm <= 0:
        raise ValueError("unresolved stationary ring")
    return scale*((prod(f)-prod(b))/norm), tuple(v/norm for v in weights)


def four_level(q, work, dump, cold, hot, sites, out):
    """Dimensionless rates; three reference rates 1, Einstein coefficient .01.

    q is an effective aggregate cold gap, not a single WSe2 phonon.
    Both the hot reset and photon port terminate in the hot reservoir.
    The work edge is symmetric and ideal, including reverse work recovery.
    No coherent-field dynamics or real material calibration.
    """
    if not all(isfinite(v) and v > 0 for v in (q, dump, cold, hot, sites, out)):
        raise ValueError("positive finite inputs required")
    if not isfinite(work) or work < 0 or not isfinite(q+work) or dump >= q+work:
        raise ValueError("nonnegative work and positive optical energy required")
    energy = q+work-dump
    a = exp(-q/(1000*KB_EV*cold))
    b = exp(-dump/(1000*KB_EV*hot))
    bath = bose(energy, hot)

    def state(n):
        j, p = ring((a, 1, .01*(n+1), 1), (1, 1, .01*n, b))
        return sites*j, p

    # Net current per site cannot exceed the cold upward rate a.
    lo, hi = 0.0, bath+sites*a/out
    if not isfinite(hi):
        raise ValueError("unresolved photon bracket")
    for _ in range(80):
        n = (lo+hi)/2
        j, _ = state(n)
        if j > out*(n-bath):
            lo = n
        else:
            hi = n
    n = (lo+hi)/2
    j, p = state(n)
    return {"cold": q*j, "work": work*j, "hot": dump*j,
            "optical": energy*out*(n-bath), "photons": n,
            "photon_residual": j-out*(n-bath), "inversion": p[2]-p[3],
            "entropy": (dump*j+energy*out*(n-bath))/hot-q*j/cold,
            "optical_mev": energy}
