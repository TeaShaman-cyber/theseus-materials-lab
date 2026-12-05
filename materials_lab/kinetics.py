"""Three-state classical rate proxy with local detailed balance."""
from math import exp, isfinite

KB_EV = 8.617333262145e-5
EV_J = 1.602176634e-19


def _validate(ec, ew, cold, hot):
    if not all(isfinite(x) for x in (ec, ew, cold, hot)):
        raise ValueError("finite inputs required")
    if ec <= 0 or ew < 0 or min(cold, hot) <= 0:
        raise ValueError("positive cold gap and temperatures, nonnegative work gap")


def cycle_current(ec, ew, cold, hot, kc, kw, kh):
    """Signed cycles/s/site; symmetric work edge (ideal zero-entropy drive).

    Cold and hot downward rates are assumed constant, not fitted spectra.
    """
    _validate(ec, ew, cold, hot)
    if not all(isfinite(x) and x >= 0 for x in (kc, kw, kh)):
        raise ValueError("finite nonnegative rates required")
    if min(kc, kw, kh) == 0:
        return 0.0
    scale = max(kc, kw, kh)
    b, c, e = kc/scale, kw/scale, kh/scale
    a = b*exp(-ec/(KB_EV*cold))
    f = e*exp(-(ec+ew)/(KB_EV*hot))
    d = c
    trees = b*e+b*d+c*e+a*d+a*e+f*d+f*c+f*b+a*c
    return scale*((a*c*e-b*d*f)/trees)


def cycle_powers(current, ec, ew, cold, hot, sites):
    """Signed cold extraction, drive, hot rejection (W), bath entropy W/K."""
    _validate(ec, ew, cold, hot)
    if not isfinite(current) or not isfinite(sites) or sites < 0:
        raise ValueError("finite current and nonnegative site count required")
    flux = current*sites*EV_J
    q, w = flux*ec, flux*ew
    h = q+w
    return q, w, h, h/hot-q/cold
