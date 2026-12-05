"""Three-state classical rate proxy with reservoir-labelled local balance."""
from math import exp, isfinite, log
from typing import NamedTuple

KB_EV = 8.617333262145e-5
KB_J = 1.380649e-23
EV_J = 1.602176634e-19


class CycleRates(NamedTuple):
    """Rates for 0↔1 (cold), 1↔2 (work), and 2↔0 (hot) edges, in s⁻¹."""

    cold_up: float
    cold_down: float
    work_forward: float
    work_reverse: float
    hot_down: float
    hot_up: float


def _validate(ec, ew, cold, hot):
    if not all(isfinite(x) for x in (ec, ew, cold, hot)):
        raise ValueError("finite inputs required")
    if ec <= 0 or ew < 0 or min(cold, hot) <= 0:
        raise ValueError("positive cold gap and temperatures, nonnegative work gap")


def _validated_rates(rates):
    try:
        values = tuple(rates)
    except TypeError as exc:
        raise ValueError("six finite positive transition rates required") from exc
    if len(values) != 6 or not all(isfinite(x) and x >= 0 for x in values):
        raise ValueError("six finite nonnegative transition rates required")
    return values



def _validated_state_weights(degeneracies):
    try:
        weights = tuple(degeneracies)
    except TypeError as exc:
        raise ValueError("three finite positive state weights required") from exc
    if len(weights) != 3 or not all(isfinite(x) and x > 0 for x in weights):
        raise ValueError("three finite positive state weights required")
    return weights


def cycle_rates(ec, ew, cold, hot, kc, kw, kh, degeneracies=(1, 1, 1)):
    """Build reservoir-labelled rates using effective state multiplicities.

    Downward cold/hot rates and forward work rate are reference rates. Thermal
    reverse ratios include state weights and Boltzmann factors; the ideal work
    edge carries only its state-weight ratio and zero reservoir entropy.
    """
    _validate(ec, ew, cold, hot)
    if not all(isfinite(x) and x > 0 for x in (kc, kw, kh)):
        raise ValueError("finite positive reference rates required")
    weights = _validated_state_weights(degeneracies)
    g0, g1, g2 = weights
    rates = CycleRates(
        kc * (g1 / g0) * exp(-ec / (KB_EV * cold)),
        kc,
        kw,
        kw * (g1 / g2),
        kh,
        kh * (g2 / g0) * exp(-(ec + ew) / (KB_EV * hot)),
    )
    _validated_rates(rates)
    return rates


def _tree_weights(rates):
    a, b, c, d, e, f = _validated_rates(rates)
    scale = max(a, b, c, d, e, f)
    if scale == 0:
        raise ValueError("at least one positive transition rate required")
    a, b, c, d, e, f = (rate / scale for rate in (a, b, c, d, e, f))
    roots = (
        b * e + c * e + b * d,
        a * d + f * d + a * e,
        f * c + a * c + b * f,
    )
    total = sum(roots)
    if not isfinite(total) or total <= 0:
        raise ValueError("transition rates do not define a numerically resolvable cycle")
    return roots, total, scale, (a, b, c, d, e, f)


def cycle_current_from_rates(rates):
    """Return signed stationary cycle current, allowing underflowed zero rates."""
    values = _validated_rates(rates)
    if max(values) == 0:
        return 0.0
    _, total, scale, scaled = _tree_weights(values)
    a, b, c, d, e, f = scaled
    return scale * (a * c * e - b * d * f) / total


def cycle_stationary_distribution(rates):
    """Return stationary state probabilities from the three-state tree formula."""
    roots, total, _, _ = _tree_weights(rates)
    return tuple(root / total for root in roots)


def cycle_generator(rates):
    """Return the row-generator Q, where Q[i][j] is the i→j rate."""
    a, b, c, d, e, f = _validated_rates(rates)
    matrix = ((-(a + f), a, f), (b, -(b + c), c), (e, d, -(e + d)))
    if not all(isfinite(value) for row in matrix for value in row):
        raise ValueError("generator row sums exceed finite numeric range")
    return matrix


def cycle_affinity(rates):
    """Return log rate-product ratio when every rate is numerically nonzero."""
    a, b, c, d, e, f = _validated_rates(rates)
    if min(a, b, c, d, e, f) == 0:
        raise ValueError("rate underflow: compute affinity from energies instead")
    return log(a) + log(c) + log(e) - log(b) - log(d) - log(f)


def cycle_affinity_from_energies(ec, ew, cold, hot):
    """Return exact model affinity without taking logs of underflowed rates."""
    _validate(ec, ew, cold, hot)
    return (ec + ew) / (KB_EV * hot) - ec / (KB_EV * cold)


def cycle_entropy_production(current, affinity, sites):
    """Return reservoir entropy production in W/K for signed cycle current."""
    if not all(isfinite(x) for x in (current, affinity, sites)) or sites < 0:
        raise ValueError("finite current and affinity, nonnegative site count required")
    result = KB_J * current * sites * affinity
    if not isfinite(result):
        raise ValueError("entropy production exceeds finite numeric range")
    return result


def cycle_current(ec, ew, cold, hot, kc, kw, kh, degeneracies=(1, 1, 1)):
    """Signed cycles/s/site with optional effective state multiplicities."""
    _validate(ec, ew, cold, hot)
    if not all(isfinite(x) and x >= 0 for x in (kc, kw, kh)):
        raise ValueError("finite nonnegative rates required")
    weights = _validated_state_weights(degeneracies)
    if min(kc, kw, kh) == 0:
        return 0.0
    return cycle_current_from_rates(cycle_rates(ec, ew, cold, hot, kc, kw, kh, weights))


def cycle_powers(current, ec, ew, cold, hot, sites):
    """Signed cold extraction, work input, hot rejection (W), entropy (W/K)."""
    _validate(ec, ew, cold, hot)
    if not isfinite(current) or not isfinite(sites) or sites < 0:
        raise ValueError("finite current and nonnegative site count required")
    flux = current * sites * EV_J
    q, w = flux * ec, flux * ew
    h = q + w
    if not all(isfinite(value) for value in (q, w, h)):
        raise ValueError("cycle power exceeds finite numeric range")
    affinity = cycle_affinity_from_energies(ec, ew, cold, hot)
    return q, w, h, cycle_entropy_production(current, affinity, sites)
