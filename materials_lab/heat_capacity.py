"""Harmonic mode heat capacity and full Brillouin-zone sheet average."""
from math import exp, expm1, isfinite

KB = 1.380649e-23
PLANCK = 6.62607015e-34


def mode_cv(frequency_thz, temperature_k):
    """Constant-volume heat capacity of one harmonic mode, J/K."""
    if not isfinite(frequency_thz) or frequency_thz < 0:
        raise ValueError("finite nonnegative frequency required")
    if not isfinite(temperature_k) or temperature_k <= 0:
        raise ValueError("finite positive temperature required")
    x = (PLANCK * 1e12 / KB) * frequency_thz / temperature_k
    if x < 1e-7:
        return KB
    if x > 700:
        return 0.0
    return KB * x*x * exp(-x) / expm1(-x)**2


def sheet_cv(mesh, area_m2, temperature_k=300):
    """Areal J/(m² K), equal weight per q point, frequencies in THz."""
    if not isfinite(area_m2) or area_m2 <= 0:
        raise ValueError("positive finite primitive area required")
    if not len(mesh) or not len(mesh[0]) or any(len(row) != len(mesh[0]) for row in mesh):
        raise ValueError("rectangular nonempty full mesh required")
    return sum(mode_cv(f, temperature_k) for row in mesh for f in row) / len(mesh) / area_m2
