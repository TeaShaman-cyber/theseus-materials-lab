"""Planar optical screen, with transparent stacks kept separate from absorbing data."""
import cmath
import math
from bisect import bisect_right


def _positive(*values):
    if not all(math.isfinite(x) and x > 0 for x in values):
        raise ValueError("positive finite inputs required")


def _nonnegative(*values):
    if not all(math.isfinite(x) and x >= 0 for x in values):
        raise ValueError("nonnegative finite inputs required")


def interpolate_nk(rows, wavelength):
    """Linear interpolation of ordered (um, n, k) observations; never extrapolate."""
    _positive(wavelength)
    if len(rows) < 2:
        raise ValueError("at least two samples required")
    wavelengths = []
    for x, n, k in rows:
        _positive(x, n)
        _nonnegative(k)
        if wavelengths and x <= wavelengths[-1]:
            raise ValueError("strictly increasing wavelengths required")
        wavelengths.append(x)
    if not wavelengths[0] <= wavelength <= wavelengths[-1]:
        raise ValueError("outside observed wavelength domain")
    i = min(bisect_right(wavelengths, wavelength), len(rows)-1)
    a, b = rows[i-1], rows[i]
    weight = (wavelength-a[0])/(b[0]-a[0])
    return tuple(a[j]+weight*(b[j]-a[j]) for j in (1, 2))


def reflectance(n, k, out_n):
    """Normal-incidence squared amplitude at a complex-index interface."""
    _positive(n, out_n)
    _nonnegative(k)
    return abs((complex(n, k)-out_n)/(complex(n, k)+out_n))**2


def absorption_per_um(wavelength, k):
    """Bulk intensity attenuation coefficient, not net device heat."""
    _positive(wavelength)
    _nonnegative(k)
    return 4*math.pi*k/wavelength


def planar_rt(n_in, n_out, layers, wavelength, angle, pol):
    """Coherent lossless propagating stack, s/p tangential-field admittance.

    Angles in radians, lengths in um. Exit TIR has zero transmitted flux.
    Evanescent intermediate layers are outside this reduced model.
    """
    _positive(n_in, n_out, wavelength)
    _nonnegative(angle)
    if angle >= math.pi/2 or pol not in ("s", "p"):
        raise ValueError("invalid incidence or polarization")
    for n, d in layers:
        _positive(n)
        _nonnegative(d)
    transverse = n_in*math.sin(angle)
    if transverse >= n_out:
        return 1, 0
    if any(transverse >= n for n, _ in layers):
        raise ValueError("evanescent internal layers not supported")
    indices = [n_in, *(n for n, _ in layers), n_out]
    cosines = [math.sqrt(1-(transverse/n)**2) for n in indices]
    adm = [n*c if pol == "s" else n/c for n,c in zip(indices,cosines,strict=True)]
    # Recursive coherent reflection, equivalent to a transfer matrix.
    r = 0j
    t = 1+0j
    for i in range(len(adm)-2,-1,-1):
        ri = (adm[i]-adm[i+1])/(adm[i]+adm[i+1])
        ti = 2*adm[i]/(adm[i]+adm[i+1])
        phase = cmath.exp(2j*math.pi*indices[i+1]*cosines[i+1]*layers[i][1]/wavelength) if i < len(layers) else 1
        den = 1+ri*r*phase**2
        t = ti*t*phase/den
        r = (ri+r*phase**2)/den
    return abs(r)**2, adm[-1]/adm[0]*abs(t)**2


def escape_fraction(n_in, n_out, layers, wavelength, samples=512):
    """One face, isotropic directions over 4pi, unpolarized, one encounter."""
    _positive(n_in, n_out, wavelength)
    if not isinstance(samples, int) or samples <= 0:
        raise ValueError("positive integer quadrature size required")
    lower = math.sqrt(max(0, 1-(n_out/n_in)**2))
    step = (1-lower)/samples
    total = 0.0
    for i in range(samples):
        angle = math.acos(lower+(i+0.5)*step)
        total += sum(planar_rt(n_in,n_out,layers,wavelength,angle,p)[1] for p in ("s","p"))
    return total*step/4
