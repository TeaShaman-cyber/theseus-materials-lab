"""Chebyshev correction on the exact symmetric preconditioned interval.

For a nonlinear rounded W evaluation this is an experimental direction,
not an assertion that the exact polynomial error bound still holds.
"""
import numpy as np


def chebyshev_direction(r, d, w, degree, q, center=1.):
    if not 0 < q < 1 or degree < 1 or not np.isfinite(center) or center <= 0:
        raise ValueError("require degree>=1 and 0<q<1")
    f = r/(center*d)
    prev = np.zeros_like(f)
    z = f.copy()
    # rho_j = T_(j-1)(1/q)/T_j(1/q), bounded without large polynomials.
    rho = q
    for _ in range(1, degree):
        rho_next = q/(2-q*rho)
        a = 2*rho_next/q
        beta = rho*rho_next
        # a-beta=1; this affine recurrence has error polynomial
        # T_j((I-D^-1 A/center)/q)/T_j(1/q) in exact linear arithmetic.
        new = a*(f+(1-1/center)*z-w(z)/(center*d))-beta*prev
        prev,z = z,new
        rho = rho_next
    return z
