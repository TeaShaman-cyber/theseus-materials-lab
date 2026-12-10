"""Experimental residual reuse, with mandatory explicit FP64 termination.

The gap budget is a heuristic, not a certified FFT roundoff bound.
"""
import numpy as np
from refinement import norm


def gap_update(g, alpha, ew, aex, er):
    return g + alpha*ew - aex - er


def hybrid_steps(b, diagonal, tol, maxiter, operator_norm,
                       safety=256.):
    """Yield tagged approximate-direction and exact-operator requests."""
    x = np.zeros_like(b)
    r = b.copy()
    scale = norm(b)
    calls = refreshes = fallbacks = rejected = reused = 0
    history = [1.] if scale else [0.]
    gaps = [0.]
    observed_gaps = []
    eps = np.finfo(float).eps*safety
    gap = 0.
    fresh = True

    def refresh(y, recursive):
        nonlocal calls, refreshes
        actual = b-(yield ("exact",y))
        calls += 1
        refreshes += 1
        discrepancy = norm(actual-recursive)
        observed_gaps.append(discrepancy/scale)
        # Heuristic reset includes both operator evaluation and subtraction.
        budget = eps*(scale+operator_norm*norm(y))
        return actual, budget

    for _ in range(maxiter if scale else 0):
        def trial(z, x=x, r=r, gap=gap):
            nonlocal calls, reused
            if not np.isfinite(z).all() or norm(z) == 0:
                return None
            az = yield ("exact",z)
            calls += 1
            az2 = np.vdot(az,az).real
            if not np.isfinite(az2) or az2 <= 0:
                return None
            alpha = np.vdot(az,r).real/az2
            y = x+alpha*z
            s = r-alpha*az
            # E_w, E_x and E_r estimates; not rigorous error bounds.
            ew = eps*operator_norm*norm(z)
            ex = eps*(norm(x)+abs(alpha)*norm(z))
            er = eps*(norm(r)+abs(alpha)*norm(az))
            budget = gap+abs(alpha)*ew+operator_norm*ex+er
            nr, ns = norm(r), norm(s)
            if np.isfinite(ns+budget) and ns+budget <= .999*max(0., nr-gap):
                reused += 1
                return y,s,budget,False
            return None

        z = yield ("direction",r)
        candidate = yield from trial(z)
        if candidate is None:
            rejected += 1
            # Explicit checks on the questionable step, then diagonal fallback.
            if not fresh:
                r,gap = yield from refresh(x,r)
                fresh = True
            if np.isfinite(z).all() and norm(z)>0:
                az = yield ("exact",z)
                calls += 1
                az2 = np.vdot(az,az).real
                if np.isfinite(az2) and az2>0:
                    alpha = np.vdot(az,r).real/az2
                    y = x+alpha*z
                    s,budget = yield from refresh(y,r-alpha*az)
                    if norm(s) < .999*norm(r):
                        candidate = y,s,budget,True
            if candidate is None:
                fallbacks += 1
                z = r/diagonal
                az = yield ("exact",z)
                calls += 1
                az2 = np.vdot(az,az).real
                if not np.isfinite(az2) or az2<=0:
                    break
                alpha = np.vdot(az,r).real/az2
                y = x+alpha*z
                s,budget = yield from refresh(y,r-alpha*az)
                if not np.isfinite(norm(s)) or norm(s)>=norm(r):
                    break
                candidate = y,s,budget,True
        x,r,gap,fresh = candidate
        if not fresh and (norm(r)+gap<=tol*scale or gap>=.05*norm(r)):
            r,gap = yield from refresh(x,r)
            fresh = True
        history.append(norm(r)/scale)
        gaps.append(gap/scale)
        if fresh and history[-1]<=tol:
            break

    if scale and not fresh:
        r,gap = yield from refresh(x,r)
        history[-1] = norm(r)/scale
        gaps[-1] = gap/scale
    value = norm(r)/scale if scale else 0.
    return x, {"converged": value<=tol, "iterations": len(history)-1,
               "exact_calls": calls, "fallbacks": fallbacks, "refreshes": refreshes,
               "rejected_recursive": rejected, "reused_trials": reused,
               "history": history, "heuristic_gap_history": gaps,
               "observed_refresh_discrepancies": observed_gaps,
               "verified_residual": value, "gap_certified": False}


def refine_reuse_steps(b, apply, diagonal, tol, maxiter, operator_norm,
                       safety=256.):
    """Compatibility adapter: exact evaluations stay local, directions are yielded."""
    steps = hybrid_steps(b,diagonal,tol,maxiter,operator_norm,safety)
    try:
        kind,value = next(steps)
    except StopIteration as done:
        return done.value
    while True:
        result = apply(value) if kind == "exact" else (yield value)
        try:
            kind,value = steps.send(result)
        except StopIteration as done:
            return done.value


def refine_reuse(b, apply, direction, diagonal, tol, maxiter, operator_norm,
                 safety=256.):
    steps = refine_reuse_steps(b, apply, diagonal, tol, maxiter, operator_norm, safety)
    try:
        r = next(steps)
    except StopIteration as done:
        return done.value
    while True:
        z = direction(r)
        try:
            r = steps.send(z)
        except StopIteration as done:
            return done.value
