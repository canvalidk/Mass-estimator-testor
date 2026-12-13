"""E27 T112–113. Local changes to an exact one-row test on the unit instrument.

The elementary exchange works on p-values. The smooth construction is
examined one level at a time. Neither procedure defines a new VD input.
"""
from math import exp, expm1, hypot, isfinite, log1p, pi, sqrt

import numpy as np
from scipy.optimize import brentq
from scipy.stats import ncx2

from met.full_record_power import conditional_tail, p_value, score


def paired_energy(w, low=5., high=13., width=.0004):
    """Exchange two equal-probability intervals of a central chi-square(2).

    low, high are the left endpoints in squared length. width is probability.
    """
    if not (0 <= w < np.inf and 0 <= low < high < np.inf
            and 0 < width < min(exp(-high/2), exp(-low/2)-exp(-high/2))):
        raise ValueError("use nonnegative energies and disjoint finite probability intervals")
    # Translate survival probabilities, so very large energies stay intact.
    v, a, b = exp(-w/2), exp(-low/2), exp(-high/2)
    for src, dst in ((a, b), (b, a)):
        if src-width < v <= src:
            return float(-2*np.log(dst+(v-src)))
    return w


def ordered_tail(force, acceleration, mass):
    """T112 witness. Sort the saturated T106 tails on two residual intervals.

    Restrict to a bounded fitted-energy and parallel-coordinate window.
    Use the original rule at the formal endpoints and away from the window.
    """
    opts = dict(saturation=1., perturbation=0.)
    old = p_value(force, acceleration, mass, **opts)
    f, a = (np.asarray(x, dtype=float) for x in (force, acceleration))
    if f.shape != (3,) or a.shape != (3,):
        raise ValueError("one pair of 3D vectors required")
    if not 0 < mass < np.inf:
        return old
    s, c = mass/hypot(mass, 1.), 1/hypot(mass, 1.)
    u, v = s*f+c*a, c*f-s*a
    tau = u@u
    if not 99 < tau < 101:
        return old
    proj = u*((u@v)/tau)
    if not 1.9 < np.linalg.norm(proj) < 2.:
        return old
    rem = v-proj
    w = float(rem@rem)
    w2 = paired_energy(w)
    if w2 == w:
        return old
    v2 = proj+sqrt(w2/w)*rem
    other = p_value(s*u+c*v2, c*u-s*v2, mass, **opts)
    return max(old, other) if w < w2 else min(old, other)


def cutoff(tau, theta=pi/4):
    """Numerical 5% cutoff of T106 with lambda=1, epsilon=0, n=3."""
    def tail(d):
        return conditional_tail(d, tau, theta, 3, saturation=1., perturbation=0.)
    return brentq(lambda d: tail(d)-.05, 0., 10.)


def interior_score(tau, parallel_sq, w):
    """The free-axis part of the T113 chart. w is transverse energy."""
    if not (isfinite(tau) and tau > 0 and isfinite(parallel_sq)
            and parallel_sq > 0 and isfinite(w) and w >= 0):
        raise ValueError("expected positive fitted and parallel energies and nonnegative w")
    b = parallel_sq+w
    h = (tau-b)/2
    d = tau*parallel_sq/(hypot(h, sqrt(tau*parallel_sq))+h) if h > 0 else (
        hypot(h, sqrt(tau*parallel_sq))-h)
    return score(d, b-d, tau, 3, saturation=1., perturbation=0.)


def shifted_interval(tau, parallel_sq, level, displacement):
    """Move the two crossings bracketing w=5 by the same CDF displacement.

    For the T113 example only. This illustrates a single superlevel interval.
    The existence proof uses all components and sufficiently small shifts.
    """
    def offset(w):
        return interior_score(tau, parallel_sq, w)-level

    if not offset(1.) < 0 < offset(5.) or offset(12.) >= 0:
        raise ValueError("need a superlevel interval around 5 inside (1,12)")
    left, right = brentq(offset, 1., 5.), brentq(offset, 5., 12.)
    edges = [-expm1(-w/2)+displacement for w in (left, right)]
    if not -expm1(-.5) < edges[0] < edges[1] < -expm1(-6.):
        raise ValueError("displaced interval outside the chart")
    return tuple(-2*log1p(-v) for v in edges)


def interval_probability(interval, noncentrality):
    lo, hi = interval
    return ncx2.cdf(hi, 2, noncentrality)-ncx2.cdf(lo, 2, noncentrality)
