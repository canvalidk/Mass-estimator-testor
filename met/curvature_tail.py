"""T114. Exact one-row comparison by the slope and curvature of K.

A witness for the mathematical unbiasedness question. Different orderings
apply at the two formal endpoints. Inputs use the common unit instrument.
"""
from math import erfc, exp, hypot, inf, isfinite, pi, sqrt

import numpy as np


def null_tail(score, tau, *, endpoint=False):
    """P{max(x^2, B-tau) >= score} at fixed fitted energy.

    For an endpoint x is directed into the arc and only x_+ is squared.
    """
    if not (isfinite(score) and isfinite(tau) and score >= 0 and tau >= 0):
        raise ValueError("expected finite nonnegative score and fitted energy")
    if score == 0:
        return 1.
    right = sqrt(score)
    left = sqrt(tau+score) if endpoint else right
    tails = .5*(erfc(left/sqrt(2))+erfc(right/sqrt(2)))
    return min(1., tails+(left+right)*exp(-.5*(tau+score))/sqrt(2*pi))


def p_value(force, acceleration, mass):
    """One standardized 3D pair, including the two limiting directions."""
    f, a = (np.asarray(y, dtype=float) for y in (force, acceleration))
    if (f.shape != (3,) or a.shape != (3,) or not mass >= 0
            or not np.all(np.isfinite(f)) or not np.all(np.isfinite(a))):
        raise ValueError("expected two finite 3D readings and nonnegative mass")
    s, c = (1., 0.) if mass == inf else (mass/hypot(mass, 1.), 1/hypot(mass, 1.))
    u, v = s*f+c*a, c*f-s*a
    tau, b = float(u@u), float(v@v)
    if tau == 0:
        return null_tail(b, 0.)
    x = float(u@v)/sqrt(tau)
    endpoint = mass in (0., inf)
    if endpoint:
        x = max(0., -x if mass == inf else x)
    return null_tail(max(x*x, b-tau), tau, endpoint=endpoint)
