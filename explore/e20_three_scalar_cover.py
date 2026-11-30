"""Absolute physical-cost bound on a declaration with three scalar readings."""
import math
from itertools import combinations

import numpy as np

from explore.e20_heterogeneous_cost import _fraction
from explore.e20_heterogeneous_determinant import determinant_rise_set


def _singleton_maximum(force, acceleration, covariance):
    f, a = _fraction(force), _fraction(acceleration)
    ff, fa, af, aa = map(_fraction, covariance.flat)
    determinant = ff*aa - fa*fa
    if fa != af or ff <= 0 or determinant <= 0:
        raise ValueError("each covariance must be symmetric positive definite")
    # The unrestricted maximum has residual normal parallel to C^{-1}x.
    # A physical normal (1,-m), including its endpoints, has opposite signs.
    first, second = aa*f - fa*a, ff*a - fa*f
    if first*second <= 0:
        return float((first*f + second*a) / determinant)
    return float(max(f*f/ff, a*a/aa))


def three_scalar_cost_cap(force, acceleration, covariances, *, alpha=.05):
    """Return an upper confidence bound on K(true) for exactly three slots.

    Each row has its own SPD (force, acceleration) covariance. Under fixed
    true pushes and a shared spherical error at any radius, the true physical
    cost is at most this bound with probability at least 1-alpha. Each of the
    three pairs uses its predeclared alpha/3. Returning the cap in absolute
    cost units leaves global mass inversion and minimizer retention to the caller.
    """
    if not 0 < alpha < 1:
        raise ValueError("alpha must lie in (0, 1)")
    f, a, cov = (np.asarray(values, dtype=float)
                 for values in (force, acceleration, covariances))
    if f.shape != (3,) or a.shape != (3,) or cov.shape != (3, 2, 2):
        raise ValueError("expected three scalar readings and three 2x2 covariance matrices")
    maxima = [_singleton_maximum(f[i], a[i], cov[i]) for i in range(3)]
    covers = [math.fsum(maxima)]
    pair_share = alpha/3
    if pair_share == 0:
        return covers[0]
    pair_caps = []
    for i, j in combinations(range(3), 2):
        if (f[i] == 0 and a[i] == 0) or (f[j] == 0 and a[j] == 0):
            # An exactly zero partner retains the full pairwise mass ray.
            cap = maxima[i] + maxima[j]
        else:
            pair = [i, j]
            inputs = (f[pair], a[pair], cov[pair])
            result = determinant_rise_set(*inputs, alpha=pair_share, preserve_common=True)
            cap = min(result.physical_maximum, result.physical_minimum + result.rise_allowance)
        pair_caps.append(cap)
        covers.append(cap + maxima[3 - i - j])
    covers.append(math.fsum(value / 2 for value in pair_caps))
    return min(covers)
