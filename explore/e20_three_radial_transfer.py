"""Three scalar instruments close to one common covariance shape.

Let K be the true candidate's residual cost, k0 the physical minimum, and s
the unrestricted projective minimum. Under a uniform error direction at each
fixed shared radius the returned t satisfies P(K-k0 <= t*s) >= 1-alpha.
Infinity means this transfer supplies no finite constraint.
"""
import math
from functools import lru_cache
from itertools import combinations

import numpy as np
from scipy.special import betaincinv

from explore.e20_fractional_rise import fractional_log_odds
from explore.e20_heterogeneous_radius import _odds_from_log, _shape_distance


@lru_cache(maxsize=256)
def _log_odds(alpha):
    return fractional_log_odds(3, alpha)


def _epsilon(alpha):
    return math.exp(-.5 * float(np.logaddexp(0., _log_odds(alpha))))


def _distance(covariances):
    cov = np.asarray(covariances, dtype=float)
    if cov.shape != (3, 2, 2):
        raise ValueError("expected three 2x2 covariance matrices")
    return max(_shape_distance(cov[[i, j]]) for i, j in combinations(range(3), 2))


def _max_tolerance(alpha):
    return math.sqrt(betaincinv(1.5, 1.5, alpha)) * _epsilon(alpha)


def three_shape_distortion(covariances):
    """Upper bound on the whitened coupling's change of a unit error."""
    return math.tanh(_distance(covariances)/2)


def three_radial_share(covariances, bulk_budget):
    """Spend up to half the declared bulk budget on close instrument shapes."""
    if not math.isfinite(bulk_budget) or not 0 < bulk_budget < 1:
        raise ValueError("bulk_budget must lie in (0, 1)")
    distance = _distance(covariances)
    if distance == 0:
        return .5*bulk_budget
    eta = math.tanh(distance/2)
    limit = _max_tolerance(bulk_budget)
    return .5*bulk_budget*(1-eta/limit) if eta < limit else 0.


def three_radial_multiplier(covariances, alpha=.05):
    """Transfer the three-coordinate common reference to nearby SPD shapes.

    Normalize each shape to determinant one and use any one as the common
    reference. With d the largest pairwise shape distance, each comparison
    map has singular values between exp(-d/2) and exp(d/2). Remove its polar
    rotation and apply a common scalar so ||L-I|| <= tanh(d/2) and
    cond(L) <= exp(d). Row-specific rotations preserve the spherical law.

    Couple the original and common observations using the same unit-radius
    error and the mapped true signal. The common residual length S obeys
    S² ~ Beta(3/2,3/2). By 1-Lipschitz distance, s < epsilon² K implies
    sqrt(s_common) < cond(L)*epsilon*(S+eta)+eta. At S >= b this implies
    common rejection if epsilon <= (e0-eta/b)/(cond(L)*(1+eta/b)).
    The common upper tail at e0 is alpha-delta, and P(S<b)=delta.
    """
    if not math.isfinite(alpha) or not 0 < alpha < 1:
        raise ValueError("alpha must lie in (0, 1)")
    distance = _distance(covariances)
    if distance == 0:
        return _odds_from_log(_log_odds(alpha))

    eta = math.tanh(distance/2)
    max_tolerance = _max_tolerance(alpha)
    if not eta < max_tolerance:
        return math.inf

    # The moving share vanishes toward agreement. There b scales as
    # delta^(1/3), so eta/b also vanishes. Fixed choices tighten finite cases.
    scaled = (eta / max_tolerance)**.75
    shares = (scaled / (1 + scaled), .125, .25, .5, .75)
    best = 0.
    for share in shares:
        delta = alpha * share
        if not 0 < delta < alpha:
            continue
        b = math.sqrt(betaincinv(1.5, 1.5, delta))
        if b > 0:
            relative = eta/b
            candidate = (_epsilon(alpha-delta)-relative) / (1+relative)
            best = max(best, candidate)
    if best <= 0:
        return math.inf
    return _odds_from_log(2*(distance-math.log(best)), minus_one=True)
