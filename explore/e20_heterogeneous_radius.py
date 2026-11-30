"""Conservative physical transverse-rise multiplier for two scalar instruments."""
import math
from fractions import Fraction
from functools import lru_cache

import numpy as np
from scipy.special import beta

from explore.e20_fractional_rise import fractional_log_odds


_TAIL_CONSTANT = 4 * math.sqrt(2) * beta(.5, .75) * math.sqrt(2 + math.sqrt(2)) / math.pi


def _shape_distance(covs):
    matrices = np.asarray(covs, dtype=float)
    if matrices.shape != (2, 2, 2) or not np.isfinite(matrices).all():
        raise ValueError("expected two finite 2-by-2 channel covariance matrices")
    entries = []
    for matrix in matrices:
        if matrix[0, 1] != matrix[1, 0]:
            raise ValueError("each covariance must be symmetric")
        a, b, c = (Fraction(float(v)) for v in (matrix[0, 0], matrix[0, 1], matrix[1, 1]))
        det = a * c - b * b
        if a <= 0 or det <= 0:
            raise ValueError("each covariance must be positive definite")
        entries.append((a, b, c, det))

    # For 2x2 matrices the trace and determinant of the relative shape suffice.
    # Compute the small discriminant exactly on the input floats. Subtracting
    # two floating-point traces would lose genuine near-common differences.
    (a, b, c, det1), (f, g, h, det2) = entries
    trace_numerator = c * f - 2 * b * g + a * h
    four_dets = 4 * det1 * det2
    sinh_squared = (trace_numerator**2 - four_dets) / four_dets
    if not sinh_squared:
        return 0.0
    log_sinh = .5 * (math.log(sinh_squared.numerator) - math.log(sinh_squared.denominator))
    if log_sinh > 300:
        return log_sinh + math.log(2)
    if log_sinh < -300:
        return math.exp(log_sinh)
    return math.asinh(math.sqrt(float(sinh_squared)))


@lru_cache(maxsize=256)
def _common_log_odds(alpha):
    return fractional_log_odds(2, alpha)


def _common_epsilon(alpha):
    return math.exp(-.5 * float(np.logaddexp(0.0, _common_log_odds(alpha))))


def _odds_from_log(log_value, minus_one=False):
    if log_value > math.log(np.finfo(float).max):
        return math.inf
    return math.expm1(log_value) if minus_one else math.exp(log_value)


def scalar_radial_multiplier(covs, alpha=.05):
    """Return t for K(true)-min_physical K <= t * min_projective K.

    Both (force, acceleration) readings have their own positive-definite
    covariance. The joint whitened error direction is uniform at each fixed
    radius. The heterogeneous bound is conservative. Mathematically finite
    multipliers above the largest representable float are returned as +inf.
    """
    if not math.isfinite(alpha) or not 0 < alpha < 1:
        raise ValueError("alpha must lie in (0, 1)")
    distance = _shape_distance(covs)
    if distance == 0:
        return _odds_from_log(_common_log_odds(alpha))

    # Each valid candidate contributes a permissible epsilon=1/sqrt(1+t).
    # Taking the largest corresponds to using the smallest certified cutoff.
    best_epsilon = (alpha / _TAIL_CONSTANT)**2
    eta = math.tanh(distance / 4)
    common_epsilon = _common_epsilon(alpha)
    largest_tolerance = math.sqrt(alpha) * common_epsilon
    if eta < largest_tolerance:
        # This share tends to zero at the common geometry, while eta/sqrt(share)
        # also tends to zero. Fixed alternative shares can strengthen the bound.
        scaled = (eta / largest_tolerance)**(2 / 3)
        shares = [scaled / (1 + scaled), .125, .25, 1 / 3, .5]
        for share in shares:
            delta = alpha * share
            if delta == 0:
                continue
            relative_error = eta / math.sqrt(delta)
            reference_epsilon = _common_epsilon(alpha - delta)
            transferable = (reference_epsilon - relative_error) / (1 + relative_error)
            best_epsilon = max(best_epsilon, math.exp(-distance / 2) * transferable)
    if best_epsilon == 0:
        return math.inf
    return _odds_from_log(-2 * math.log(best_epsilon), minus_one=True)
