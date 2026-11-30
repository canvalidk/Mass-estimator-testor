"""Shell calibration of repeat contrasts, and the original ours36 repeat limit.

The tail is for one predeclared relative-sign pattern and proportional scalar
covariances. A search over sign patterns requires a simultaneous correction.
See e20_repeat_selection.md for the geometric derivation and conditioning.
"""
from functools import lru_cache
import math
from numbers import Integral

import numpy as np
from scipy.integrate import quad
from scipy.special import betainccinv, logsumexp, ndtri_exp


def _contrast_pairs(rows):
    if isinstance(rows, bool) or not isinstance(rows, Integral) or rows < 2:
        raise ValueError("expected at least two declared scalar rows")
    return int(rows) - 1


def matched_repeat_probability(rows, fraction, *, true_contrast_over_radius=0.):
    """P(T < fraction*K_true) on a positive shell at the given signal contrast.

    T is the GLS residual cost of fitting a single common two-channel vector.
    The contrast argument is the square root of that same cost on the noiseless
    rows, divided by the shared error radius. Fractions from zero to one.
    """
    d = _contrast_pairs(rows)
    u = float(fraction)
    distance = float(true_contrast_over_radius)
    if not 0 <= u <= 1 or not math.isfinite(distance) or distance < 0:
        raise ValueError("invalid cost fraction or standardized true contrast")
    if not u or distance >= math.sqrt(1+u):
        return 0.

    def section(theta):
        b = u*math.sin(theta)**2
        if not b:
            return 0.
        translated = max(0., 1-distance**2/(1+b))
        return (b*translated/(math.sqrt(1+b)*math.sqrt(1-u+b)))**d

    start = 0.
    if distance > 1:
        start = math.asin(math.sqrt(min(1., (distance-1)*(distance+1)/u)))
    return (2/math.pi)*quad(section, start, math.pi/2, epsabs=1e-14, epsrel=2e-12)[0]


# The centered section is increasing on the quadrant. A right-endpoint
# sum bounds the integral from above, with gap at most one bin times its
# endpoint height. Logarithms let the cutoff handle small error shares.
_BINS = 4096
_SINE_SQUARED = np.sin(np.arange(1, _BINS+1)*math.pi/(2*_BINS))**2
_LOG_SINE_SQUARED = np.log(_SINE_SQUARED)


@lru_cache(maxsize=128)
def matched_repeat_fraction(rows, error_share):
    """Conservative numerical u for P(T < u*K_true) <= error_share, u <= 1."""
    d = _contrast_pairs(rows)
    if not 0 < error_share < 1:
        raise ValueError("error share must lie in (0, 1)")
    target = math.log(error_share)

    def log_upper(log_u):
        u = math.exp(log_u)
        b = u*_SINE_SQUARED
        log_height = log_u + _LOG_SINE_SQUARED - .5*(np.log1p(b) + np.log((1-u)+b))
        return float(logsumexp(d*log_height)) - math.log(_BINS)

    if log_upper(0.) <= target:
        return 1.
    # The ordinary projected-ball bound supplies the lower bracket.
    lo, hi = target/d, 0.
    for _ in range(60):
        mid = (lo+hi)/2
        if log_upper(mid) <= target:
            lo = mid
        else:
            hi = mid
    return math.exp(lo)


def ours36_repeat_coverage(rows, radius, *, alpha=.05):
    """Limit of original true-mass coverage as the repeat band shrinks.

    Common unit instrument, zero true pushes, positive shared error radius,
    an interior true mass, and the default ideal ours36 score and hill split.
    """
    _contrast_pairs(rows)
    if not math.isfinite(radius) or radius < 0 or not 0 < alpha < 1:
        raise ValueError("require a nonnegative finite radius and a level in (0, 1)")
    count = rows * -math.expm1(-.5*radius*radius/rows)
    if count <= 1:
        return 1.
    hill = min(alpha/2, alpha/count**2)
    score = (alpha-hill)/(1-hill)
    hill_sine = math.sqrt(betainccinv(count/2, count/2, hill))
    score_sine = -ndtri_exp(math.log(score)-math.log(2))/radius
    return (2/math.pi)*math.asin(min(1., hill_sine, score_sine))


def strong_push_repeat_coverage(rows, radius, *, alpha=.05):
    """Shrinking-band coverage followed by the limit of a growing common true push."""
    _contrast_pairs(rows)
    if not math.isfinite(radius) or radius < 0 or not 0 < alpha < 1:
        raise ValueError("require a nonnegative finite radius and a level in (0, 1)")
    if not radius:
        return 1.
    hill = min(alpha/2, alpha/rows**2)
    score = (alpha-hill)/(1-hill)
    cutoff = -ndtri_exp(math.log(score)-math.log(2))
    return (2/math.pi)*math.asin(min(1., cutoff/radius))


def ours36_gaussian_repeat_bounds(rows, *, alpha=.05, bins=8192):
    """Bracket the zero-push repeat-band limit under independent Gaussian errors.

    At alpha <= .05 both adaptive cutoffs decrease in radius (see the E20
    adaptive-coverage proof). The centroid norm is Rayleigh in the limiting
    selected Gaussian experiment. Each bin has exactly equal probability.
    """
    _contrast_pairs(rows)
    if not 0 < alpha <= .05 or not isinstance(bins, Integral) or isinstance(bins, bool) or bins < 2:
        raise ValueError("require 0 < alpha <= .05 and at least two probability bins")
    middle = math.fsum(ours36_repeat_coverage(rows, math.sqrt(-2*math.log1p(-j/bins)), alpha=alpha)
                       for j in range(1, bins))
    return middle/bins, (middle+1)/bins
