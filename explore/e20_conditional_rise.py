"""Exact angular reference for the constrained rise on one common instrument.

The candidate and its alternatives rotate every residual direction through the
same noise angle. Inputs H, K, cross are the two squared lengths and U dot V
at the candidate. This is a research reference; scipy supplies the beta CDF.
"""

import math
from numbers import Integral

from scipy.special import betainc, ndtri_exp, stdtrit


def profile_rise(h, k, cross, theta):
    """K(theta) minus its least over the closed positive arc, from the Gram."""
    a = k - h
    left, right = -theta, math.pi / 2 - theta

    def gain(delta):
        if abs(delta) == math.pi / 2:
            return a
        sine, cosine = math.sin(delta), math.cos(delta)
        return a * sine**2 + 2 * cross * sine * cosine

    best = max(0.0, gain(left), gain(right))
    optimum = math.atan2(2 * cross, -a) / 2
    if left <= optimum <= right:
        hyp = math.hypot(a, 2 * cross)
        top = (a + hyp) / 2 if a >= 0 else 2 * cross**2 / (hyp - a)
        best = max(best, top)
    return best


def _side_threshold(t, a, length):
    """Least positive-direction cross product sufficient to achieve rise t."""
    if length == 0:
        return math.inf
    if length == math.pi / 2 and t <= a:
        # The orthogonal alternative realizes a for every cross product.
        return -math.inf
    limit = math.inf if length == math.pi / 2 else math.tan(length)
    if t > a and math.sqrt(t / (t - a)) <= limit:
        return math.sqrt(t * (t - a))
    return 0.5 * (t / limit + (t - a) * limit)


def conditional_rise_p(h, k, cross, theta, dimension):
    """Inclusive upper probability given U and ||V||, with M=dimension."""
    scale = math.sqrt(h * k)
    if scale == 0:
        return 1.0
    observed = profile_rise(h, k, cross, theta)
    if observed <= 0:
        return 1.0
    if dimension == 1:
        same = profile_rise(h, k, math.copysign(scale, cross), theta)
        opposite = profile_rise(h, k, -math.copysign(scale, cross), theta)
        return 1.0 if opposite >= same else 0.5

    a = k - h
    lower = -_side_threshold(observed, a, theta)
    upper = _side_threshold(observed, a, math.pi / 2 - theta)
    if lower >= upper:
        return 1.0
    shape = (dimension - 1) / 2

    def upper_tail(bound):
        cdf_arg = max(0.0, min(1.0, (1 - bound / scale) / 2))
        return float(betainc(shape, shape, cdf_arg))

    return min(1.0, upper_tail(-lower) + upper_tail(upper))


def conditional_rise_with_floor(h, k, cross, theta, dimension):
    """Angular tail or a normal resolution allowance on the physical rise.

    Common unit channel instrument and the positive mass arc in theta.
    The inclusive angular test supplies the finite-sample shell guarantee.
    The normal tail adds a neighborhood of the best mass at every level.
    """
    rise = profile_rise(h, k, cross, theta)
    gaussian = math.erfc(math.sqrt(rise/2))
    return max(conditional_rise_p(h, k, cross, theta, dimension), gaussian)


def strong_signal_half_width(dimension, transverse_cost, *, score_size=.05):
    """Local angular half-width in units of inverse whitened tangent length.

    Supply the original split's score size to evaluate ideal ours36, or
    the full alpha for the conditional-rise comparison with a normal floor.
    """
    if isinstance(dimension, bool) or not isinstance(dimension, Integral) or dimension < 2:
        raise ValueError("the residual dimension must be an integer of at least two")
    if not math.isfinite(transverse_cost) or transverse_cost < 0 or not 0 < score_size < 1:
        raise ValueError("require a finite nonnegative cost and a score size between zero and one")
    floor = -ndtri_exp(math.log(score_size)-math.log(2))
    if transverse_cost == 0:
        return float(floor)
    df = dimension-1
    student = -stdtrit(df, score_size/2)
    return float(max(floor, student*math.sqrt(transverse_cost/df)))
