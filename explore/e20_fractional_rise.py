"""Sharp constant cutoff for the fractional rise on a common channel profile."""
import math

from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import betaincc


def _validate(rise, dimension):
    if not isinstance(dimension, int) or isinstance(dimension, bool) or dimension < 1:
        raise ValueError("dimension must be a positive integer")
    if not 0 <= rise <= 1:
        raise ValueError("rise must lie in [0, 1]")


def full_line_tail(rise, dimension):
    """Inclusive upper tail on the entire projective line at zero signal.

    This bounds the tail of the positive-ray statistic at each fixed error
    radius, for any signal, in the class described in e20_fractional_rise.md.
    """
    _validate(rise, dimension)
    if rise == 0 or dimension == 1:
        return 1.0
    if rise == 1:
        return 0.0
    if dimension == 3:
        # Stable evaluation of 1 - sqrt(d)/(2-d)^(3/2) even near d=1.
        log_cdf = 0.5 * math.log(rise) - 1.5 * math.log1p(1 - rise)
        return -math.expm1(log_cdf)

    def survival_at_axis(angle):
        extra = (1 - rise) * (1 + math.cos(angle))
        denominator = rise + extra
        survival_base = extra * (denominator + rise) / denominator**2
        return survival_base**((dimension - 1) / 2)

    return quad(survival_at_axis, 0, math.pi, epsabs=1e-12)[0] / math.pi


def fractional_cutoff(dimension, alpha=0.05):
    """Smallest dimension-only bound; retain D <= this quantile."""
    _validate(0.0, dimension)
    if not 0 < alpha < 1:
        raise ValueError("alpha must lie in (0, 1)")
    if dimension == 1:
        return 1.0
    return brentq(lambda d: full_line_tail(d, dimension) - alpha, 0.0, 1.0,
                  xtol=1e-15)


def fractional_log_odds(dimension, alpha=0.05):
    """log(d/(1-d)) for the central-disk tail at any real dimension > 1.

    Evaluating the integral in log odds avoids saturation at d=1 when the
    effective dimension is near one. That saturation can occur even while
    log odds, and the log of a scaled acceptance allowance, remain finite.
    """
    if not math.isfinite(dimension) or dimension <= 1:
        raise ValueError("dimension must be finite and greater than one")
    if not 0 < alpha < 1:
        raise ValueError("alpha must lie in (0, 1)")
    exponent = (dimension - 1) / 2
    log_alpha = math.log(alpha)

    def log_base(log_ratio):
        # h=1+cos(angle), ratio=odds/h, x=h/(odds+h). The integrand
        # base is x*(2-x) = 1-(1-x)^2. Use the latter when x is near 1.
        if log_ratio < 0:
            ratio = math.exp(log_ratio)
            complement = ratio / (1 + ratio)
            return math.log1p(-complement**2)
        log_x = -log_ratio - math.log1p(math.exp(-log_ratio))
        return log_x + math.log(2 - math.exp(log_x))

    def discrepancy(log_odds):
        log_peak = log_base(log_odds - math.log(2))

        def scaled_integrand(angle):
            log_h = math.log(2) + 2 * math.log(math.cos(angle / 2))
            log_integrand = log_base(log_odds - log_h)
            return math.exp(exponent * (log_integrand - log_peak))

        integral = quad(scaled_integrand, 0, math.pi, epsabs=1e-12)[0]
        if integral == 0:
            return -math.inf
        return exponent * log_peak + math.log(integral / math.pi) - log_alpha

    # x*(2-x) <= 2h/odds <= 4/odds gives the upper bracket analytically.
    high = math.log(4) - log_alpha / exponent
    while discrepancy(high) > 0:  # allow rounding at extreme log odds
        high *= 2
    low = -math.log(dimension) - 2
    while discrepancy(low) < 0:
        low *= 2
    return brentq(discrepancy, low, high, xtol=1e-13)


def single_rival_tail(rise, separation, dimension):
    """Zero-signal tail for improvement by one rival at angular separation.

    For rise > 0 this is a lower bound for *any* arc containing the rival.
    The effective separation is an angle in the whitened channel plane.
    """
    _validate(rise, dimension)
    if not math.isfinite(separation):
        raise ValueError("separation must be finite")
    if rise == 0:
        return 1.0   # Positive part of the improvement includes its zero atom.
    gap = math.hypot(rise, 2 * math.sqrt(1 - rise) * math.sin(separation))
    threshold = 0.5 * (1 + rise / gap)
    return float(betaincc(dimension / 2, dimension / 2, threshold))
