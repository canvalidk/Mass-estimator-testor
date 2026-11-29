"""Zero-push Gaussian reference for the common-profile whole-line fit.

Whiten both channels and stack their M coordinates. Under standard noise
the two columns U,V are independent N(0,I), with Gram matrix G and
K=||V||². For the *whole projective line* the best residual is lambda_min(G).
If A=(||U||²-K)/2 and B=U·V, the rise is sqrt(A²+B²)-A. The isotropic
pair (A,B) has the same law as sqrt(X) Z with X ~ chi-square_M and an
independent standard normal plane vector Z. Its radius and plane angle
are independent. Given angle theta, rise>x has probability

    H_k(x/(1-cos(theta))),   k=M/2,
    H_k(z) = 2 (z/2)^k K_k(z) / Gamma(k).

Indeed, the Rayleigh tail of ||Z|| gives E[exp(-z²/(2X))]. The outer
integral is uniform in theta; high-order Bessel overflow is handled by
evaluating that same positive gamma expectation on its own log scale.
This routine supplies the zero-push law and makes no least-favorable claim.
"""
from functools import lru_cache
import math
import operator

from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import gammaln, kve


def _expm1_minus_x(x):
    if abs(x) < 1e-4:
        return x * x * (0.5 + x * (1 / 6 + x / 24))
    return math.expm1(x) - x


def _gamma_product_logtail(k, z):
    """Fallback for the Bessel factor, using a positive integral near its mode."""
    hyp = math.hypot(k, z)
    shift = 0.5 * z * (z / hyp) / (1 + k / hyp)
    # In log(Y), Y=X/2 has shape k, rate 1. The tilted integrand peaks at
    # Y=k+shift, with curvature -(k+2*shift)=-hyp. Center and scale there.
    if k < 100:
        log_base = k * math.log(k) - k - gammaln(k) - 0.5 * math.log(hyp)
    else:
        inv = 1 / k
        correction = inv * (1/12 - inv**2 * (1/360 - inv**2/1260))
        log_base = -0.5 * (math.log(2 * math.pi) + math.log(hyp / k)) - correction
    peak = log_base + k * math.log1p(shift / k) - 2 * shift
    if peak < -750:
        return -math.inf
    scale = math.sqrt(hyp)

    def local_integrand(t):
        v = t / scale
        exponent = -(k + shift) * _expm1_minus_x(v) - shift * _expm1_minus_x(-v)
        return math.exp(exponent)

    # k>=1. The slowest standardized tail here is the log-Gamma(1) left
    # tail, of order exp(-T); 48 is safely beyond double precision.
    area = quad(local_integrand, -48, 48, epsabs=1e-13, epsrel=1e-13)[0]
    return min(0.0, peak + math.log(area))


def _product_logtail(k, z):
    if z == 0:
        return 0.0
    if not math.isfinite(z):
        return -math.inf
    # Avoid unscaled underflow at large arguments. The large-order branch
    # also avoids a cancellation between log(K_k) and log(Gamma(k)).
    if k <= 100:
        scaled = float(kve(k, z))
        if math.isfinite(scaled) and scaled > 0:
            return min(0.0, math.log(2) + k * (math.log(z) - math.log(2))
                       + math.log(scaled) - z - gammaln(k))
    return _gamma_product_logtail(k, z)


def _scaled_rise_cdf(x, k, scale, target):
    """Integrate the positive angular CDF, retaining precision at small x."""
    # For product radius T=sqrt(X)||Z|| the angular probability is
    # (2/pi) asin(min(1,sqrt(x*scale/(2T)))). Differentiating H_k gives
    # the density of T: t H_(k-1)(t)/(2(k-1)), or t K_0(t) at k=1.
    kink = x / 2

    def integrand(y):
        t = scale * y
        if t == 0:
            return 0.0
        if k == 1:
            log_density = math.log(t) + math.log(kve(0, t)) - t
        else:
            log_density = math.log(t / (2 * (k - 1))) + _product_logtail(k - 1, t)
        angular = 1.0 if y <= kink else 2 / math.pi * math.asin(math.sqrt(kink / y))
        return scale * math.exp(log_density) * angular

    options = {"epsabs": target * 1e-12, "epsrel": 2e-10}
    return quad(integrand, 0, kink, **options)[0] + quad(integrand, kink, math.inf, **options)[0]


@lru_cache(maxsize=256)
def gaussian_rise_cutoff(dimension, alpha=0.05):
    """Return the (1-alpha) quantile of the absolute rise, in whitened units.

    dimension is the integer sum of the common-profile reading dimensions.
    The angular integral is deterministic. The return value is an absolute
    squared-residual difference, not divided by the total or minimum energy.
    """
    dimension = operator.index(dimension)
    if dimension < 2:
        raise ValueError("dimension must be an integer >= 2")
    if not 0 < alpha < 1:
        raise ValueError("alpha must lie strictly between zero and one")
    k = dimension / 2
    scale = math.sqrt(dimension)
    use_cdf = alpha > 0.5
    target = 1 - alpha if use_cdf else alpha

    def margin(scaled_rise):
        if scaled_rise == 0:
            return 1 - alpha
        if use_cdf:
            return target - _scaled_rise_cdf(scaled_rise, k, scale, target)
        rise = scale * scaled_rise

        def integrand(theta):
            angle_factor = 2 * math.sin(0.5 * theta)**2
            return math.exp(_product_logtail(k, rise / angle_factor))

        integral = quad(integrand, 0, math.pi, epsrel=2e-10,
                        epsabs=1e-12 * target)[0] / math.pi
        return integral - target

    upper = 4.0
    while margin(upper) > 0:
        upper *= 2
    root = brentq(margin, 0.0, upper, xtol=1e-300, rtol=2e-12)
    return root * scale
