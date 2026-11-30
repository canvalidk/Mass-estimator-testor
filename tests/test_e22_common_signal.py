"""Independent controls for the common-instrument shell coverage proof."""

import math

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import beta, betainc, betaincc
from scipy.stats import chi2, f


def central_calibration(d, alpha):
    q = f.isf(alpha, 1, d)

    def probability(a):
        def at_angle(theta):
            sine_sq = math.sin(theta) ** 2
            y = (q + math.sqrt(q*q + 4*d*a*sine_sq)) / (2*d*sine_sq)
            return (4*(1+y)/(2+y)**2)**(d/2)

        return (2/math.pi) * quad(at_angle, 0, math.pi/2, epsabs=2e-12)[0]

    high = 1.0
    while probability(high) > alpha:
        high *= 2
    return q, brentq(lambda a: probability(a)-alpha, 0, high)


def conditional_miss(d, q, a, h):
    # At the rejection boundary y is K/l, with K the true residual and l
    # the whole-line minimum. Invert the product to get the squared cosine.
    b = (d+q)*(1+h)
    y = (2*d+b+math.sqrt((2*d-b)**2+4*d*(1+h)*a))/(2*d*(1+h))
    eigenvalue = 1/y
    z = max(0.0, (1-eigenvalue)*(1-eigenvalue/h))
    return betaincc(0.5, d/2, z)


def direction_density(m, v, t):
    """Shifted-to-central likelihood ratio at t=H/(H+K), averaging over rays."""
    s = v*v*t
    if v > 1 and s <= v*v-1:
        return 0.0
    base = abs(1-v*v)
    increment = s if v <= 1 else s-base
    factor = 1.0 if v <= 1 else (increment/s)**((m-2)/2)
    terms = []
    for j in range(m):
        for k in range(m-j):
            moment = beta(j+k+0.5, (m-1)/2)/beta(0.5, (m-1)/2)
            terms.append(math.comb(2*m-1, 2*j) * math.comb(m-1-j, k)
                         * base**(m-1-j-k) * increment**(j+k) * moment)
    return factor * math.fsum(terms)


def central_density(t, m):
    return (t*(1-t))**(m/2-1)/beta(m/2, m/2)


def direct_shifted_cdf(m, v, t):
    """Independent CDF from the length and direction of X on the original shell."""
    h = t/(1-t)

    def at_fraction(x):
        cos_limit = (h*(1-x)-v*v-x)/(2*v*math.sqrt(x))
        theta_fraction = np.clip((cos_limit+1)/2, 0.0, 1.0)
        return central_density(x, m) * betainc((m-1)/2, (m-1)/2, theta_fraction)

    return quad(at_fraction, 0, 1, epsabs=2e-10, limit=200)[0]


@pytest.mark.parametrize("m,v", [(2, .65), (3, 1.0), (3, 1.08), (6, 1.5)])
def test_translated_shell_density_against_independent_cdf(m, v):
    edge = max(0.0, 1-1/(v*v))
    points = np.linspace(0, 1, 73)
    ratios = [direction_density(m, v, t) for t in points]
    assert np.all(np.diff(ratios) >= -1e-13)
    density = lambda t: central_density(t, m)*direction_density(m, v, t)
    assert quad(density, edge, 1)[0] == pytest.approx(1, abs=3e-9)
    t = (1+edge)/2
    assert quad(density, edge, t)[0] == pytest.approx(direct_shifted_cdf(m, v, t), abs=2e-8)


@pytest.mark.parametrize("m", [2, 3, 6])
def test_conditional_crossing_and_integrated_shell_probability(m):
    d = m-1
    q, a = central_calibration(d, .05)
    x = math.sqrt(d*(a-q))
    h_cross = x*(d+q)/((d+x)*(x-q))
    assert conditional_miss(d, q, a, h_cross) == pytest.approx(.05, abs=3e-14)
    assert conditional_miss(d, q, a, .8*h_cross) > .05
    assert conditional_miss(d, q, a, 1.2*h_cross) < .05

    # f=1 until the small Gram eigenvalue can exceed its critical value
    # even at z=0. Split there to integrate the square-root shoulder.
    f_rise = (q+math.sqrt(q*q+4*d*a))/(2*d)
    t_shoulder = 1/(2+f_rise)
    for v in (0.0, .3, 1.0, 1.08, 1.5):
        edge = max(0, 1-1/(v*v)) if v else 0

        def integrand(t):
            miss = conditional_miss(d, q, a, t/(1-t))
            return central_density(t, m)*direction_density(m, v, t)*miss

        splits = [t_shoulder] if edge < t_shoulder < 1 else []
        probability = quad(integrand, edge, 1, points=splits, epsabs=1e-10)[0]
        if v == 0:
            assert probability == pytest.approx(.05, abs=2e-9)
        else:
            assert probability < .05


@pytest.mark.parametrize("m", [1.75, 2, 3, 6, 20, 100])
def test_quantile_upper_bound_on_scaled_calibration(m):
    d = m-1
    _, a = central_calibration(d, .05)
    p = math.sqrt(-math.expm1(2*math.log(.05)/d))
    assert a/d < (2*p/(1-p))**2


@pytest.mark.parametrize("v", [0.0, 0.8, 1.2])
def test_original_fixed_fractional_count_on_a_three_coordinate_shell(v):
    m, radius = 3, 3.5
    # At v=0 this is the unmodified one-block effective count at this radius.
    # At v>0 hold that same count fixed to check the deterministic-c corollary.
    c = m*chi2.cdf(radius**2, 2*m)
    assert 1 < c < m
    d = m-1
    q_c, a_c = central_calibration(c-1, .05)
    q_scaled, a_scaled = (d*q_c/(c-1), d*a_c/(c-1))
    edge = max(0, 1-1/(v*v)) if v else 0.0

    def integrand(t):
        miss = conditional_miss(d, q_scaled, a_scaled, t/(1-t))
        return central_density(t, m)*direction_density(m, v, t)*miss

    probability = quad(integrand, edge, 1, epsabs=2e-9, limit=200)[0]
    assert 0 < probability < .05
    if v == 0:
        # Independently integrate the coupled eigen-spread at physical M.
        def null_by_angle(theta):
            z = math.sin(theta)**2
            y = (q_c+math.sqrt(q_c*q_c+4*(c-1)*a_c*z))/(2*(c-1)*z)
            return (4*(1+y)/(2+y)**2)**(d/2)

        direct = 2/math.pi * quad(null_by_angle, 0, math.pi/2)[0]
        assert probability == pytest.approx(direct, abs=2e-8)
