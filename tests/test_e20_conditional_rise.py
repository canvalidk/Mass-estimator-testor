"""Positive-arc angular inversion on a common isotropic noise instrument."""

import math

import numpy as np
import pytest
from scipy.optimize import brentq
from scipy.stats import f

from explore.e20_conditional_rise import conditional_rise_p, profile_rise


def opposed_gram(mass):
    theta = math.atan(mass)
    sine, cosine = (1., 0.) if math.isinf(mass) else (math.sin(theta), math.cos(theta))
    force, acceleration = np.array([10., 10.]), np.array([-3., -3.1])
    along = sine * force + cosine * acceleration
    residual = cosine * force - sine * acceleration
    return along @ along, residual @ residual, along @ residual, theta


@pytest.mark.parametrize("dimension,h,k,cosine,theta", [
    (2, 4, 7, -.72, .27), (3, 4, 7, .72, .27),
    (2, 3, 1, .34, 1.24), (3, 3, 1, -.34, 1.24),
])
def test_conditional_tail_agrees_with_direct_deterministic_angular_integration(
        dimension, h, k, cosine, theta):
    # Build trial data with the required along length, residual length, and
    # signed angle. Minimize its residual by a separate dense angular search.
    levels = (np.arange(4096) + .5) / 4096
    cosines = np.cos(2 * math.pi * levels) if dimension == 2 else 2 * levels - 1
    cosines = np.r_[cosine, cosines]
    first = np.sqrt(k) * cosines
    second = np.sqrt(k) * np.sqrt(1 - cosines**2)
    deltas = np.linspace(-theta, math.pi / 2 - theta, 601)[:, None]
    cost = ((np.cos(deltas) * first - np.sin(deltas) * math.sqrt(h))**2
            + (np.cos(deltas) * second)**2)
    rise = k - np.minimum(k, cost.min(axis=0))
    threshold = rise[0]
    exact = conditional_rise_p(h, k, cosine * math.sqrt(h*k), theta, dimension)
    assert np.mean(rise[1:] >= threshold - 1e-12) == pytest.approx(exact, abs=.002)


@pytest.mark.parametrize("mass,expected", [
    (0, 1), (.305, .5004441090), (1, .00701906363),
    (50, .398492396), (1e6, .504441558), (math.inf, 1),
])
def test_exact_conditional_probabilities_on_the_opposed_readings(mass, expected):
    assert conditional_rise_p(*opposed_gram(mass), 2) == pytest.approx(expected, abs=1e-8)


def test_stationary_opposed_hill_is_kept_at_all_dimensions():
    mass = brentq(lambda m: opposed_gram(m)[2], .3, .31)
    h, k, cross, theta = opposed_gram(mass)
    assert abs(cross) < 1e-10
    assert theta == pytest.approx(math.atan(.3050069762))
    for dimension in (2, 3, 6, 50):
        assert conditional_rise_p(h, k, 0., theta, dimension) == pytest.approx(.5)
        assert conditional_rise_p(h, k, 0., math.pi/4, dimension) == pytest.approx(1.)


def test_exact_fit_can_collapse_the_spherical_set_to_one_mass():
    # Use one fixed, rank-one pair in 3D and vary the mass being tested.
    for delta in (.03, .15, -.1):
        h, k = math.cos(delta)**2, math.sin(delta)**2
        cross = math.cos(delta) * math.sin(delta)
        theta = .6 - delta
        assert profile_rise(h, k, cross, theta) == pytest.approx(k)
        assert conditional_rise_p(h, k, cross, theta, 3) < 1e-10
    assert conditional_rise_p(1., 0., 0., .6, 3) == 1


def test_positive_arc_endpoint_alone_exceeds_the_nominal_false_rejection_rate():
    h, k, cross, theta = opposed_gram(.305)
    rise = profile_rise(h, k, cross, theta)
    assert k - rise == pytest.approx(18.61)
    u = rise/k
    # Independent diagonalization of the rank-two quadratic comparison.
    v = np.array([math.cos(theta), -math.sin(theta)])
    endpoint = np.diag([0., 1.])
    low, high = np.linalg.eigvalsh(endpoint - (1-u)*np.outer(v, v))
    single_alternative_tail = f.cdf(-low/high, 2, 2)
    assert single_alternative_tail == pytest.approx(.073166510, abs=1e-9)
    assert single_alternative_tail > .05
