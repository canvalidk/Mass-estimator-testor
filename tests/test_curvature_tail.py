"""T114. Exact size, comparison C and unbiasedness."""
from math import atan, cos, inf, pi, sin, sqrt

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.stats import chi2, ncx2, norm

from met.curvature_tail import null_tail, p_value
from met.full_record_power import p_value as t106


def test_bound_for_more_frequent_retention_of_a_false_mass():
    m = 1/40
    true = (6*m-.002)/(6+.002*m)
    acc = (6+.002*m)/sqrt(1+m*m)
    assert 0 < true < m
    assert acc*(m*true+1)/sqrt(1+m*m) == pytest.approx(6)
    assert acc*(true-m)/sqrt(1+m*m) == pytest.approx(-.002)
    assert norm.cdf(3)-norm.cdf(1.5) > .05 > chi2.sf(8, 3)
    assert 3.2**2+5 < 16 and 2*8*3.2*m < 2.25
    derivative = (chi2.cdf(4, 3)*sqrt(8/9)*(norm.pdf(2.9)-norm.pdf(3.2))*chi2.cdf(5, 2)
                  - norm.pdf(0)*norm.cdf(-6))
    assert derivative > .00228
    assert .95+.002*derivative-.002**2/sqrt(2) > .9500017


@pytest.mark.parametrize("r", [4., 6., 8.])
def test_asymmetric_t89_rejection_boxes(r):
    theta = atan(1/40)
    u = np.array([r, 0., 0.])
    v = np.array([3., 2., 0.])
    def tail(v):
        f, a = sin(theta)*u+cos(theta)*v, cos(theta)*u-sin(theta)*v
        return t106(f, a, 1/40, saturation=0., perturbation=0.)
    assert tail(v) < .05 < tail(-v)


def acceptance(q, tau, shift=0., transverse=0., endpoint=False):
    left = sqrt(q+tau) if endpoint else sqrt(q)
    def integrand(x):
        return norm.pdf(x-shift)*ncx2.cdf(q+tau-x*x, 2, transverse)
    return quad(integrand, -left, sqrt(q), epsabs=1e-10)[0]


@pytest.mark.parametrize("tau", [0., .5, 4., 50., 400.])
@pytest.mark.parametrize("endpoint", [False, True])
def test_exact_size_by_integrating_the_kept_section(tau, endpoint):
    q = brentq(lambda k: null_tail(k, tau, endpoint=endpoint)-.05, .0001, 10.)
    assert acceptance(q, tau, endpoint=endpoint) == pytest.approx(.95)
    assert q <= chi2.ppf(.95, 3)+1e-10
    for z, w in [(.5, .0), (0., .5), (1., 2.)]:
        pos = acceptance(q, tau, z, w, endpoint)
        neg = acceptance(q, tau, -z, w, endpoint)
        if z == 0. and tau > 100:
            # The probability change here is smaller than an ulp at .95.
            # Integrate the difference of survival probabilities directly.
            left = sqrt(q+tau) if endpoint else sqrt(q)
            def improvement(x):
                b = q+tau-x*x
                return norm.pdf(x)*(ncx2.sf(b, 2, w)-chi2.sf(b, 2))
            gain = quad(improvement, -left, sqrt(q), epsabs=1.e-98)[0]
            assert 0. < gain < 1.e-65
        else:
            assert (pos+neg)/2 < .95
        assert pos <= neg+1e-10
        if not endpoint:
            assert pos == pytest.approx(neg)


@pytest.mark.parametrize("m", [0., .01, 1., 15., inf])
def test_channel_exchange_and_joint_rotation(m):
    f, a = np.array([2., -1., 4.]), np.array([.5, -2., 3.])
    p = p_value(f, a, m)
    assert p_value(a, f, 1/m if m else inf) == pytest.approx(p)
    assert p_value(np.roll(f, 1), np.roll(a, 1), m) == pytest.approx(p)


def test_endpoint_jump_is_real_and_all_minima_survive():
    f, a = [-4., 0., 0.], [8., 0., 0.]
    assert p_value(f, a, 0.) == p_value(a, f, inf) == 1.
    assert p_value(f, a, 1.e-8) < .001
    assert p_value([4, 0, 0], [8, 0, 0], .5) == pytest.approx(1.)
    assert p_value([0, 0, 0], [0, 0, 0], 1.) == 1.
    assert p_value([1, 0, 0], [-1, 0, 0], 1.) == pytest.approx(chi2.sf(2, 3))


def test_limit_edges_at_a_fixed_interior_signal():
    r = 1000.
    theta = .43
    f, a = [r*sin(theta), 0., 0.], [r*cos(theta), 0., 0.]
    for sign in [-1., 1.]:
        def tail(x):
            return p_value(f, a, np.tan(theta+sign*x/r))
        assert brentq(lambda x: tail(x)-.05, .1, 4.) == pytest.approx(norm.ppf(.975), abs=2e-6)


def test_bad_readings():
    with pytest.raises(ValueError):
        p_value([1, 2], [3, 4], 1.)
    with pytest.raises(ValueError):
        p_value([1, 2, 3], [0, 1, 1], -1.)
    with pytest.raises(ValueError):
        null_tail(-1., 4.)
