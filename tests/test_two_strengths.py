"""T107. Geometry, power derivatives and incompatible exact optima.

All probabilities here are deterministic integrals. Normalization of the
alternative likelihood is for the full record, before conditioning on U.
"""
from math import exp, pi, sqrt, sinh

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import roots_legendre
from scipy.stats import chi2, norm

from met.full_record_power import window, conditional_tail
from met.ours37e import exact_clr_p_arc


def _boundary(tau, nodes):
    # For d near q and tau in [1,2] the endpoint gain always wins.
    def tail(d):
        z = sqrt(2*(tau+d))-sqrt(tau)
        density = 2*norm.pdf(sqrt(2*d+tau))*np.expm1(sqrt(tau)*z)/sqrt(tau)
        return density+2*norm.sf(z)
    q = brentq(lambda d: tail(d)-.05, 3., 8.)
    m = sqrt(2*tau*(q+tau))-tau
    fd = 2*norm.pdf(sqrt(2*q+tau))*np.expm1(m)/sqrt(tau)
    x, weights = nodes
    w = m*(x+1)/2
    dw = weights*np.exp(w)*m/(2*np.expm1(m))
    return q, fd, w, dw


def _covariance(tau, r, nodes):
    q, fd, w, dw = _boundary(tau, nodes)
    a = 1.25*tau+q/2

    def h(s):
        y = r*np.sqrt(s)
        return np.sinh(y)/y

    likelihood = (h(a+w/2)+h(a-1.5*w))/2
    leftover = q+tau-2*w
    b = leftover/(1+leftover)
    cov = dw@((b-dw@b)*likelihood)
    return cov, -exp(-5*r*r/8)*fd*window(tau)*q/(1+q)*cov


def _unconditional_derivative(r, order):
    nodes = roots_legendre(order)
    return sum(a*chi2.pdf(1.5+.5*x, 3)*_covariance(1.5+.5*x, r, nodes)[1]
               for x, a in zip(*nodes))/2


@pytest.mark.parametrize("r,expected", [
    (.5, -3.10447179974e-7), (3., 4.05046710972e-7), (5., 3.32929294625e-9)])
def test_power_derivative_after_recalibrating(r, expected):
    for order in (24, 48):
        assert _unconditional_derivative(r, order) == pytest.approx(
            expected, abs=1e-15, rel=1e-8)


def test_endpoint_strip_and_strict_signs():
    nodes = roots_legendre(36)
    for tau in np.linspace(1, 2, 13):
        q, f, w, dw = _boundary(tau, nodes)
        assert tau < q < chi2.ppf(.95, 3)
        assert exact_clr_p_arc(q, tau, pi/4, pi/2, 3) == pytest.approx(.05, abs=1e-9)
        assert dw.sum() == pytest.approx(1.)
        assert f > 0
        assert _covariance(tau, .5, nodes)[0] > 0
        assert _covariance(tau, 5., nodes)[0] < 0
        m = sqrt(2*tau*(q+tau))-tau
        a = 1.25*tau+q/2
        assert a == pytest.approx(tau+m/2+m*m/(4*tau))
        assert dw@w/2 > .35*sqrt(a)
    assert 1/(1-exp(-1.96))-1/1.96 > .65
    assert 1/1.71**2+1/3.92+.25 < .85
    assert exp(1.75/(1+1.102))/1.102 > 2


def test_critical_score_moves_by_the_conditional_mean():
    tau = 1.5
    q, _, w, dw = _boundary(tau, roots_legendre(40))
    l = tau+q-2*w
    slope = -window(tau)*q/(1+q)*(dw@(l/(1+l)))
    eps = .01
    def level(c):
        return conditional_tail(c, tau, pi/4, 3, saturation=0, perturbation=eps)-.05
    moved = brentq(level, 4., 6.)
    assert (moved-q)/eps == pytest.approx(slope, abs=2e-6)


def test_central_gain_inversion_and_weak_power_order():
    # Independent eigensolver and both endpoint fits recover w in §2.
    for t in (.1, 1., 10., 100.):
        rng = np.random.default_rng(107)
        v = 3*rng.standard_normal((400, 3))
        B = np.sum(v*v, axis=1)
        w = abs(sqrt(t)*v[:, 0])
        gram = np.zeros((len(B), 2, 2))
        gram[:, 0, 0], gram[:, 1, 1] = t, B
        gram[:, 0, 1] = gram[:, 1, 0] = w
        d = np.where(B <= t, np.linalg.eigvalsh(gram)[:, 1]-t, (B-t)/2+w)
        l = B-d
        rec = np.where(B <= t, np.sqrt(np.maximum(d*(t-l), 0.)), (t+d-l)/2)
        np.testing.assert_allclose(w, rec, atol=2.e-11)
        x = t+B/4
        def h(s):
            y = .5*np.sqrt(s)
            return np.sinh(y)/y
        p = (h(x+w)+h(x-w))/2
        # Check every ordered pair allowed by the comparison in T107.
        pairs = ((d[:, None] < d) & (l[:, None] < l) & (d[:, None] < 7.82))
        assert np.all((p[:, None] < p)[pairs])


def _np_tail(r, q):
    # U=2e_1. At V perpendicular with B=4(q-4), P_r=H_r(q).
    def h(s):
        y = r*sqrt(max(0., s))
        return sinh(y)/y if y else 1.
    def diff(z, w):
        x = 4 + (z*z+w)/4
        return (h(x+2*z)+h(x-2*z))/2-h(q)
    z0 = brentq(lambda z: diff(z, 0.), 0., 10.)
    def density(z):
        w = brentq(lambda b: diff(z, b), 0., 4*(q-4)+1)
        return 2*norm.pdf(z)*exp(-w/2)
    return quad(density, 0., z0, epsabs=1.e-11)[0]+2*norm.sf(z0)


def test_distinct_optima_at_two_fixed_lengths():
    assert _np_tail(1., 7.) == pytest.approx(.02296963132)
    assert _np_tail(2., 7.) == pytest.approx(.07029132322)
    assert _np_tail(.5, 7.) < .05 < _np_tail(5., 7.)
