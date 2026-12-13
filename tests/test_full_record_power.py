"""T106. Deterministic checks of exact, strong and fixed-conflict calculations."""
from math import atan, exp, inf, pi, sqrt

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.stats import chi2, norm

from met.full_record_power import conditional_tail, p_value, score
from met.ours37e import exact_clr_p_arc
from met.ours37e import p_value as rise_p
from met.full import isotropic


def test_previous_discount_loses_local_power():
    def power(c, h):
        def integrand(w):
            k = sqrt(c*(1+w/3))
            return .5*exp(-.5*w)*(norm.sf(k-h)+norm.sf(k+h))
        return quad(integrand, 0, inf, epsabs=1e-11)[0]
    c = brentq(lambda x: power(x, 0)-.05, 1, 5)
    assert c == pytest.approx(2.649349133, abs=1e-9)
    k = norm.isf(.025)
    assert norm.sf(k-2)+norm.sf(k+2) == pytest.approx(.516005274, abs=1e-9)
    assert power(c, 2) == pytest.approx(.478714544, abs=1e-9)


@pytest.mark.parametrize("tau", [0., .5, 1.5, 15., 100.])
@pytest.mark.parametrize("theta", [0, .2, pi/4, 1.5, pi/2])
@pytest.mark.parametrize("n", [3, 6])
def test_angular_integral_against_existing_clr(tau, theta, n):
    p = conditional_tail(4, tau, theta, n, saturation=0, perturbation=0)
    assert p == pytest.approx(exact_clr_p_arc(4, tau, theta, pi/2, n), abs=1e-7)


def test_thin_angular_transition_near_five_percent():
    # Without endpoint subdivisions the radial integral returned .05006.
    d, tau, theta = 7.812, .0001, .02
    reference = exact_clr_p_arc(d, tau, theta, pi/2, 3)
    assert .0499 < reference < .05
    actual = conditional_tail(d, tau, theta, 3, saturation=0, perturbation=0)
    assert actual == pytest.approx(reference, abs=1e-10)


def test_mass_input_matches_existing_observer():
    f = np.array([[1., 2., -1.], [0., 1., 3.]])
    a = np.array([[.5, .1, .7], [.3, .1, 2.]])
    rows = [isotropic(x, y, 1., 1.) for x, y in zip(f, a)]
    for m in (0., .4, 1., 3., inf):
        assert p_value(f, a, m, saturation=0, perturbation=0) == pytest.approx(
            rise_p(rows, m), abs=1.e-7)


@pytest.mark.parametrize("lam,eps", [(0., 1.), (1., 0.), (1., 1.)])
def test_conditional_size_by_independent_coordinate_integration(lam, eps):
    # At theta=pi/4, condition instead on W ~ chi-square(2) perpendicular
    # to U. Here we invert in |z| by solving the tilted 2x2 fit directly.
    opts = dict(saturation=lam, perturbation=eps)
    tau = 1.5
    c = brentq(lambda x: conditional_tail(x, tau, pi/4, 3, **opts)-.05, 2., 7.)
    def integrand(w):
        def diff(z):
            b = z*z+w
            gram = np.array([[tau, sqrt(tau)*z], [sqrt(tau)*z, b]])
            if b <= tau:
                d = np.linalg.eigvalsh(gram)[1]-tau
            else:
                p = np.array([1., 1.])/sqrt(2)
                d = p@gram@p-tau
            return score(d, b-d, tau, 3, **opts)-c
        # Cross-check the threshold on each side of the numerical root.
        # This check is specific to the fixtures above.
        # The exact size proof in T106 uses absence of positive atoms.
        if diff(0) >= 0:
            assert diff(1.) > 0 and diff(10.) > 0
            return .5*exp(-w/2)
        z = brentq(diff, 0., 20.)
        assert diff(.5*z) < 0 < diff(z+1.)
        return exp(-w/2)*norm.sf(z)
    # For this test the critical region only uses endpoint gains.
    size = quad(integrand, 0, 70, epsabs=1e-9, points=range(1, 20), limit=150)[0]
    assert size == pytest.approx(.05, abs=1e-7)


def test_t105_scene_and_exact_zero_padding():
    f = np.array([10., sqrt(109.), 0.])/sqrt(2)
    a = np.array([10., -sqrt(109.), 0.])/sqrt(2)
    assert p_value(f, a, 1., saturation=0, perturbation=0) == pytest.approx(.0356972114)
    opts = dict(saturation=1., perturbation=0.)
    p = p_value(f, a, 1., **opts)
    assert p == pytest.approx(.418043017, abs=2.e-7)
    assert 2*norm.sf(1.1)-chi2.sf(9, 3) > .24
    assert 1.1**2/(1+81/909) > score(4.5, 104.5, 100., 3, **opts)
    zero = np.zeros(3)
    assert p_value([zero, f], [zero, a], 1., **opts) == p
    assert p_value(zero, zero, 1., **opts) == 1.
    assert p_value(a, f, 1., **opts) == p
    assert p_value(a, f, .5, **opts) == pytest.approx(p_value(f, a, 2., **opts))


def test_nonzero_conflict_spread_and_recovery_on_strong_signal():
    # At 1, U length r and orthogonal V length r sqrt(1.09) give
    # score limit 9*2.09*.045/1.045². A neighboring candidate survives.
    opts = dict(saturation=1., perturbation=1.)
    r = 10000.
    x = score(.045*r*r, 1.045*r*r, r*r, 3, **opts)
    limit = 9*2.09*.045/1.045**2
    assert x == pytest.approx(limit, rel=2.e-6)
    assert conditional_tail(x, r*r, pi/4, 3, **opts) == pytest.approx(
        chi2.sf(limit, 1), abs=2.e-6)
    assert chi2.sf(limit, 1) > .05
    # Strong signal with bounded residual. Compare the same fitted
    # energy but keep D,L fixed while tau increases.
    x = score(4., 3., r*r, 3, **opts)
    assert x == pytest.approx(4., abs=1e-7)
    assert conditional_tail(x, r*r, pi/4, 3, **opts) == pytest.approx(
        chi2.sf(4, 1), abs=1e-7)


def test_within_record_order_and_fixed_projection_comparison():
    opts = dict(saturation=1., perturbation=1.)
    d = np.linspace(0., 10., 501)
    for l in (.1, 3., 100.):
        within = [score(x, l, 10-x, 3, **opts) for x in d]
        assert np.all(np.diff(within) > 0)
        fixed = [score(x, l, 1.5, 3, **opts) for x in d]
        assert np.all(np.diff(fixed) > 0)
        assert all(score(x, l+1, 1.5, 3, **opts) < v for x, v in zip(d[1:], fixed[1:]))
    assert p_value([2., 0., 0.], [1., 0., 0.], 2., **opts) == 1.


def test_opposed_fibre_and_endpoint_cases():
    opts = dict(saturation=1., perturbation=1.)
    for x in (.5, 2., 5.):
        f = np.array([x, 0., 0.])
        assert p_value(f, -f, 1., **opts) == pytest.approx(chi2.sf(2*x*x, 3))
        assert p_value(f, -f, 0., **opts) == 1.
        assert p_value(f, -f, inf, **opts) == 1.
    with pytest.raises(ValueError):
        p_value([1.], [2.], 1., **opts)
    with pytest.raises(ValueError):
        conditional_tail(1., 1., atan(1.), 3, saturation=-1., perturbation=0.)
