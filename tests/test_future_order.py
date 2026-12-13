"""T115. Later instruments and the pointwise order of rise curves."""
from math import atan, cos, pi, sin, sqrt

import numpy as np
import pytest
from scipy.optimize import minimize_scalar
from scipy.stats import chi2, norm

from met.evidence import Curve
from met.full import Reading
from met.full_record_power import p_value


def instrument(a, eps, x, normal, mean):
    # The unwhitened mean pair is fixed while the instrument changes.
    s, c = sin(a), cos(a)
    rotation = np.kron([[s, c], [c, -s]], np.eye(3))
    cov = rotation.T@np.diag([eps**-2]*3+[1.]*3)@rotation
    obs = mean+rotation.T@np.r_[x/eps, normal]
    return Curve([Reading(obs[:3], obs[3:], cov)], scale=1.)


@pytest.mark.parametrize("a", [.3, .7, 1.25])
@pytest.mark.parametrize("r", [0., 1.5])
def test_future_row_with_a_fixed_physical_mean(a, r):
    x, n = np.array([2., 1., -1.]), np.array([-.5, 1., 1.])
    e = np.array([0., 1., 0.])
    mean = np.r_[r*e, r*e]
    for eps in [.5, .05, .005]:
        h = instrument(a, eps, x, n, mean)
        xx, nn = x+eps*r*(sin(a)+cos(a))*e, n+r*(cos(a)-sin(a))*e
        for s in [0., a, a+atan(eps), pi/2]:
            z, w = sin(s-a), eps*cos(s-a)
            expected = np.linalg.norm(z*xx-w*nn)**2/(z*z+w*w)
            assert h.at_angle(s) == pytest.approx(expected, abs=1e-8)


@pytest.mark.parametrize("energy,which", [(1., "local"), (80., "old")])
def test_pooled_minimum_selects_the_lower_of_two_limits(energy, which):
    # Use a broad angular search and a separate rescaled search.
    a, best = .45, 1.1
    x, n = np.array([2., 1., -1.]), np.array([-.5, 1., 1.])
    c = x@x
    low = np.linalg.eigvalsh(np.stack([x, n])@np.stack([x, n]).T)[0]
    rise = energy*sin(best-a)**2
    assert (rise < c-low) == (which == "local")
    errors = []
    for eps in [.02, .002, .0002]:
        h = instrument(a, eps, x, n, np.zeros(6))
        def pooled(t):
            return h.at_angle(t)+energy*sin(t-best)**2
        near = minimize_scalar(lambda z: pooled(a+atan(eps*z)), bounds=(-8., 8.),
                               method="bounded").fun
        far = minimize_scalar(pooled, bounds=(best-.3, best+.3), method="bounded").fun
        errors.append(abs(min(near, far)-low-min(c-low, rise)))
    assert errors[-1] < errors[0]/20
    assert errors[-1] < .002


def score(tau, d, l, n=3):
    return d/(1+max(0., l-d)**2/(n*n*(1+tau)))


def test_fixed_record_and_common_projection_comparisons():
    for l in [0., 5., 40., 100.]:
        ds = np.linspace(0., l+10, 101)
        values = [score(2*l+10-l-d, d, l) for d in ds]
        assert np.all(np.diff(values) > 0)
    for tau in [1., 100., 200.]:
        # d increases, l increases too, J stays fixed.
        values = [score(tau, d, d+.6*tau) for d in np.linspace(1., 3.)]
        assert np.all(np.diff(values) > 0)


def test_pointwise_comparison_counterexample_and_conflict_limit():
    u, v = np.array([10., 0., 0.]), np.array([0., sqrt(109), 0.])
    f, a = (u+v)/sqrt(2), (u-v)/sqrt(2)
    assert p_value(f, a, 1., saturation=0., perturbation=0.) < .048
    assert score(100., 4.5, 104.5) < .38 < 1.21/(1+81/909)
    assert 2*norm.sf(1.1)-chi2.sf(9, 3) > .24
    r = 1.e6
    assert score(100*r, 4.5*r, 104.5*r) == pytest.approx(9*100*4.5/100**2)
