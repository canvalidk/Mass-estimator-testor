"""T94 §§3–7. Independent projection checks and the shared-acceleration limit."""
import math

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.optimize import nnls
from scipy.stats import chi2

from met.coupled import action_reaction, collision_ratio, common_acceleration
from met.ours37e import p_value
from met.shared_total import projected_p, scalar_cut, shared_rise


def cost(a, f, g, x, y, weights):
    b, c, d = weights
    return (b*c*np.sum((f-x*a)**2) + b*d*np.sum((g-y*a)**2)
            + c*d*np.sum((y*f-x*g)**2))/(b+c*x*x+d*y*y)


def test_shared_loss_and_what_summing_forgets():
    a, f, g = np.array([[1., 2.], [3., -1.], [0., 4.]])
    b, c, d = 2., 3., 7.
    x, y = .5, 2.
    u = (b*a+c*x*f+d*y*g)/(b+c*x*x+d*y*y)
    k = cost(a, f, g, x, y, (b, c, d))
    for v in [u, a, -g]:
        e, h = f-x*v, g-y*v
        loss = b*np.sum((a-v)**2)+c*np.sum(e**2)+d*np.sum(h**2)
        assert loss == pytest.approx(k+(b+c*x*x+d*y*y)*np.sum((v-u)**2))
        summed = b*np.sum((a-v)**2)+c*d/(c+d)*np.sum((e+h)**2)
        assert loss-summed == pytest.approx(np.sum((c*e-d*h)**2)/(c+d))
    # At zero measured acceleration, opposite measured forces cancel only in the sum.
    for x in [0., .1, 1., 2.]:
        assert cost(0*a, f, -f, x, 2-x, (b, c, d)) > 0


def test_signed_dual_and_collision_with_correlated_errors():
    force, a1, a2 = np.array([[1., 2.], [3., -1.], [0., 4.]])
    p, q = .25, 1.5
    b, c, d = 2., 3., 7.
    cov = np.diag(np.repeat([1/b, 1/c, 1/d], 2))
    row = action_reaction(force, a1, a2, cov)
    mu = 1/(p+q)
    reduced = np.sum((force-mu*np.array(row.acceleration))**2)/(1/b+mu**2*(1/c+1/d))
    phi = (b*force+c*p*a1-d*q*a2)/(b+c*p*p+d*q*q)
    full = cost(force, a1, -a2, p, q, (b, c, d))
    expected = b*np.sum((force-phi)**2)+c*np.sum((a1-p*phi)**2)+d*np.sum((a2+q*phi)**2)
    assert full == pytest.approx(expected)
    k = c*d/(c+d)
    curvature = b+k*(p+q)**2
    fit = (b*force+k*(p+q)*(a1-a2))/curvature
    omitted = np.sum((c*(a1-p*phi)+d*(a2+q*phi))**2)/(c+d)
    assert full-reduced == pytest.approx(omitted+curvature*np.sum((phi-fit)**2))
    assert cost(0*force, a1, -a1, p, q, (b, c, d)) > 0

    # The collision map is invertible. Check against GLS on the original two channels.
    r = q/p
    sigma = np.eye(4)+np.outer([1., 2., -3., 4.], [1., 2., -3., 4.])
    pair = collision_ratio(a1, a2, sigma)
    h = np.hstack([np.eye(2), -r*np.eye(2)])
    residual = h @ np.r_[pair.force, pair.acceleration]
    w = np.linalg.inv(sigma)
    design = np.vstack([np.eye(2), -r*np.eye(2)])
    z = np.r_[a1, a2]
    err = z-design @ np.linalg.solve(design.T @ w @ design, design.T @ w @ z)
    assert residual @ np.linalg.solve(h @ pair.cov @ h.T, residual) == pytest.approx(err @ w @ err)


def test_only_the_cross_entry_changes():
    a, f = np.array([[1., 0.], [1., 1.]])
    g = np.array([1., -1.])
    plus, minus = np.stack([a, f, f]), np.stack([a, f, g])
    delta = plus @ plus.T - minus @ minus.T
    np.testing.assert_array_equal(delta, [[0, 0, 0], [0, 0, 2], [0, 2, 0]])
    for x, y in [(0., 1.), (1., 1.), (1., 2.)]:
        diff = cost(a, f, f, x, y, (1, 1, 1))-cost(a, f, g, x, y, (1, 1, 1))
        assert diff == pytest.approx(-4*x*y/(1+x*x+y*y))
        dual = cost(a, f, -f, x, y, (1, 1, 1))-cost(a, f, -g, x, y, (1, 1, 1))
        assert dual == pytest.approx(-diff)
    # Unrestricted principal eigenvectors are feasible in these two examples.
    for data, profiled, keep in [(plus, 2/3, False), (minus, 2., True)]:
        eig, vec = np.linalg.eigh(data @ data.T)
        assert (vec[:, -1]*vec[0, -1] > 0).all()
        assert cost(*data, 1., 1., (1, 1, 1)) == pytest.approx(profiled)
        assert bool(49*(profiled-eig[:2].sum()) <= chi2.ppf(.95, 4)) is keep


@pytest.mark.parametrize("m,s", [(0., 1.), (.1, 3.), (1., 1.), (2., 10.)])
def test_scalar_rise_against_two_nonnegative_least_squares_problems(m, s):
    z = np.random.default_rng(2026121402).normal(size=(30, 3))
    wedge = np.array([[1., 1.], [m/s, 0.], [0., m]])
    if not m:
        wedge = wedge[:, :1]

    def distance(h, obs):
        return min(nnls(h, obs)[1], nnls(h, -obs)[1])**2

    expected = [distance(wedge, obs)-distance(np.eye(3), obs) for obs in z]
    np.testing.assert_allclose(shared_rise(z[:, 0], s*z[:, 1], z[:, 2], s, m), expected, atol=1e-12)


def test_sum_comparison_matches_actual_t94_and_decisions_cross():
    for m in [0., .2, 1., 20.]:
        assert shared_rise(0., 3., -3., 1., m) == pytest.approx(9/(1+m*m))
    for a, f, g, s, m in [(10., 12., 13., 1., 2.), (1., 11., -9., 1., 2.),
                           (-1., 3., 1., 2., .4), (.2, -5., 3., 10., 1.)]:
        row = common_acceleration([f], [a], [g], [a], np.diag([s*s, 2., 1., 2.]))
        assert float(projected_p(a, f, g, s, m)) == pytest.approx(p_value([row], m), abs=1e-9)
    cut = scalar_cut(1., 2.)
    assert projected_p(10., 12., 13., 1., 2.) < .05
    assert shared_rise(10., 12., 13., 1., 2.) == pytest.approx(25/6)
    assert 25/6 < cut < 16.2
    assert projected_p(1., 11., -9., 1., 2.) == 1.
    assert shared_rise(1., 11., -9., 1., 2.) == pytest.approx(16.2)


def test_angle_bound_and_cut():
    # Integrate the in-plane tail alone before adding the independent normal square.
    for s, m in [(1., 0.), (1., 1.), (10., 1.), (.1, 5.)]:
        width = math.acos(1/math.hypot(1, m/s)/math.hypot(1, m))
        for delta in (0., width/3, width/2):
            for t in (.2, 2., 8.):
                tail = sum(quad(lambda r: math.exp(-t/(2*math.sin(r)**2)), 0, math.pi/2-gap)[0]
                           for gap in (delta, width-delta))/math.pi
                assert tail <= (1-width/math.pi)*math.exp(-t/2)+1e-10
        cut = scalar_cut(s, m)
        w = width/math.pi
        assert w*chi2.sf(cut, 1)+(1-w)*chi2.sf(cut, 2) == pytest.approx(.05)


def test_shared_boundary_has_the_t92_local_rise():
    x, y = np.random.default_rng(2026121403).normal(size=(2, 100))
    push = 1.e6
    for s in [math.sqrt(2), 10.]:
        rho = s/math.sqrt(2)
        a = (x-rho*y)/math.hypot(1, rho)
        b = (rho*x+y)/math.hypot(1, rho)
        expected = b*b+np.minimum(a, 0)**2-np.minimum(x, 0)**2
        actual = shared_rise(push-.3, s*x, push-.3+math.sqrt(2)*y, s, 1.)
        np.testing.assert_allclose(actual, expected, atol=.0001)
