"""T101–T102. E12–E14 composition, the declared Student law and the metric graph."""
import math

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import beta, betainc
from scipy.stats import chi2

from met import ours34
from met.full import Reading
from met.operator_score import gaussian_operator_profile


def test_known_standard_retains_a_noise_correction():
    # Independent F,A,G errors, G measures b*a directly.
    b = 2.
    cov = np.diag([2., 3., 5.])
    r = np.array([0., -b, 1.])
    z = np.eye(3)[:2]
    total = np.array([[1., 0., 1.], [0., 1., 0.]])
    shear = np.array([[1., b], [0., 1.]])
    def corrected(rows):
        return rows - np.outer(rows @ cov @ r, r)/(r @ cov @ r)
    np.testing.assert_allclose(corrected(total), shear @ corrected(z))
    np.testing.assert_allclose(corrected(z) @ cov @ r, 0, atol=1e-14)
    assert np.trace(total @ cov @ total.T) > np.trace(corrected(total) @ cov @ corrected(total).T)


def test_the_labelled_design_needs_two_precision_factors():
    m1, m2 = np.diag([4., 1.]), np.diag([1., 4.])
    a, b = m1 + 4*m2, 2*m1 + 5*m2
    np.testing.assert_allclose(np.linalg.solve(b, a), np.diag([8/13, 17/22]))
    assert 8/13 != 17/22


def test_spatial_total_loses_information_on_summing_forces():
    c = np.ones(2)
    tangent = np.kron(np.eye(2), c[:, None])
    total = np.kron(c, np.eye(2))
    v = np.diag([1., 9., 9., 1.]) + .1*(total.T @ total)
    full = tangent.T @ np.linalg.solve(v, tangent)
    coarse = c @ np.linalg.solve(total @ v @ total.T, c)
    assert c @ np.linalg.solve(full, c) == pytest.approx(2.)
    assert 1/coarse == pytest.approx(26/5)


def _asymmetric_split(sigma):
    a, b = [ours34.State([ours34.scalar(t, 1, sigma, sigma)]) for t in (100, 10)]
    def shift(body, m):
        _, s, c = body.ksc_m(m)
        return s/c
    m = brentq(lambda x: shift(a, x) + shift(b, 30-x), 12, 15)
    scores = []
    for body, x in ((a, m), (b, 30-m)):
        _, s, c = body.ksc_m(x)
        scores.append(s/math.sqrt(c))
    return a, b, m, scores


@pytest.mark.parametrize("sigma", [.01, .001])
def test_wrong_total_survives_even_as_noise_shrinks(sigma):
    a, b, m, scores = _asymmetric_split(sigma)
    assert m == pytest.approx(13.161790546)
    np.testing.assert_allclose(np.array(scores)*sigma, [6.5787894724, -.4053983306])
    assert ours34._lump_p_split(a, b, 30, m, "qpos") > .99999
    assert ours34._lump_p_split(a, b, 30, m, "joint") < 1e-6


@pytest.mark.xfail(strict=True, reason="E14 section 4 says +500,-500 at the false split. "
                   "The archived equations give +657.879,-40.540 at sigma=.01.")
def test_e14_displayed_scores_at_the_false_split():
    _, _, _, scores = _asymmetric_split(.01)
    np.testing.assert_allclose(scores, [500., -500.], atol=1)


def test_discordant_component_keeps_its_weight_in_joint():
    def block(xs):
        return ours34.State([ours34.isotropic([x, 0, 0], [1, 0, 0], .01, 1e-7) for x in xs])
    a, b = block([5, 6]), block([10]*20)
    assert ours34._lump_p_split(a, b, 15.75, 5.75, "qpos") < .001
    assert ours34._lump_p_split(a, b, 15.75, 5.75, "joint") == pytest.approx(.60283739)


def _student_cdf(q):
    # Two scalar residuals, nu=10. Substitute y=sqrt(1-B1) to remove the pole.
    v = math.exp(-q/11)
    def integrand(y):
        threshold = max(0., 1-v/(1-y*y))
        return 2*(1-y*y)**4 * betainc(.5, 5, threshold) / beta(5, .5)
    return quad(integrand, 0, math.sqrt(1-v), epsabs=1e-12, epsrel=1e-12)[0]


def test_declared_student_two_row_cut_and_archived_simulation():
    assert brentq(lambda x: _student_cdf(x)-.95, 5, 8) == pytest.approx(6.913823808, abs=1e-8)
    assert _student_cdf(6.9389873724) == pytest.approx(.95054330, abs=1e-8)


def _cost(y, cov, g):
    d = np.column_stack([np.eye(len(g)), -g])
    r = d @ y
    return r @ np.linalg.solve(d @ cov @ d.T, r)


def test_metric_profile_swap_and_change_of_frame():
    y = np.array([3., -1., .9, .7])
    g = np.array([[2., .4], [.4, 5.]])
    cov = np.diag([1., 3., 4., 2.]) + .2*np.ones((4, 4))
    k = _cost(y, cov, g)
    assert k == pytest.approx(-2*gaussian_operator_profile([Reading(y[:2], y[2:], cov)], g))
    swap = np.eye(4)[[2, 3, 0, 1]]
    assert _cost(swap @ y, swap @ cov @ swap.T, np.linalg.inv(g)) == pytest.approx(k)
    a = np.array([[2., .5], [0., 1.]])
    inv = np.linalg.inv(a)
    change = np.zeros((4, 4))
    change[:2, :2], change[2:, 2:] = inv.T, a
    assert _cost(change @ y, change @ cov @ change.T, inv.T @ g @ inv) == pytest.approx(k)
    assert not np.allclose(inv.T @ inv, np.eye(2))


def test_partial_axis_and_noncommuting_parallel_sum():
    a = np.diag([2., 5.])
    x = np.array([3., 0., 1., 0.])
    for yy in (.01, 1., 20.):
        b = np.diag([3., yy])
        assert _cost(x, np.eye(4), b) == 0 and (a+b)[1, 1] > 5
    b = np.array([[3., .5], [.5, 2.]])
    common = np.linalg.inv(np.linalg.inv(a)+np.linalg.inv(b))
    np.testing.assert_allclose(common, a @ np.linalg.solve(a+b, b))
    assert not np.allclose(a @ b, b @ a)


def test_isotropy_grid_can_exclude_the_truth_by_construction():
    truth = 1e-6
    rows = [np.r_[e, 1e6*e] for e in np.eye(2)]
    assert sum(_cost(y, np.eye(4), truth*np.eye(2)) for y in rows) == 0
    # The five E13 candidates that survive filtering are between these bounds.
    lo, hi = 1e-4, 1.15/math.tan(1e-4)
    residual = (1e6*lo-1)/math.hypot(1, lo) - 10
    fitted = 1e6/math.hypot(1, hi) - 10
    rise = 2*residual**2 * fitted**2/(1+fitted**2) - 100
    assert rise > 15000 and chi2.sf(rise, 4) < 1e-12
    assert chi2.sf(100, 8) < 1e-15
