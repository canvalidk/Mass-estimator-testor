"""Worked checks for explore/e29-measurement.md. Universal statements are analytic."""

import numpy as np
import pytest
from scipy.linalg import block_diag
from scipy.optimize import minimize_scalar

from met.evidence import Curve
from met.full import Reading, isotropic


def audit(z, sigma, equations):
    """Worst linear balance and the corresponding single correction."""
    r = equations @ z
    v = equations @ sigma @ equations.T
    b = np.linalg.solve(v, r)
    ell = equations.T @ b
    e = sigma @ ell
    if np.any(r):
        radius = abs(ell @ z) / np.sqrt(ell @ sigma @ ell)
    else:
        radius = 0.
    np.testing.assert_allclose(equations @ (z-e), 0., atol=1e-11)
    assert e @ np.linalg.solve(sigma, e) == pytest.approx(radius**2)
    if radius:
        # A lossless rewiring with one nonzero scalar miss and an
        # independent, exactly compatible remainder in a hyperplane.
        direction = ell / radius
        transform = np.eye(len(z)) - np.outer(sigma @ direction, direction)
        assert direction @ sigma @ direction == pytest.approx(1.)
        assert direction @ z == pytest.approx(radius)
        np.testing.assert_allclose(transform @ sigma @ direction, 0., atol=1e-11)
        np.testing.assert_allclose(transform @ z, z-e, atol=1e-11)
        np.testing.assert_allclose(transform @ (z-e), z-e, atol=1e-11)
    return radius**2, e


@pytest.mark.parametrize("mass", [.25, 1., 3.])
def test_one_witness_passes_all_sampled_questions_at_the_predicted_radius(mass):
    # Vary correlated instruments and independent windows. The tester uses QR.
    rng = np.random.default_rng(281215)
    readings, equations, data = [], [], []
    for _ in range(3):
        a = rng.normal(size=(4, 4))
        sigma = a @ a.T + .5*np.eye(4)
        z = rng.normal(size=4)
        readings.append(Reading(z[:2], z[2:], sigma))
        equations.append(np.hstack((np.eye(2), -mass*np.eye(2))))
        data.append(z)
    cov = block_diag(*(r.cov for r in readings))
    z = np.concatenate(data)
    k, e = audit(z, cov, block_diag(*equations))
    assert k == pytest.approx(Curve(readings)(mass))
    assert k == pytest.approx(sum(Curve([r])(mass) for r in readings))
    # Check every sampled linear readout against that same witness.
    directions = rng.normal(size=(300, z.size))
    variance = np.sum((directions @ cov) * directions, axis=1)
    assert np.all((directions @ e)**2 <= k*variance + 1e-11)


def test_matching_reading_and_free_force_sum():
    for z, sd, expected, fit in [([4, 2], [1, 1], 2., 3.),
                                  ([5, 0], [3, 4], 1., 16/5),
                                  ([2, 2], [3, 4], 0., 2.)]:
        k, e = audit(np.array(z), np.diag(np.square(sd)), np.array([[1., -1.]]))
        assert k == pytest.approx(expected)
        np.testing.assert_allclose(np.array(z)-e, [fit, fit])
    # Equal gauges, total discrepancy 2. Compare radii in common scalar units.
    net = 2/np.sqrt(2)
    assert (1**4+1**4)**.25 < net < 1+1
    assert np.hypot(1, 1) == pytest.approx(net)


@pytest.mark.parametrize("first", [0, 1])
def test_correlated_last_charge(first):
    sigma = np.array([[9., 3.], [3., 4.]])
    e = np.array([2., -1.])
    last = 1-first
    factor = sigma[last, first] / sigma[first, first]
    conditional = sigma[last, last] - factor*sigma[first, last]
    visible = e[first]**2 / sigma[first, first]
    final = (e[last] - factor*e[first])**2 / conditional
    assert visible+final == pytest.approx(e @ np.linalg.solve(sigma, e))
    assert final != pytest.approx(e[last]**2 / sigma[last, last])


def test_same_push_exposes_unequal_fits_despite_equal_minima():
    orders = [lambda u: (1-u)**2/3 + u**2, lambda u: u**2/3 + (1-u)**2]
    initial = [minimize_scalar(bill) for bill in orders]
    assert [s.fun for s in initial] == pytest.approx([.25, .25])
    assert [s.x for s in initial] == pytest.approx([.25, .75])
    added = [minimize_scalar(lambda u: bill(u) + (.25-u)**2) for bill in orders]
    assert [s.fun for s in added] == pytest.approx([.25, 11/28])
    for w in [.24, .25, .26]:
        left, right = (minimize_scalar(lambda u: bill(u) + (w-u)**2).fun for bill in orders)
        assert left < 9/28 < right


def test_different_winners_under_same_calibration():
    rows = [(5., 1.), (5., 7.)]
    curve = Curve([isotropic(np.array([f]), np.array([a]), 1., 1.) for f, a in rows])

    def fourth(m):
        terms = []
        for f, a in rows:
            fitted = minimize_scalar(lambda u: (f-m*u)**4+(a-u)**4)
            assert fitted.fun == pytest.approx((f-m*a)**4/(1+m**(4/3))**3)
            terms.append(fitted.fun)
        return sum(terms)

    assert curve(1.) == pytest.approx(10.)
    assert curve(1.) < curve(1.1)
    assert fourth(1.) == pytest.approx(34.)
    assert fourth(1.1) < fourth(1.)
    assert (fourth(1.00001)-fourth(.99999))/.00002 == pytest.approx(-72., rel=1e-6)


def test_changing_only_the_join_changes_the_winner():
    rows = [isotropic(np.array([f]), np.array([a]), 1., 1.) for f, a in [(6., 2.), (7., 9.)]]
    a, b = (Curve([r]) for r in rows)
    assert (a(1.), b(1.)) == pytest.approx((8., 2.))
    assert Curve(rows)(1.) < Curve(rows)(1.05)
    assert np.hypot(a(1.), b(1.)) > np.hypot(a(1.05), b(1.05))
    weights = np.array([2., -1.])
    required = (weights @ np.array([4., -2.]))**2 / (2 * (weights @ weights))
    assert required == pytest.approx(10.)
    assert np.hypot(a(1.), b(1.)) < required


def test_noise_common_to_both_pushes_reverses_fourth_power_preference():
    hypotheses = np.array([[3., 1.], [6., 2.]])
    observed = np.array([[3., 6.], [6., -3.]])
    displays = np.array([[3., 1.], [1., -3.]])
    np.testing.assert_array_equal(displays @ displays.T, 10 * np.eye(2))
    np.testing.assert_array_equal(hypotheses @ displays.T, [[10., 0.], [20., 0.]])
    np.testing.assert_array_equal(observed @ displays.T, [[15., -15.], [15., 15.]])
    error = observed[:, None, :] - hypotheses[None, :, :]
    np.testing.assert_array_equal((error**2).sum(axis=2), np.full((2, 2), 25.))
    np.testing.assert_array_equal((error**4).sum(axis=2), [[625., 337.], [337., 625.]])
