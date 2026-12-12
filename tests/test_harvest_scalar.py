"""E12. Fixed checks of the state, noise transport and aperture in T100 and T103."""
import math

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.stats import ncx2, norm


def _fourth(rows):
    residuals = (rows[:, 0] - rows[:, 1])**2 / 2
    return -np.expm1(-residuals/2).sum() / (1-2**(-.5))


def test_fourth_coordinate_splits_the_same_gram_but_ignores_padding():
    rows = np.array([[2., 1.], [1., 2.]])
    turned = np.array([[1., 1.], [-1., 1.]]) @ rows / math.sqrt(2)
    gram = rows.T @ rows
    np.testing.assert_allclose(gram, turned.T @ turned)
    assert _fourth(rows) > _fourth(turned)
    assert _fourth(np.vstack([rows, [0., 0.]])) == _fourth(rows)
    assert _fourth(rows) == pytest.approx(sum(_fourth(block) for block in np.split(rows, 2)))
    # The same singleton rule can be joined with two different finite readouts.
    def change(x):
        b = x.T @ x
        r = (np.trace(b)-2*b[0, 1])/2
        h = -math.expm1(-r/2) / (1-2**(-.5))
        c = _fourth(x)
        return 4*np.linalg.det(b)/(1+np.trace(b))**3 * (c-h)/(1+c)
    assert change(rows[:1]) == 0
    assert change(rows) > 0
    assert (64/9)/20 > (64/9)/(20*(1+change(rows)))


def test_every_repeated_positive_mean_has_a_fixed_positive_conflict_shape():
    z = np.array([.4, 1.8])
    target = np.eye(2) + np.outer(z, z)
    values, vectors = np.linalg.eigh(target)
    pair = (vectors*np.sqrt(values)) @ vectors.T
    assert pair.min() > 0 and np.linalg.det(pair) > 0
    np.testing.assert_allclose(pair.T @ pair, target)
    radius = math.hypot(target[0, 0]-target[1, 1], 2*target[0, 1])/np.trace(target)
    assert radius == pytest.approx(z @ z / (2+z @ z))


def test_residual_bridge_is_a_randomized_action_at_the_same_level():
    c = .4
    critical = norm.isf(.025)**2
    def reject(y):
        return ncx2.sf(critical/(1-c), 1, c*y*y/(1-c))
    assert 0 < reject(0) < reject(2) < 1
    assert quad(lambda y: 2*norm.pdf(y)*reject(y), 0, 10)[0] == pytest.approx(.05)
    # The coarse conditional mean of a uniform rank cannot be uniform.
    def rank(y):
        return quad(lambda z: norm.cdf(math.sqrt(c)*y + math.sqrt(1-c)*z)
                    * norm.pdf(z), -10, 10)[0]
    assert rank(1) == pytest.approx(norm.cdf(math.sqrt(c/(2-c))))
    assert rank(1) < norm.cdf(1)


def test_equal_length_profiles_order_by_pooled_cost_not_a_fixed_odds_power():
    # For one row, averaging the two possible signs gives cosh.
    y = np.array([2., 1.])
    energies = [(y @ np.array([math.sin(t), math.cos(t)]))**2 for t in (.2, .7)]
    def coefficient(length):
        logs = np.log(np.cosh(length*np.sqrt(energies)))
        return (logs[1]-logs[0])/(energies[1]-energies[0])
    assert 0 < coefficient(1) < coefficient(2)


def test_projection_reflection_works_at_the_mean_threshold():
    psi = np.linspace(0, math.pi/2, 1001)
    def loss(angle):
        return np.minimum(np.sin(angle)**2, np.sin(angle-math.pi/3)**2)
    direct = np.where(psi <= math.pi/3, 0, loss(psi))
    assert (direct + loss(-psi) - np.sin(psi)**2).max() < 1e-14
    assert math.acos(.5) == pytest.approx(math.pi/3)


def test_scalar_tail_and_mean_have_different_correlation_thresholds():
    # Evaluate P(X < -u, Y > u) - P(X <= u, Y < -u) directly.
    rho, strength, u = -.45, 3., .2
    sd = math.sqrt(1-rho*rho)
    def event(x, sign):
        return norm.pdf(x)*norm.cdf((sign*rho*x-u)/sd)
    gain = quad(event, -np.inf, -u-strength, args=(1,))[0]
    loss = quad(event, -np.inf, u-strength, args=(-1,))[0]
    assert gain > loss
    # A narrower aperture also breaks the mean. Check the strip proof.
    h = .9
    v = strength/math.sqrt(2*(1-h))
    lower = (norm.pdf(strength+2/strength)/strength**3
             * norm.cdf((h*(strength+1/strength)-1)/math.sqrt(1-h*h)))
    upper = norm.sf(v) + (1-h)*v*norm.pdf(v)/2
    assert lower-upper > 1.7e-5
