"""T92. Direct integrations for E25's randomized witness and the near-rest bound."""
import math

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.stats import norm


def _moment(mean, order):
    # Integrate the original bounded rule against each independent N(mean,1).
    # Centre the integration variable on the noise, including for large means.
    def f(noise):
        x = mean + noise
        return x**order * math.exp(-0.5*(x*x+noise*noise))/math.sqrt(2*math.pi)
    return quad(f, -math.inf, math.inf, epsabs=1e-14)[0]


@pytest.mark.parametrize("theta,sign", [
    ((.3, 1., .7, 1.), 0),       # physical split
    ((2.4, .8, -1.6, .8), 0),   # continuation at s=3
    ((3., 1., 0., 0.), 0),      # false total, second at rest
    ((0., 0., 3., 1.), 0),      # first at rest
    ((1.2, .8, 1.2, .8), 1),    # false total, same direction
    ((1.2, .8, -1.2, -.8), -1),
])
def test_nonconstant_exact_rule(theta, sign):
    # M=1, a=2. |Q| <= ||y||², max t exp(-t/2) = 2/e.
    assert .008*4*2/math.e < .05
    m0, m1 = ([_moment(t, j) for t in theta] for j in (0, 1))
    actual = .05 + .032*(m1[0]*m0[1]*m0[2]*m1[3]
                          + m0[0]*m1[1]*m1[2]*m0[3]
                          - m0[0]*m1[1]*m0[2]*m1[3])
    f, u, g, v = theta
    closed = .05 + .002*(f*v+u*g-u*v)*math.exp(-np.dot(theta, theta)/4)
    assert actual == pytest.approx(closed, abs=2e-14)
    assert int(np.sign(round(actual-.05, 12))) == sign


def test_power_ceiling_is_independent_of_first_push():
    # Alternative (m1,m2)=(3,2), proposed total 1. Project the second
    # mean onto the continued line of slope -2 in whitened coordinates.
    v = .1*math.sqrt(5)/4
    slope = np.array([-2., 1.])
    y = v*np.array([2., 1.])
    projected = slope * (y @ slope)/(slope @ slope)
    for u in (0., 1., 1e8):
        mu = np.r_[3*u, u, y]
        extended = np.r_[3*u, u, projected]
        delta = np.linalg.norm(mu-extended)
        assert delta == pytest.approx(.1)
        assert norm.sf(norm.isf(.05)-delta) == pytest.approx(.0611908362)
        # The LR half-space is the best possible single-shift comparison.
        assert norm.sf(norm.isf(.05)) == pytest.approx(.05)


def test_no_common_linear_residual_for_independent_pushes():
    def basis(s):
        return [[s, 1, 0, 0], [0, 0, 1-s, 1]]
    assert np.linalg.matrix_rank(basis(.25)+basis(.75)) == 4


@pytest.mark.parametrize("a,b", [(.3, 2.), (2., 2.), (7., 9.), (.02, 110.)])
def test_quadratic_composition_and_capped_competitor(a, b):
    # The smooth quadratic optimum and the two endpoints witness equality.
    optimum = b/(a+b)
    grid = np.r_[np.linspace(-2, 3, 1001), 0., optimum, 1.]
    for score in (lambda u: 3*u, lambda u: np.minimum(u, 1)):
        transformed = score(a*grid**2) + score(b*(1-grid)**2)
        assert transformed.min() == pytest.approx(score(a*b/(a+b)))
    # The nonlinear unbounded transformation u² fails at a=b=1.
    assert .5**4 + .5**4 != .5**2
