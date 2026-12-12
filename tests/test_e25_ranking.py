"""T90. Separate additive rankings from the choice of a conditional test."""
import math

import numpy as np
import pytest
from numpy.polynomial import Polynomial
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.stats import chi2, norm

from met.ours37e import exact_clr_p_arc, isotropic, ours37e

HALF_PI = math.pi/2
X = Polynomial([0, 1])


def _coeff(p):
    return np.pad(p.coef, (0, 5-len(p.coef)))


@pytest.mark.parametrize("s,r,t,h", [(1, 0, 3, 0), (2, -.8, 2, .8), (3, .1, 5, -.4)])
def test_two_instruments_span_all_quartic_numerators_modulo_constants(s, r, t, h):
    a = X**2 - 2*r*s*X + s*s
    b = X**2 - 2*h*t*X + t*t
    basis = np.array([_coeff(f) for f in (a*b, a, X*a, b, X*b)])
    assert np.linalg.matrix_rank(basis) == 5
    # Is a requested numerator physically realizable? A large constant
    # added to each part makes its quadratic matrix positive definite.
    for p in (X*(X-1)**2, (X-2)**2*(X-3)**2, 1-X**4):
        c, u, v, w, z = np.linalg.solve(basis.T, _coeff(p))
        shifted = []
        for q, residual in [(a, w+z*X), (b, u+v*X)]:
            shift = 1.
            while True:
                k = residual + shift*q
                if k.coef[0] > 0 and 4*k.coef[0]*k.coef[2] > k.coef[1]**2:
                    break
                shift *= 2
                assert shift < 1e6
            shifted.append((k, shift))
        ((ka, ca), (kb, cb)) = shifted
        np.testing.assert_allclose(_coeff(ka*b+kb*a+(c-ca-cb)*a*b), _coeff(p), atol=1e-10)


@pytest.mark.parametrize("y", [.1, 1., 4.])
def test_the_two_endpoint_tie_families_leave_only_value_and_slope(y):
    q = (X**2 + 1)*(X**2 + 9)
    double = (X-y)**2
    # The span of the two families contains the three independent
    # multiples of (x-y)^2. These impose three linear constraints.
    ties = np.stack([_coeff(p) for p in (X*double, X**2*double, double, X*double)])
    assert np.linalg.matrix_rank(ties) == 3
    value = np.array([y**k for k in range(5)])
    derivative = np.array([0.] + [k*y**(k-1) for k in range(1, 5)])
    np.testing.assert_allclose(ties @ value, 0, atol=1e-11)
    np.testing.assert_allclose(ties @ derivative, 0, atol=1e-11)
    assert np.linalg.matrix_rank([value, derivative]) == 2
    # A nonzero coefficient on the derivative violates minimality for
    # a translated double root arbitrarily close to y.
    for b in (-.1, .1):
        root = y + math.copysign(.001, b)
        p = (X-root)**2
        slope = (p.deriv()(y)*q(y) - p(y)*q.deriv()(y))/q(y)**2
        assert p(y)/q(y) + b*slope < 0


def _weighted_difference(p, q, start, end, lam=.7):
    """E25's one-instrument integral, evaluated directly from the derivative."""
    def integrand(t):
        return 2*(q*math.cos(2*t)-p*math.sin(2*t))*(1+lam*math.sin(2*t))
    return quad(integrand, start, end, epsabs=1e-12)[0]


def test_single_instrument_additive_scores_preserve_best_fits_and_ties():
    angles = np.linspace(0, HALF_PI, 61)
    curves = [(2., -1.), (-1., 2.), (0., 1.), (0., 0.)]
    for p, q in curves:
        data = p*np.cos(2*angles)+q*np.sin(2*angles)
        weighted = np.array([_weighted_difference(p, q, 0, a) for a in angles])
        assert np.array_equal(np.isclose(data, data.min()), np.isclose(weighted, weighted.min()))
        np.testing.assert_allclose(
            weighted,
            [_weighted_difference(p-1, q+3, 0, t) + _weighted_difference(1, -3, 0, t)
             for t in angles], atol=2e-12)

def test_an_interior_atom_can_be_split_at_the_candidate_without_moving_minima():
    # Add one unit of derivative mass at pi/4. Its contribution is -2p
    # above the midpoint. The chosen fraction at the jump is extra data.
    angles = np.linspace(0, HALF_PI, 101)
    for p, q in [(-1., 1.), (1., -1.), (0., 1.), (0., -1.), (0., 0.)]:
        k = p*np.cos(2*angles) + q*np.sin(2*angles)
        for fraction in (0., .4, 1.):
            step = np.r_[np.zeros(50), fraction, np.ones(50)]
            value = k - 2*p*step
            assert np.array_equal(np.isclose(k, k.min()), np.isclose(value, value.min()))
    assert _weighted_difference(0., 1., 0., HALF_PI) == pytest.approx(0., abs=1e-12)


def test_the_ratio_competitor_preserves_minima_but_fails_additivity():
    # K1=-cos(2t), K2=sin(2t) modulo constants. Endpoint differences
    # remove any re-zeroing. The range is on the whole projective line.
    def endpoint_difference(p, q):
        radius = math.hypot(p, q)
        least = -radius if q < 0 else -abs(p)

        def score(k):
            d = k-least
            return d*(1+d/(2*radius))
        return score(-p) - score(p)

    separate = endpoint_difference(-1., 0.)+endpoint_difference(0., 1.)
    pooled = endpoint_difference(-1., 1.)
    assert separate == pytest.approx(4.)
    assert pooled == pytest.approx(2+math.sqrt(2))


def test_distinct_conditional_decisions_despite_one_instrument_additivity():
    mid = math.pi/4
    c = brentq(lambda d: exact_clr_p_arc(d, 100, mid, HALF_PI, 3)-.05, 1, 8)
    # T89's two residuals put the same candidate on the same LR boundary.
    # Relative to mid their costs are 100 sin^2(d) + b cos^2(d) - h sin(2d).
    scores = []
    for b, h, best in [(c, 10*math.sqrt(c), mid+math.atan(math.sqrt(c)/10)),
                       (100+2*c, 0., 0.)]:
        p, q = h, (b-100)/2
        assert p*(0-math.cos(2*best))+q*(1-math.sin(2*best)) == pytest.approx(c)
        scores.append(_weighted_difference(p, q, best, mid))
    assert scores[0] > 1.1*scores[1]
    assert scores[1] == pytest.approx(c*(1+.7/2))


def test_the_single_instrument_weight_breaks_the_mixed_best_fit():
    # K1+K2 = m(m-1)^2 / ((m^2+1)(m^2+9)) up to harmless constants.
    for m in (0., .1, .99, 1., 1.01, 3., 1000.):
        k1 = .25/(m*m+1)
        k2 = (m-2.25)/(m*m+9)
        assert k1+k2 == pytest.approx(m*(m-1)**2/((m*m+1)*(m*m+9)))
    # At m=1 the raw derivatives are -1/8 and +1/8.
    slope = sum(sign*(1+.7*math.sin(2*math.atan(1/s)))/8 for s, sign in [(1,-1), (3,1)])
    assert slope == pytest.approx(-.035)


def test_boundary_reversal_in_the_ideal_tail_and_the_interval_report():
    # An independent upper bound at the cheaper mass and lower bound
    # at the dearer one use only Gaussian and chi-square probabilities.
    low, high = .0001, .3801
    row = isotropic((1.8, 0., 0.), (10., 0., 0.), 1., 1.)
    report = ours37e([row])
    rise = [(1.8-10*m)**2/(1+m*m) for m in (low, high)]
    assert 3.236 < rise[0] < rise[1] < 3.5
    assert norm.sf(math.sqrt(3.236*(1+(3.236-16)/100)))+chi2.sf(16, 3) < .048
    assert 2*norm.sf(math.sqrt(3.5)) > .06
    for m, d, tail, keep in zip((low, high), rise, (.03744684, .06405169), (False, True)):
        assert report["evidence"].k_at_mass(m)-report["k_min"] == pytest.approx(d)
        assert report["p_at"](m) == pytest.approx(tail, abs=1e-7)
        assert any(lo <= m <= hi for lo, hi in report["intervals"]) == keep
