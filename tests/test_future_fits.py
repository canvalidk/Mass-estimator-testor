"""T110. All additional data are ordinary independent Reading instances."""
from fractions import Fraction as Fr
from math import sqrt

import numpy as np
import pytest
from scipy.stats import chi2

from met.evidence import Curve
from met.full import Reading
from met.full_record_power import p_value
from met.future_fits import comparison_rows, region_error


P, Q = (1., .5), (3., 1.)


def old_records():
    u = np.array([6., 0., 0.])
    residuals = (np.array([5., sqrt(164), 0.])/3, np.array([-2., 0., 0.]))
    return tuple(Reading((u+v)/sqrt(2), (u-v)/sqrt(2), np.eye(6)) for v in residuals)


def test_opposite_decisions_at_the_same_fitted_projection():
    for row, best, low, rise, tails in zip(old_records(), (3., .5), (16., 0.), (5., 4.),
                                           ((.02953945, .07238997), (.05168223, .04976684))):
        c = Curve([row])
        np.testing.assert_allclose((row.force+row.acceleration)/sqrt(2), [6, 0, 0], atol=1e-14)
        value, angle = c.least()
        assert c.mass_at(angle) == pytest.approx(best)
        assert value == pytest.approx(low)
        assert c(1.)-value == pytest.approx(rise)
        for lam in [0, 1]:
            p = p_value(row.force, row.acceleration, 1., saturation=lam, perturbation=0.)
            assert p == pytest.approx(tails[lam], abs=1e-8)
            assert (p > .05) == (lam == (best == 3.))


@pytest.mark.parametrize("d,left", [(5., 16.), (4., 0.)])
@pytest.mark.parametrize("lam", [0, 1])
def test_tail_brackets_without_quadrature(d, left, lam):
    # T110 at 1 only. For b=||V||^2 <= 36 both directions of the
    # unconstrained leading axis fit the physical arc (choose the sign
    # of U.V). Solve for the required rise at each radial cell edge.
    w = d/(1+lam*left**2/(9*(37+d+left)))
    b = np.linspace(w, 36., 65537)
    threshold = b-2*(b-w)/(1+np.sqrt(1+4*lam*w*(b-w)/(9*(37+b))))
    # The threshold is nondecreasing. For fixed positive threshold
    # the angular tail is nondecreasing in b, since |cos| is uniform.
    def tail(gain, radius_sq):
        return np.maximum(0., 1-np.sqrt(gain*(36-radius_sq+gain)/(36*radius_sq)))
    weights = -np.diff(chi2.sf(b, 3))
    lo = np.sum(weights*tail(threshold[1:], b[:-1]))
    hi = np.sum(weights*tail(threshold[:-1], b[1:]))+chi2.sf(36, 3)
    row = old_records()[int(left == 0.)]
    actual = p_value(row.force, row.acceleration, 1., saturation=lam, perturbation=0.)
    assert lo <= actual <= hi
    assert hi-lo < .0001
    assert hi < .05 or lo > .05


def test_single_fresh_row_distinguishes_even_equal_old_winners():
    e = np.array([1., 0., 0.])
    future = Reading(3*e, 3*e, np.eye(6))
    winners = []
    for size in [1., 2.]:
        old = Reading(2*size*e, size*e, np.eye(6))
        assert Curve([old])(2.) == pytest.approx(0.)
        pooled = Curve([old, future])
        winners.append(pooled.mass_at(pooled.least()[1]))
    assert 1 < winners[0] < winners[1] < 2


def cost(rows, x, y, c):
    return sum(Curve([row])(t) for row, t in zip(rows, [x, y, x+c, y+c, x+y, c]))


@pytest.mark.parametrize("p,q", [(P, Q), ((2., 1.), (.3, 4.)), ((0., 2.), (2., 0.))])
@pytest.mark.parametrize("bias", [-.5, 0., .25])
def test_actual_six_readings_and_partial_fractions(p, q, bias):
    r = 4.
    rows = comparison_rows(p, q, r, bias)
    for row in rows:
        assert row.force.shape == row.acceleration.shape == (3,)
        np.testing.assert_array_equal(row.cov, np.eye(6))
    baseline = cost(rows, *p, 1.)
    for i, x in enumerate([p[0], q[0]]):
        for k, y in enumerate([p[1], q[1]]):
            delta = cost(rows, x, y, 1.)-baseline
            assert delta == pytest.approx(r*(i != k)+bias*i, abs=1e-10)
    # One off-grid check independent of the four grid equalities.
    # For fixed c=1 take two scales and eliminate all terms linear in R.
    large = comparison_rows(p, q, 2*r, 2*bias)
    x, y = .7, 3.1
    def well(t, a, b):
        return ((t-a)*(t-b))**2/((1+a*a)*(1+b*b)*(1+t*t)*(1+(t+1)**2))
    expected = well(x, p[0], q[0])+well(y, p[1], q[1])
    delta1 = cost(rows, x, y, 1.)-baseline
    delta2 = cost(large, x, y, 1.)-cost(large, *p, 1.)
    assert (delta2-2*delta1)/(14*r**4) == pytest.approx(expected, abs=1.e-12)


def test_global_finite_certificate():
    # The analytic proof minimizes over the unknown c as well.
    e0 = region_error(P, Q, 500, .25)
    e1 = region_error(P, Q, 500, .25, (57., 40.))
    assert 0 < e0 < e1 < .165 < .25 < 1-.25
    # Check the actual corner costs too. At this scale direct subtraction
    # loses digits, so leave the proof of strict separation to the bound.
    rows = comparison_rows(P, Q, 500, .25)
    diff = cost(rows, *Q, 1.)-cost(rows, *P, 1.)
    assert diff == pytest.approx(.25, abs=.001)
    assert region_error(P, Q, 1000, .25, (57., 40.)) < e1/3


def test_rational_certificate_independent_of_the_float_solver():
    # z(1),z(3),z(1/2) and all four joined values are rational.
    def z(t):
        return ((1-t*t)/(1+t*t), 2*t/(1+t*t))
    def sub(a, b):
        return tuple(x-y for x, y in zip(a, b))
    def dot(a, b):
        return sum(x*y for x, y in zip(a, b))
    def along(a, diff):
        return tuple(x*diff/dot(a, a) for x in a)
    x, y = (Fr(1), Fr(3)), (Fr(1, 2), Fr(1))
    p, b, c, q = [z(s+t) for s in x for t in y]
    cross = sub(sub(p, b), sub(c, q))
    j = along(cross, -2)
    dx, dy = [sub(z(v), z(u)) for u, v in (x, y)]
    vx = along(dx, 1+dot(j, sub(p, c)))
    vy = along(dy, 1+dot(j, sub(p, b)))
    w = along(dx, Fr(1, 4))
    assert dot(dx, dx)/48 == Fr(1, 60) and dot(dy, dy)/48 == Fr(1, 120)
    for v, bound in zip((j, vx, vy, w), (11, 6, 3, 1)):
        assert dot(v, v) < bound**2
    # Check both quartic identities, including the loaded coefficients.
    for (u, v), a, b, limit in [
            (x, (Fr(-22, 100), Fr(4, 100)), (Fr(905, 1000), Fr(-29, 100)), 1),
            (y, (Fr(4, 100), Fr(22, 100)), (Fr(79, 100), Fr(-122, 100)), 2)]:
        assert dot(b, b) < limit**2
        def remainder(t):
            well = ((t-u)*(t-v))**2/((1+u*u)*(1+v*v)*(1+t*t)*(1+(t+1)**2))
            return well-dot(a, z(t))-dot(b, z(t+1))
        assert len({remainder(Fr(t)) for t in range(5)}) == 1
    upper = Fr(60*17059**2+120*14040**2, 4*500**4)+Fr(9, 500**2)
    assert upper < Fr(165, 1000)


@pytest.mark.parametrize("p,q,r", [(P, P, 3), (P, (3., .5), 5), (P, Q, 0),
                                    ((-1., .5), Q, 2), ((np.inf, 1.), P, 3)])
def test_invalid_finite_comparison(p, q, r):
    with pytest.raises(ValueError):
        comparison_rows(p, q, r)
