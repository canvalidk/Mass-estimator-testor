"""T105. Full records, later fits, and allocation of measurement errors.

All simulation calls use fixed seeds. The decision bounds are deterministic.
"""
import math

import numpy as np
import pytest
from scipy.stats import chi2, norm

from met.evidence import Curve
from met.full import Reading, isotropic
from met.ours37e import p_value


def _allocation(tight):
    # Same observed vectors in the same order. One 1.5^2 equals nine 0.5^2.
    e = np.array([1., 0., 0.])
    sigmas = [1.] + [50.]*10 if tight == 1 else [50.] + [1.]*9 + [50.]
    return [isotropic(3*a*e, a*e, s, 1.)
            for a, s in zip([1.5] + [.5]*9 + [20.], sigmas)]


def test_same_vectors_and_group_grams_different_counts_reverse_the_decision():
    first, second = _allocation(1), _allocation(9)
    for a, b in zip(first, second):
        np.testing.assert_array_equal(a.force, b.force)
        np.testing.assert_array_equal(a.acceleration, b.acceleration)
    for rows, expected in [(first, [3, 30]), (second, [27, 6])]:
        for s, total, count in zip([1., 50.], [2.25, 402.25], expected):
            part = [r for r in rows if r.cov[0, 0] == s*s]
            z = np.array([[r.force[0]/s, r.acceleration[0]] for r in part])
            np.testing.assert_allclose(z.T @ z, total*np.outer([3/s, 1], [3/s, 1]))
            assert Curve(part).count == count
        assert Curve(rows).count == 33
        assert Curve(rows)(3.) < 1e-24
        assert Curve(rows)(.1) == pytest.approx(20.0883121022)
    np.testing.assert_allclose(Curve(first)([0., .1, 3., 10., np.inf]),
                               Curve(second)([0., .1, 3., 10., np.inf]), atol=1e-12)
    # The analytic inequalities in T105 apply to the ideal, continuous refit.
    h = (3-.1)**2 / (10*1.01)
    d1, d2 = 2.25*2.9**2/1.01, 402.25*2.9**2/2500.01
    t1, t2 = 22.5-d1, 402.25*(1+9/2500)-d2
    assert t2 > 400
    assert (30-t1)*h-d2 > d1+d2 > 20
    assert chi2.sf(100, 30) + chi2.sf(15, 4) < .00471
    assert .5*chi2.sf(30, 27) > .157
    # The existing tester uses numerical conditional refits on mixed instruments.
    a, b = [p_value(rows, .1, grid=121, draws=999, seed=1212) for rows in (first, second)]
    assert a < .05 < b


@pytest.mark.parametrize("shapes", [
    [(1., 0.)], [(1., 0.), (2., 0.)], [(.5, 0.), (1., 0.), (2., 0.), (5., 0.)],
    [(1., -.5), (1., .3), (1., .8)], [(1., -.5), (2., 0.), (3., .6)],
])
def test_conditional_gain_moments_recover_each_count_and_gram(shapes):
    s, rho = np.asarray(shapes).T
    metric = np.array([[[r*r, corr*r], [corr*r, 1.]] for r, corr in shapes])
    white = np.linalg.inv(np.linalg.cholesky(metric))

    def unit(m):
        v = white @ np.array([m, 1.])
        return v / np.linalg.norm(v, axis=1)[:, None]
    counts = 3*np.arange(1, len(s)+1)
    rng = np.random.default_rng(105)
    grams = []
    for n in counts:
        z = rng.normal(size=(n, 2))
        grams.append(z.T @ z)
    grams = np.array(grams)
    trial = np.geomspace(.05, 14., 50)[:, None]
    estimates = []
    charts = []
    for m in (.13, 1.2, 8.):
        u = unit(m)
        tau = np.einsum("ij,ijk,ik->i", u, grams, u)
        h = np.array([1-np.sum(unit(v)*u, axis=1)**2 for v in trial[:, 0]])
        h_formula = (s**2*(1-rho**2)*(trial-m)**2
                     / ((trial**2-2*rho*s*trial+s**2)*(m*m-2*rho*s*m+s**2)))
        np.testing.assert_allclose(h, h_formula, atol=2e-15)
        mean = h @ (counts-tau)
        var = (2*h**2) @ counts + (4*h*(1-h)) @ tau
        # Solve for a=n-tau, then var-2*h^2*a=(4*h-2*h^2)*tau.
        a = np.linalg.lstsq(h, mean, rcond=None)[0]
        t = np.linalg.lstsq(4*h-2*h**2, var-2*h**2 @ a, rcond=None)[0]
        np.testing.assert_allclose(a+t, counts, atol=1e-9)
        estimates.append(t)
        charts.append(np.column_stack([u[:, 0]**2, 2*u[:, 0]*u[:, 1], u[:, 1]**2]))
    for j in range(len(s)):
        vals = np.linalg.solve(np.array(charts)[:, j], np.array(estimates)[:, j])
        np.testing.assert_allclose(vals, grams[j][[0, 0, 1], [0, 1, 1]], atol=1e-9)


@pytest.mark.parametrize("rank", [1, 3])
@pytest.mark.parametrize("a,b", [(0., .6), (.6, math.pi/2), (0., math.pi/2)])
def test_one_later_block_separates_two_unequal_contrasts(rank, a, b):
    # The reference rows have arbitrary nonseparable positive covariance.
    rng = np.random.default_rng(105+rank)
    r = rng.normal(size=(2*rank, 2*rank))
    cov = np.eye(2*rank) + r @ r.T/(2*rank)
    e = np.eye(rank)[0]

    def row(z):
        return Reading(z[:rank], z[rank:], cov)

    def unit(t):
        return np.array([math.sin(t), math.cos(t)])

    def exact(t):
        return row(np.kron(unit(t), e))

    def gap(rows):
        v = Curve(rows, scale=1.).at_angle([a, b])
        return v[0]-v[1]

    # Two different raw contrasts, both strictly positive.
    y = [exact(b)]
    z = y*3
    mid = (gap(y)+gap(z))/2
    tilt = [row(np.kron(unit(a), e)*math.sqrt(-mid/gap([exact(a)])))]
    shape = -np.outer(unit(a), unit(b))
    perturb = np.kron((shape+shape.T)/2, np.outer(e, e))
    cols = np.linalg.cholesky(50*(2*cov + perturb))
    later = tilt + [row(v) for v in cols.T]
    assert gap(later) == pytest.approx(-mid)
    t = np.linspace(a, b, 401)
    for old, winner in [(y, 0), (z, len(t)-1)]:
        k = Curve(old+later, scale=1.)
        assert np.argmin(k.at_angle(t)) == winner
        assert k.least(a, b)[1] == pytest.approx(t[winner])
    # The two ends can also be made exactly co-best, using the appropriate tilt.
    twice = 2*y
    vals = Curve(twice+later, scale=1.).at_angle(t)
    assert vals[0] == pytest.approx(vals[-1])
    assert np.min(vals[1:-1]) > vals[0]


def _row(force, acceleration):
    return isotropic([force, 0., 0.], [acceleration, 0., 0.], 1., 1.)


def _discount(rows, masses, design_weight=False):
    k = Curve(rows)
    floor = k.least()[0]
    value = (k(masses)-floor)/(1+floor/k.count)
    if design_weight:
        value *= 1+np.sin(2*np.arctan(masses))/k.count
    return value


def test_pairwise_indifference_does_not_imply_numerical_neutrality():
    y, h = [_row(2., 1.)], [_row(1., 1.)]

    def gap(rows):
        x, z = _discount(rows, [.5, 2.])
        return x-z

    assert gap(h) == pytest.approx(0.)
    assert gap(y) == pytest.approx(1.8)
    assert gap(y+h) == pytest.approx(1.8/(1+(7-math.sqrt(45))/12))
    assert Curve(y+h)(.5)-Curve(y+h)(2.) == pytest.approx(1.8)


def test_discounting_before_adding_scores_can_move_the_best_mass():
    # The second row of Y contributes exactly 6 at every mass.
    y = [_row(2., 1.), isotropic([math.sqrt(6), 0., 0.], [0., math.sqrt(6), 0.], 1., 1.)]
    z = [_row(1., 2.)]
    m = (math.sqrt(17)-1)/4
    assert Curve(y).least()[0] == pytest.approx(6.)
    assert Curve(y+z).mass_at(Curve(y+z).least()[1]) == pytest.approx(1.)
    raw = _discount(y+z, [1., m])
    separate = _discount(y, [1., m]) + _discount(z, [1., m])
    assert raw[0] < raw[1] and separate[0] > separate[1]
    t = np.linspace(0., math.pi/2, 1001)
    grid = np.tan(t)
    scores = _discount(y, grid) + _discount(z, grid)
    np.testing.assert_allclose(scores, (3-6*grid+4.5*grid**2)/(1+grid**2), atol=1e-13)
    assert separate[1] <= min(scores)


def test_a_design_weight_can_reverse_a_comparison_after_an_indifferent_row():
    # H is informative and exactly indifferent between masses 1 and 3 for this rule.
    r = math.sqrt(.18)
    h = [_row((1+3*r)/(1+r), 1.)]
    y = [_row(8., 5.)]

    def gap(rows):
        x, z = _discount(rows, [1., 3.], True)
        return x-z

    assert gap(h) == pytest.approx(0., abs=1e-13)
    assert gap(y) == pytest.approx(.12)
    assert gap(y+h) < -.13


def test_removing_a_restriction_can_split_two_best_candidates():
    mid, width = math.pi/6, math.pi/12
    rows = [_row(math.cos(mid), -math.sin(mid))]
    ends = [mid-width, mid+width]
    k = Curve(rows)
    np.testing.assert_allclose(k.at_angle(ends), k.least(*ends)[0])
    left, right = _discount(rows, np.tan(ends), True)
    assert 0 < left < right


def test_a_count_and_leftover_discount_can_reverse_a_conditional_decision():
    u, v = 10*np.eye(3)[0], math.sqrt(109)*np.eye(3)[1]
    row = isotropic((u+v)/math.sqrt(2), (u-v)/math.sqrt(2), 1., 1.)
    assert _discount([row], 1.) == pytest.approx(4.5/(1+104.5/3))
    # On B<=16, |Z|>=1 the first coordinate alone gives gain >= 1.
    assert 1/(1+16/3) > _discount([row], 1.)
    assert chi2.sf(16, 3) + 2*norm.sf(math.sqrt(4.5*(1+(4.5-16)/100))) < .048
    assert 2*norm.sf(1)-chi2.sf(16, 3) > .316
    assert p_value([row], 1.) == pytest.approx(.03569721, abs=2e-7)
