"""T82(49–50): coverage ingredients, continuous padding and sharp local width."""
import math
from fractions import Fraction

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.optimize import minimize_scalar
from scipy.special import betainc
from scipy.stats import beta, norm, t

from explore.e20_fading_ordered_angle import FadingAngularState, fading_angular_set


def test_raw_row_grouping_permutations_and_exact_zeros():
    blocks = [[(3, 4), (0, 0)], [(Fraction(1, 3), -2)], [(8, -1), (0, 0)]]
    a, b, c = [FadingAngularState.from_rows(rows) for rows in blocks]
    all_rows = sum(blocks, [])
    assert (a+b)+c == a+(c+b) == FadingAngularState.from_rows(reversed(all_rows))
    assert a+b+c == FadingAngularState.from_rows([(-f, -v) for f, v in all_rows if f or v])
    assert fading_angular_set(a+b+c) == fading_angular_set(all_rows)


def test_two_finite_sigma_examples_and_fading_from_arbitrary_directions():
    rows = [(11, 10), (10, 9), (12, 8)]
    old = fading_angular_set(rows)
    np.testing.assert_allclose(old.intervals, [[.78254011, 1.99818600]], atol=1e-7)
    np.testing.assert_allclose(fading_angular_set([(10, 10)]*3).intervals,
                               [[.85138459, 1.17455732]], atol=1e-7)
    for padding in ([(0, 0)], [(1e-5, -2e-5)], [(3e-7, 4e-7), (1e-6, -1e-6)]):
        new = fading_angular_set(rows+padding)
        np.testing.assert_allclose(new.intervals, old.intervals, rtol=3e-8)
        assert new.intervals[0][0] < 1.75 < new.intervals[0][1]
        assert new.cost_upper-new.cost_lower < 1e-7
    assert fading_angular_set(rows+[(.5, .5)]).intervals[0][1] < 1.75


def test_singular_and_opposed_relative_costs():
    for sample in ([], [(0, 0)]*3, [(5, 6), (0, 0)], [(1e-8, -1e-8), (5, 6)]):
        assert fading_angular_set(sample).intervals == ((0., math.inf),)
    assert fading_angular_set([(4, 0), (0, 4)]).intervals == ((0., math.inf),)
    opposed = fading_angular_set([(10, -3), (10, -3.1)]).intervals
    assert opposed[0][1] < .249 < .305 < .363 < opposed[1][0]
    aligned = fading_angular_set([(10, -3)]*2).intervals
    assert 1.71 < aligned[0][0] < 1.72 and aligned[0][1] == math.inf
    for eps in (1e-3, 1e-5):
        near = fading_angular_set([(10, -3), (10, -3+eps)]).intervals
        assert len(near) == 1 and abs(near[0][0]-aligned[0][0]) < 5*eps


@pytest.mark.parametrize("rows", [
    [(11, 10), (10, 9), (12, 8)], [(10, -3), (10, -3.1)],
    [(10, -3)]*2, [(2, 3), (4, 2), (-.1, .6)], [(-3, 7), (-7, -1), (10, -4)],
])
def test_certified_cost_bracket_against_direct_rowwise_optimization(rows):
    data = np.array(rows, dtype=float)
    result = fading_angular_set(rows, tolerance=2e-8)
    eig = np.linalg.eigvalsh(data.T@data)
    fa = np.prod(data, axis=1).sum()
    endpoints = (data**2).sum(axis=0)
    kmin = eig[0] if fa > 0 else min(endpoints)
    kmax = eig[-1] if fa < 0 else max(endpoints)
    probs = np.minimum(1., np.sum(data**2, axis=1))
    p0, p1 = 1., 0.
    for p in probs:
        p0, p1 = (1-p)*p0, (1-p)*p1+p*p0
    floor = kmin+norm.isf(.025)**2/(1-p0-p1)
    df = max(2., probs.sum())-1
    good = t.isf(.025, df)**2/df
    bad = t.isf(.00625, df)**2/df
    small = norm.ppf((1+.0125)/2)**2

    def objective(at):
        angles = np.atleast_1d(at)
        u = data[:, :1]*np.sin(angles)+data[:, 1:]*np.cos(angles)
        v = data[:, :1]*np.cos(angles)-data[:, 1:]*np.sin(angles)
        h, k, s = (u**2).sum(axis=0), (v**2).sum(axis=0), (u*v).sum(axis=0)
        across = v-u*np.divide(s, h, out=np.zeros_like(h), where=h>0)
        lower_scale = (u**2*across**2).sum(axis=0)
        det = max(0., np.linalg.det(data.T@data))
        first = np.minimum(k, 2*h-k)-np.maximum(0., s**2-good*det)
        second = np.minimum(k, 2*k-h)-np.maximum.reduce(
            [np.zeros_like(k), s**2-bad*det, small*lower_scale-s**2])
        return np.maximum(first, np.minimum(second, 720*h-k))

    grid = np.linspace(0, math.pi/2, 1201)
    values = objective(grid)
    peaks = [values[0], values[-1]]
    for i in np.flatnonzero((values[1:-1] >= values[2:]) & (values[1:-1] > values[:-2]))+1:
        opt = minimize_scalar(lambda th: -objective(th)[0], bounds=(grid[i-1], grid[i+1]),
                              method="bounded", options={"xatol": 1e-15})
        peaks.append(-opt.fun)
    independent = min(kmax, max(floor, max(peaks)))
    assert float(result.cost_lower)-3e-5 < independent < float(result.cost_upper)+3e-5
    assert result.cost_upper-result.cost_lower <= Fraction(2e-8)


@pytest.mark.parametrize("dimension", [2, 3, 7])
def test_disk_ratio_with_translated_spherical_law(dimension):
    # Independent integration over ||X||² and the cosine from X to the true push.
    def probability(limit, mean):
        center = mean/(1+limit)
        radius2 = limit/(1+limit)*(1-mean**2/(1+limit))
        if radius2 <= 0:
            return 0.
        if not mean:
            return beta.cdf(limit/(1+limit), dimension/2, dimension/2)
        left = max(0., center-math.sqrt(radius2))**2
        right = min(1., center+math.sqrt(radius2))**2
        def integrand(x):
            angle_cut = (limit-(1+limit)*x-mean**2)/(2*mean*math.sqrt(x))
            return (betainc((dimension-1)/2, (dimension-1)/2, np.clip((1+angle_cut)/2, 0, 1))
                    *beta.pdf(x, dimension/2, dimension/2))
        return quad(integrand, left, right, epsabs=1e-11)[0]
    threshold = .025/9
    for mean in (0., .48, .97, 1.01, 1.2):
        small, bad = probability(threshold, mean), probability(1., mean)
        assert small <= .025*bad+1e-11
    assert 0 < probability(threshold, .48)


@pytest.mark.parametrize("dimension", [2, 4, 7])
def test_dimension_independent_low_tail_bound(dimension):
    rng = np.random.default_rng(671+dimension)
    draws = rng.standard_normal((100000, dimension))
    for vector in (np.arange(dimension)+1, np.ones(dimension), np.eye(dimension)[0]):
        e = vector/np.linalg.norm(vector)
        z = draws@e
        perp = draws-z[:, None]*e
        weighted = ((perp*e)**2).sum(axis=1)
        size = .1
        rate = np.mean(z*z < norm.ppf((1+size)/2)**2*weighted)
        assert rate < size+1e-3
        assert weighted.mean() == pytest.approx(1-np.sum(e**4), abs=.012)


@pytest.mark.parametrize("displacement", [-7., -1., 0., 6.])
def test_boundary_local_formula_and_force_acceleration_swap(displacement):
    size = 3000.
    q = np.ones(3)/math.sqrt(3)
    noise = displacement*q+np.array([1., -1., 0.])
    rows = list(zip(noise, size*q))
    low, high = fading_angular_set(rows).intervals[0]
    half = max(math.sqrt(norm.isf(.025)**2+min(0., displacement)**2), t.isf(.025, 2))
    assert size*math.atan(low) == pytest.approx(max(0., displacement-half), abs=5e-4)
    assert size*math.atan(high) == pytest.approx(displacement+half, abs=5e-4)
    inv_low, inv_high = fading_angular_set([(a, f) for f, a in rows]).intervals[0]
    assert inv_low == pytest.approx(1/high)
    assert inv_high == pytest.approx(1/low if low else math.inf)


def test_interior_sharp_width_and_mixed_strength_contraction():
    theta = .57
    u = np.array([math.sin(theta), math.cos(theta)])
    v = np.array([u[1], -u[0]])
    q = np.array([1., 2., -1.])
    noise = np.array([1., 0., 1.])
    level = 5000.
    low, high = fading_angular_set(level*q[:, None]*u + noise[:, None]*v).intervals[0]
    scale = level*np.linalg.norm(q)
    assert scale*(math.atan(high)-theta) == pytest.approx(t.isf(.025, 2), abs=.0001)
    assert scale*(theta-math.atan(low)) == pytest.approx(t.isf(.025, 2), abs=.0001)
    for strength, max_width in ((100, .14), (1000, .014)):
        (low, high), = fading_angular_set([(strength, strength), (.3, .3)]).intervals
        assert low < 1 < high and high-low < max_width


def test_different_predeclared_tail_allocations_still_disagree():
    rows = [(12, 7), (8, 7), (9, 7)]
    # Both rules have all the proved continuity, coverage and strong limits.
    tight, = fading_angular_set(rows, lower_tail_share=.1).intervals
    assert .77 < tight[0] < tight[1] < 3
    assert fading_angular_set(rows, lower_tail_share=.9).intervals == ((0., math.inf),)
    # The very same mass reverses its verdict on these opposed records.
    opposed = [(8, -2), (2, -7), (1, -1)]
    assert fading_angular_set(opposed, lower_tail_share=.1).intervals[0][1] > .77
    left, right = fading_angular_set(opposed, lower_tail_share=.9).intervals
    assert left[1] < .77 < right[0]
