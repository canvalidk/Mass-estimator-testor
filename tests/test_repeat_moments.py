"""T97. Full vector count collision and the five-sum check."""
import math

import numpy as np
import pytest
from scipy.stats import chi2, f

from met.repeat_moments import RepeatMoments, _known_cut, repeat_cut
from tools.what_is_carried import matched_b_block


def _expected(p, v):
    # Differentiate the Laplace transform. Compare to independent
    # noncentral chi-square integration in tools/what_is_carried.py.
    l = (1+v)**-3 * math.exp(-p/(2*(1+v)))
    dl = -6*v/(1+v) - p/(1+v)**2
    ddl = 12*v*v/(1+v)**2 + 4*v*p/(1+v)**3
    return 3*(1-l*(1-dl/2+(ddl+dl*dl)/8))


def test_contiguity_example_has_equal_means_and_distinct_repeat_scales():
    b, target, _ = matched_b_block()
    for pushes, v, quartic in [([96, 0, 0, 0], 1., 60.), (b, 4/3, 80.)]:
        m = len(pushes)*3
        assert (sum(pushes) + m*v, m*v) == pytest.approx((108., 12.))
        assert sum(_expected(p, v) for p in pushes) == pytest.approx(target, abs=1e-10)
        assert 15*len(pushes)*v*v == pytest.approx(quartic)
    assert chi2.cdf(.75*chi2.isf(.05, 1), 1) == pytest.approx(.91037489)


def test_density_component_uses_four_independent_coordinates():
    x = np.array([1., 2., 1., 0.])
    def summary(t):
        a, b, d, v = t
        g = RepeatMoments.from_whitened([[a,0,0],[b,0,0],[0,0,0]],
                                        [[v,0,0],[0,0,0],[d,0,0]])
        return np.array((*g.gram, g.count))
    step = 1e-5
    jac = np.array([(summary(x+h)-summary(x-h))/(2*step) for h in step*np.eye(4)])
    assert abs(np.linalg.det(jac)) > .1


def test_vector_rotation_addition_and_zero_padding():
    x = np.array([[1., 2., 3.], [0., 4., -2.], [3., 1., 0.]])
    y = np.array([[6., 1., -1.], [-5., 3., 1.], [2., 1., 1.]])
    z = RepeatMoments.from_whitened(x, y)
    a = RepeatMoments.from_whitened(x[:1], y[:1])
    b = RepeatMoments.from_whitened(x[1:], y[1:])
    empty = RepeatMoments.from_whitened([[0., 0., 0.]], [[0., 0., 0.]])
    assert z+empty == z
    assert (a+b).gram == z.gram
    assert (a+b).quartic == z.quartic
    assert (a+b).count == pytest.approx(z.count)
    rot = np.array([[.8, .6, 0.], [-.6, .8, 0.], [0., 0., 1.]])
    rotated = RepeatMoments.from_whitened(x@rot, y@rot)
    swapped = RepeatMoments.from_whitened(y, x)
    for t in np.linspace(0., math.pi/2, 13):
        p, q = math.cos(t), -math.sin(t)
        energies = np.sum((p*x+q*y)**2, axis=1)
        expected = (sum(energies), energies@energies)
        for got in [z.at_normal(p, q), rotated.at_normal(p, q), swapped.at_normal(q, p)]:
            assert got == pytest.approx(expected)
    assert repeat_cut(rotated).cost == pytest.approx(repeat_cut(z).cost)


@pytest.mark.parametrize("r,rows", [(1, 1), (1, 8), (3, 2), (3, 13)])
def test_variance_from_unsimplified_dirichlet_moments(r, rows):
    m = r*rows
    def rising(a, k):
        return math.prod(a/2+i for i in range(k))
    mean = rows*rising(r, 2)/rising(m, 2)
    second = (rows*rising(r, 4)+rows*(rows-1)*rising(r, 2)**2)/rising(m, 4)
    assert mean == pytest.approx((r+2)/(m+2))
    assert second-mean**2 == pytest.approx(8*(r+2)*(m-r)/((m+2)**2*(m+4)*(m+6)))


@pytest.mark.parametrize("x", [.05, 1., 8., 100., math.inf])
def test_dimension_envelopes_are_nested(x):
    ms = [2, 3, 4, 7, 12, 30, 100, 1000, 10000]
    cuts = [_known_cut(m, x, 10., 1e9, 0., .05-.025*m**(-.25)) for m in ms]
    assert np.all(np.diff(cuts) <= 0.)
    if math.isinf(x):
        assert cuts[1] == pytest.approx(10*(1+f.isf(.05-.025*3**(-.25), 1, 2)/2))


@pytest.mark.parametrize("r,energies", [(1, [0, 0, 3]), (3, [1, 1, 3, 7])])
def test_five_sums_recover_repeat_scale_on_realizable_blocks(r, energies):
    # Paired opposite residuals, a concentrated fitted signal. The Gram
    # eigenvalues per component are 1 and 9. Each block is real data.
    v = np.zeros((len(energies), r))
    v[:, 0] = np.sqrt(energies)
    u = np.zeros_like(v)
    u[0, 0] = math.sqrt(9*r*len(energies))
    u, v = np.vstack([u, u]), np.vstack([v, -v])
    z = RepeatMoments.from_whitened((u+v)/math.sqrt(2), (u-v)/math.sqrt(2))
    for _ in range(23):
        z = z+z
    n = len(v)*2**23
    out = repeat_cut(z)
    target = chi2.isf(.05, 1)*9/8
    assert .97*n < out.min_rows <= n
    assert out.cost-r*n == pytest.approx(target, rel=.03)
    assert out.first_cost-r*n > 1.5*target


def test_flat_and_rank_one_cases_and_invalid_input():
    assert repeat_cut(RepeatMoments.from_whitened([[0]], [[0]])).cost == 0.
    assert repeat_cut(RepeatMoments.from_whitened([[1], [0]], [[0], [1]])).cost == 1.
    rank_one = RepeatMoments.from_whitened([[20], [20]], [[20], [20]])
    assert repeat_cut(rank_one).cost == pytest.approx(chi2.isf(.05, 1))
    with pytest.raises(ValueError):
        RepeatMoments.from_whitened([[1]], [[0, 1, 1]])
    with pytest.raises(ValueError):
        rank_one + RepeatMoments.from_whitened([[1, 1, 1]], [[2, 2, 2]])


def test_e20_blocks_agree_in_quadratic_state_but_the_fourth_sums_separate_them():
    # E20 (41). Preserve even the list of row energies.
    x = np.array([[11.5, 8.5], [3.5, 8.5]])
    y = x[:, ::-1]
    np.testing.assert_array_equal(x.T@x, y.T@y)
    np.testing.assert_array_equal(np.sum(x*x, axis=1), np.sum(y*y, axis=1))
    a = RepeatMoments.from_whitened(x[:, :1], x[:, 1:])
    b = RepeatMoments.from_whitened(y[:, :1], y[:, 1:])
    extra = RepeatMoments.from_whitened([[11.5]], [[8.5]])
    assert a.gram == b.gram and a.count == b.count
    assert (a+extra).at_normal(1., 0.)[1] != (b+extra).at_normal(1., 0.)[1]


def test_signed_dispersion_recovers_the_support_function_under_continuation():
    from itertools import product
    rows = np.array([[1., 2.], [3., -1.], [-1., 1.]])
    signs = np.array(list(product([-1., 1.], repeat=len(rows))))
    sums = signs@rows
    energy = np.sum(rows*rows)
    for theta in (0., .53, .91, 1.3):
        u = np.array([math.sin(theta), math.cos(theta)])
        target = sum(abs(rows@u))
        for length in (1e2, 1e5):
            largest_sq = np.max(np.sum((sums+length*u)**2, axis=1))
            estimate = (largest_sq-length**2)/(2*length)
            assert abs(estimate-target) <= len(rows)*energy/(2*length)


@pytest.mark.parametrize("r", [1, 3])
def test_two_step_envelope_contains_every_eligible_trial_angle(r):
    # Independent check of the enlargement. No inference from passing a
    # grid to coverage. Evaluate the original angular inequalities directly.
    from scipy.special import chdtr
    x = np.arange(1, 18*r+1, dtype=float).reshape(18, r)
    y = np.cos(x)
    x = np.sin(x)*3.
    z = RepeatMoments.from_whitened(x, y)
    cut = repeat_cut(z)
    grid = np.linspace(0., math.pi/2, 401)
    all_residuals = np.cos(grid[:, None, None])*x - np.sin(grid[:, None, None])*y
    energies = np.sum(all_residuals**2, axis=-1)
    costs = energies.sum(axis=1)
    weights = np.sum(energies**2, axis=1)/costs**2
    a, b, c = z.gram
    lo, hi = np.linalg.eigvalsh([[a, b], [b, c]])
    low = lo if b > 0 else min(a, c)
    high = hi if b < 0 else max(a, c)
    count = float(chdtr(2*r, np.sum(x*x+y*y, axis=1)).sum())
    start = math.ceil(count)
    seen = 0
    for j in (start, 18, 25, 100, 1000):
        m = r*j
        delta = .025*j**(-.25)
        var = 8*(r+2)*(m-r)/((m+2)**2*(m+4)*(m+6))
        min_weight = max(1/j, (r+2)/(m+2)-math.sqrt(var/delta))
        trial = _known_cut(m, hi/lo-1, low, high, chi2.isf(.05, 1), .05-delta)
        selected = (weights >= min_weight) & (costs <= trial)
        if selected.any():
            seen += 1
            assert j >= cut.min_rows
            assert max(costs[selected]) <= cut.cost+1e-10
    assert seen
