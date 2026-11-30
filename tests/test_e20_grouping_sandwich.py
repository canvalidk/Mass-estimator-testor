"""Exact algebra and continuous mass inversion for the twenty-coordinate enclosure."""
from fractions import Fraction
import math

import numpy as np
import pytest
from scipy.stats import chi2

from explore.e20_grouping_sandwich import ScalarCostSandwich
from explore.e20_heterogeneous_cost import scalar_cost_profile


I = ((1, 0), (0, 1))
ROWS = [(2, -1, ((2, 1), (1, 3))), (0, 3, I), (3, 2, ((1, 1), (1, 5))),
        (4, 2, ((3, -1), (-1, 2)))]


def pool(rows):
    return sum((ScalarCostSandwich.reading(*row) for row in rows), ScalarCostSandwich.empty())


def cost(row, mass):
    f, a, ((ff, fa), (_, aa)) = row
    s, t = (Fraction(0), Fraction(1)) if math.isinf(mass) else (Fraction(1), Fraction(mass))
    return (s*f-t*a)**2/(s*s*ff-2*s*t*fa+t*t*aa)


def test_exact_loewner_and_cauchy_bounds_on_entire_projective_line():
    q = pool(ROWS)
    for m in [-30, -1, Fraction(-1, 3), 0, Fraction(7, 9), 2, 92, math.inf]:
        lo, hi = q.bounds(m)
        assert 0 <= lo < sum(cost(row, m) for row in ROWS) < hi
    assert len(q.dual)*len(q.dual[0]) + len(q.denominator) + 2 == 20
    assert q == pool(ROWS[:2]) + pool(ROWS[2:]) == pool(ROWS[::-1])
    assert q + pool([(0, 0, ((2, -1), (-1, 2)))]) == q


@pytest.mark.parametrize("base", [I, ((3, -1), (-1, 5))])
def test_exact_on_every_proportional_shape_including_nonsquare_determinant(base):
    rows = [(f, a, tuple(tuple(k*v for v in line) for line in base))
            for (f, a), k in zip([(2, -1), (0, 3), (3, 2)], [2, 7, 23])]
    state = pool(rows)
    for m in [-4, 0, Fraction(2, 5), 1, 5, math.inf]:
        exact = sum(cost(row, m) for row in rows)
        assert state.bounds(m) == (exact, exact)
    f, a, cov = zip(*rows)
    exact = scalar_cost_profile(f, a, cov)
    np.testing.assert_allclose([float(q) for q in state.upper_minima()],
                               [exact.line_minimum, exact.physical_minimum], rtol=2e-13)


def test_exact_coordinate_covariance_on_transformed_lines():
    # (F',a')=(2F+a,F-3a) induces m'=(2m+1)/(m-3).
    transform = np.array([[2, 1], [1, -3]], dtype=object)
    altered = []
    for f, a, cov in ROWS:
        changed = transform @ np.array([f, a], dtype=object)
        altered.append((*changed, transform @ np.array(cov, dtype=object) @ transform.T))
    a, b = pool(ROWS), pool(altered)
    for m in [Fraction(-1), Fraction(0), Fraction(2, 3), Fraction(3), Fraction(10)]:
        new = (2*m+1)/(m-3) if m != 3 else math.inf
        assert a.bounds(m) == b.bounds(new)
    assert a.bounds(math.inf) == b.bounds(2)


def test_lower_sublevel_keeps_every_exact_candidate_in_a_covered_cut():
    state = pool(ROWS)
    level = Fraction(17, 2)
    intervals = state.sublevel(level)
    for m in [Fraction(i, 16) for i in range(145)] + [math.inf]:
        kept = any(lo <= m <= hi for lo, hi in intervals)
        assert kept == (state.bounds(m)[0] <= level)
        if sum(cost(row, m) for row in ROWS) <= level:
            assert kept


def test_both_physical_endpoints_and_all_zero_are_kept_when_expected():
    assert ScalarCostSandwich.empty().mass_set() == ((0., math.inf),)
    state = pool([(3, 0, I), (3, 0, I)])
    assert state.upper_minima() == (0, 0)
    assert state.sublevel(0) == ((math.inf, math.inf),)
    assert pool([(0, 3, I)]).sublevel(0) == ((0., 0.),)


def test_negative_exact_fit_and_declared_instrument_floor():
    state = pool([(1, -3, I), (2, -6, ROWS[0][2])])
    assert state.bounds(Fraction(-1, 3)) == (0, 0)
    s, best = state.upper_minima()
    assert s == 0 < best
    assert pool([(0, 0, I), (1, 3, I)]).mass_set() == ((0., math.inf),)
    strong = pool([(100, 100, I), (200, 200, ((4, 0), (0, 4)))])
    assert strong.upper_minima() == (0, 0)
    (lo, hi), = strong.mass_set()
    assert lo < 1 < hi
    for m in [lo, hi]:
        assert 20000*(1-m)**2/(1+m*m) == pytest.approx(chi2.isf(.05, 1), rel=2e-12)


def test_enclosure_can_keep_a_worse_physical_fit_and_exclude_a_better_one():
    rows = [(4, 4, I), (4, 4, ((16, 0), (0, 1)))]
    (lo, hi), = pool(rows).mass_set()
    assert lo == 0 and hi == pytest.approx(1.9702774022160146)
    assert sum(cost(row, 0) for row in rows) == 17
    assert sum(cost(row, 2) for row in rows) == 4
