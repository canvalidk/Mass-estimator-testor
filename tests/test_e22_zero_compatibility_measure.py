"""Exact checks of the 3D residual-direction comparison at a quadrant midpoint."""

from fractions import Fraction as F
from itertools import combinations
from math import factorial, prod


def uniform_sum_cdf(x, widths):
    """Clip a simplex by the independent uniform intervals via inclusion-exclusion."""
    positive = [w for w in widths if w]
    if not positive:
        return F(x >= 0)
    shifted = x + sum(positive)
    lengths = [2*w for w in positive]
    n = len(lengths)
    volume = sum(
        (-1)**size * max(F(0), shifted-sum(subset))**n
        for size in range(n+1) for subset in combinations(lengths, size)
    )
    return volume/(factorial(n)*prod(lengths))


def absolute_tail(value, widths):
    if value == 0:  # ties counted in full
        return F(1)
    return 2*uniform_sum_cdf(-abs(value), widths)


def test_identical_pooled_curves_different_conditional_decisions():
    z = F(49, 50)
    a = [(1, 1, 0), (1, 1, 0), (1, 1, z)]
    b = [(2, 0, 0), (0, 2, 0), (1, 1, z)]
    assert [sum(column) for column in zip(*a)] == [sum(column) for column in zip(*b)]
    assert [h+k for h, k, _ in a] == [h+k for h, k, _ in b]
    assert [h*k for h, k, _ in a] == [1, 1, 1]
    assert [h*k for h, k, _ in b] == [0, 0, 1]
    assert absolute_tail(z, [1, 1, 1]) == ((3-z)**3-3*(1-z)**3)/24 > F(1, 3)
    assert absolute_tail(z, [0, 0, 1]) == F(1, 50) < F(1, 20)


def test_zero_factor_neutral_and_small_factor_bounds_transport():
    widths = [F(1, 3), F(2, 5)]
    small = F(1, 100)
    for x in map(lambda i: F(i, 100), range(-85, 86)):
        assert uniform_sum_cdf(x, widths+[0]) == uniform_sum_cdf(x, widths)
        assert (uniform_sum_cdf(x-small, widths)
                <= uniform_sum_cdf(x, widths+[small])
                <= uniform_sum_cdf(x+small, widths))
    assert absolute_tail(0, [0, 0]) == 1
    assert uniform_sum_cdf(sum(widths), widths) == 1
    assert uniform_sum_cdf(sum(widths), widths+[small]) < 1
