"""Deterministic checks of the fractional-rise envelope and its obstruction."""
import math

import pytest
from scipy.integrate import quad
from scipy.special import beta as beta_function
from scipy.stats import beta, f

from explore.e20_fractional_rise import (
    fractional_cutoff, fractional_log_odds, full_line_tail, single_rival_tail,
)


def independent_tail(d, dimension):
    # Condition on the squared cosine B. H/K has its own F law, independent
    # of B. Integrate in |cosine| to avoid the beta singularity at zero.
    root = math.sqrt(d)
    shape = (dimension - 1) / 2
    normalizer = 2 / beta_function(0.5, shape)

    def integrand(cosine):
        ratio = d * (1 - d) / (d - cosine**2)
        return normalizer * (1 - cosine**2)**(shape - 1) * f.cdf(ratio, dimension, dimension)

    return beta.sf(d, 0.5, shape) + quad(integrand, 0, root, epsabs=1e-11)[0]


@pytest.mark.parametrize("dimension", [2, 3, 6])
@pytest.mark.parametrize("rise", [0.15, 0.8, 0.98])
def test_zero_signal_reference_against_independent_length_and_cosine(dimension, rise):
    assert full_line_tail(rise, dimension) == pytest.approx(
        independent_tail(rise, dimension), abs=1e-10)


def null_tail_from_best_axis(d, dimension, sinusoids, breaks=()):
    """An independent integral over the direction of the best whole-line axis."""
    def integrand(axis):
        at_candidate, at_best_rival = sinusoids(axis)
        coefficient = at_best_rival - (1 - d) * at_candidate
        return 0 if coefficient <= d else (1 - (d / coefficient)**2)**((dimension - 1) / 2)
    return quad(integrand, -math.pi / 2, math.pi / 2, points=breaks,
                epsabs=1e-11, limit=300)[0] / math.pi


def test_valid_positive_mass_arcs_approach_the_full_line_cutoff_at_zero_signal():
    dimension, alpha = 3, .05
    d = fractional_cutoff(dimension, alpha)
    assert d == pytest.approx(.9741925226341404)
    tails = []
    for corr in (0.0, .8, .99, .999999):
        half_width = math.acos(-corr) / 2
        def cosines(axis):
            distance = max(0, abs(axis) - half_width)
            return math.cos(2 * axis), math.cos(2 * distance)
        tails.append(null_tail_from_best_axis(d, dimension, cosines, [-half_width, half_width]))
    assert all(lo < hi for lo, hi in zip(tails[:2], tails[1:3]))
    assert tails[0] < alpha
    assert tails[-1] == pytest.approx(alpha, abs=1e-8)


def test_single_rival_lower_bound_and_actual_opposed_pair():
    m = .305
    force, acc = (10.0, 10.0), (-3.0, -3.1)
    cost = sum((a - m*b)**2 for a, b in zip(force, acc)) / (1 + m*m)
    best = sum(x*x for x in acc)
    rise = 1 - best / cost
    separation = math.pi / 2 - math.atan(m)
    def cosines(axis):
        return math.cos(2 * axis), math.cos(2 * (axis - separation))
    a = math.cos(2 * separation) - (1 - rise)
    b = math.sin(2 * separation)
    center = math.atan2(b, a)
    half_arc = math.acos(rise / math.hypot(a, b))
    breaks = [((center + offset) / 2 + math.pi / 2) % math.pi - math.pi / 2
              for offset in (-half_arc, half_arc)]
    lower = single_rival_tail(rise, separation, 2)
    assert lower == pytest.approx(null_tail_from_best_axis(rise, 2, cosines, breaks), abs=1e-9)
    assert lower == pytest.approx(.07316650973312938)
    assert full_line_tail(rise, 2) == pytest.approx(.35671147436924194)
    # These two analytic bounds bracket the entire closed ray, not a mesh.
    for cost_bound, separation_bound in (
        (218.61, math.asin(5 / math.sqrt(41))),
        ((200 + 122 * .8 + 18.61 * .8**2) / (1 + .8**2), math.pi / 4),
    ):
        assert single_rival_tail(1 - best / cost_bound, separation_bound, 2) > .051


def test_zero_residual_and_one_dimension_limits():
    assert fractional_cutoff(1) == 1
    assert full_line_tail(1, 1) == 1
    assert full_line_tail(1, 3) == 0
    assert full_line_tail(0, 3) == 1
    assert fractional_cutoff(2) == pytest.approx(.9984554927336282)


@pytest.mark.parametrize("dimension", [2, 3, 6, 30])
@pytest.mark.parametrize("alpha", [.005, .05, .2])
def test_log_odds_matches_independent_integer_quantile(dimension, alpha):
    d = fractional_cutoff(dimension, alpha)
    assert fractional_log_odds(dimension, alpha) == pytest.approx(
        math.log(d) - math.log1p(-d), abs=1e-10)


@pytest.mark.parametrize("dimension", [1.001, 1.01, 1.05])
def test_log_odds_near_one_matches_the_analytic_high_odds_constant(dimension):
    # At huge odds q, p(q)~q^-a * 4^a * B(1/2,a+1/2)/pi. The
    # relative error in the integrand is O(a/q) uniformly in angle.
    power = (dimension - 1) / 2
    target = math.log(4) + (math.lgamma(power + .5) - .5 * math.log(math.pi)
                            - math.lgamma(power + 1) - math.log(.05)) / power
    assert fractional_log_odds(dimension) == pytest.approx(target, abs=1e-8)
    if dimension == 1.001:
        assert target > 710


def test_fractional_log_odds_strictly_decreases_with_effective_dimension():
    values = [fractional_log_odds(c) for c in (1.001, 1.05, 1.3, 1.8, 2.3, 3, 13.5, 103)]
    assert all(left > right for left, right in zip(values, values[1:]))
