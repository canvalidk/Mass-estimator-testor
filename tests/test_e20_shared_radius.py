"""Deterministic checks of the E20 shell bound and a fixed-split comparison."""

import math

import pytest
from scipy.integrate import quad
from scipy.special import beta as beta_function
from scipy.special import betainc
from scipy.stats import beta, f


def fixed_radius_tail(dimension, signal, threshold):
    """Integrate the original event in radius and angle of the along component.

    Radius is measured in units of the fixed fluke radius. Its square has a
    Beta(M/2,M/2) law. The first coordinate of a uniform unit direction has
    a symmetric beta law after mapping [-1,1] to [0,1].
    """
    half = dimension / 2
    angular_shape = (dimension - 1) / 2
    normalizer = beta_function(half, half)

    def integrand(squared_radius):
        residual_energy = 1 - squared_radius
        cosine_limit = (
            residual_energy / threshold - squared_radius - signal**2
        ) / (2 * signal * math.sqrt(squared_radius))
        probability = betainc(angular_shape, angular_shape,
                              max(0.0, min(1.0, (1 + cosine_limit) / 2)))
        density = (squared_radius * residual_energy)**(half - 1) / normalizer
        return probability * density

    # Break at the radii where the angular acceptance changes from full/empty
    # to partial. This also resolves arbitrarily small nonempty caps.
    offset = threshold * signal / (1 + threshold)
    ball_squared = (1 + threshold - threshold * signal**2) / (1 + threshold)**2
    breaks = []
    if ball_squared > 0:
        ball_radius = math.sqrt(ball_squared)
        breaks = [s*s for s in (abs(offset-ball_radius), offset+ball_radius)
                  if 0 < s < 1]
    return quad(integrand, 0, 1, points=breaks, epsabs=1e-10)[0]


@pytest.mark.parametrize("signal, threshold", [(0.15, 0.4), (0.7, 3), (1.2, 0.5), (2, 6)])
def test_two_dimensional_shell_tail_is_disk_area(signal, threshold):
    exact = max(0, 1/(1+threshold) - threshold*signal**2/(1+threshold)**2)
    assert fixed_radius_tail(2, signal, threshold) == pytest.approx(exact, abs=1e-9)


@pytest.mark.parametrize("dimension", [3, 4, 9])
def test_shift_reduces_shell_tail_even_when_error_radius_is_deterministic(dimension):
    for threshold in (0.4, 1.0, 5.0):
        central = f.sf(threshold, dimension, dimension)
        values = [fixed_radius_tail(dimension, signal, threshold) for signal in (.1, .65, 1.40)]
        assert 0 <= values[2] < values[1] < values[0] < central


def opposed_pair_projections(mass):
    """Direct scalar projections, independently of the grid and ours36."""
    sine = mass / math.hypot(1, mass)
    cosine = 1 / math.hypot(1, mass)
    along = [10*sine + a*cosine for a in (-3, -3.1)]
    residual = [10*cosine - a*sine for a in (-3, -3.1)]
    explained = sum(x*x for x in along)
    cost = sum(x*x for x in residual)
    score = sum(x*y for x, y in zip(along, residual))
    # Negative summed cross product makes the least an endpoint. Its cost
    # is the smaller of the two endpoint residual energies, here at infinity.
    best = 3**2 + 3.1**2
    return cost, explained, score**2 / explained, best


def fixed_split_keeps(mass, cap):
    cost, explained, squared_score, best = opposed_pair_projections(mass)
    discrepancy = min(squared_score, cap*(cost-best))
    angular = beta.sf(discrepancy/cost, .5, .5)
    normal = math.erfc(math.sqrt(discrepancy/2))
    hill = f.sf(cost/explained, 2, 2) / f.sf(best/200, 2, 2)
    hill_cut = .005
    score_cut = 1 - .95 / (1 - hill_cut)
    return hill > hill_cut and max(normal, angular) > score_cut


def test_two_fixed_caps_keep_finite_neighbors_but_give_different_sets():
    assert fixed_split_keeps(50, 1)
    assert not fixed_split_keeps(50, 100)
    for cap in (1, 100):
        assert fixed_split_keeps(1e6, cap)


def adaptive_enlargement_keeps(mass, cap):
    cost, explained, squared_score, best = opposed_pair_projections(mass)
    # Each scalar's chi-square(2) CDF at its full whitened energy.
    count = sum(-math.expm1(-(100 + a*a)/2) for a in (-3, -3.1))
    hill_cut = min(.025, .05/count**2)
    score_cut = 1 - .95/(1-hill_cut)
    # Both tested masses are in the interior, where the probe is two-sided.
    original_score_p = max(math.erfc(math.sqrt(squared_score/2)),
                           beta.sf(squared_score/cost, .5, (count-1)/2))
    extra_score_p = math.erfc(math.sqrt(cap*(cost-best)/2))
    relative_hill = f.sf(cost/explained, count, count) / f.sf(best/200, count, count)
    return relative_hill > hill_cut and max(original_score_p, extra_score_p) > score_cut


def test_two_enlargements_of_adaptive_rule_disagree_away_from_best():
    assert adaptive_enlargement_keeps(50, 1)
    assert not adaptive_enlargement_keeps(50, 100)
    for cap in (1, 100):
        assert adaptive_enlargement_keeps(1e6, cap)
