"""Independent checks of the all-count scalar pair averaging bound."""

from itertools import combinations
import math

import numpy as np
import pytest
from scipy import stats
from scipy.special import beta

from explore.e20_fractional_rise import fractional_log_odds
from explore.e20_grouping_radial import count_free_multiplier, lift_declared_pair_bound


def test_all_count_multiplier_and_pair_share():
    a0 = 4 * math.sqrt(2) * beta(.5, .75) * math.sqrt(2 + math.sqrt(2)) / math.pi
    for alpha in (.01, .05, .2):
        expected = 5 * (a0 / (.4 * alpha))**4 - 1
        threshold = count_free_multiplier(alpha)
        assert threshold == pytest.approx(expected, rel=2e-14)
        # The underlying two-row small-ball bound is for the squared
        # fraction 5/(1+t) at the pair, a fifth of that at the full series.
        pair_epsilon = math.sqrt(5 / (1 + threshold))
        assert 2 * a0 * math.sqrt(pair_epsilon) / .8 == pytest.approx(alpha)
    assert math.isinf(count_free_multiplier(float.fromhex("0x0.0000000000001p-1022")))
    for invalid in (0, 1, float("nan")):
        with pytest.raises(ValueError, match="alpha"):
            count_free_multiplier(invalid)


@pytest.mark.parametrize("n", [2, 3, 5, 11, 53])
def test_pair_energy_bound_and_combinatorial_factor(n):
    # Independent angular integral of D/(D + K_out) using chi-square
    # proportions of dimensions 4 and n-2.
    moment = 1 if n == 2 else stats.beta.expect(lambda x: x, args=(2, (n-2)/2))
    assert moment == pytest.approx(4 / (n + 2), abs=5e-10)
    q = .02
    expected_weight_bound = math.comb(n, 2) * q * moment / (n - 1)
    assert expected_weight_bound == pytest.approx(2 * n * q / (n + 2), abs=1e-10)
    assert expected_weight_bound / .8 <= .05


def test_global_small_scatter_requires_large_bad_pair_energy():
    # One projective line shared by five differently correlated/scaled
    # instruments. As the perturbation grows this fixed collection crosses
    # the global-small-scatter boundary. Trigonometric grid minimizes the
    # same finite candidate list for every pair, an exact algebraic control
    # of the sum/min inequality independent of the continuum minimizer.
    angle = np.linspace(0, math.pi, 2049)
    sine, cosine = np.sin(angle), np.cos(angle)
    force = np.array([5, 7, -4, -6, 3.])
    perturb = np.array([.5, -.8, .9, .7, -.2])
    force_var = np.array([1, 4, .4, .9, 2.])
    acceleration_var = np.array([1.5, .7, 1.9, 2, .5])
    cross = np.array([.3, -.2, -.6, .2, .1])
    observed_failures = set()
    for size in (.01, .2, .7, 2., 4., 7.):
        acceleration = force + size * perturb
        variance = (force_var[:, None] * cosine**2
                    + acceleration_var[:, None] * sine**2
                    - 2 * cross[:, None] * sine * cosine)
        costs = (force[:, None]*cosine - acceleration[:, None]*sine)**2 / variance
        total_curve = costs.sum(axis=0)
        candidate = 650
        total_cost = total_curve[candidate]
        epsilon_squared = .25
        global_failure = min(total_curve) < .2 * epsilon_squared * total_cost
        observed_failures.add(bool(global_failure))
        bad_cost = 0
        for i, j in combinations(range(len(costs)), 2):
            pair_curve = costs[i] + costs[j]
            if min(pair_curve) < epsilon_squared * pair_curve[candidate]:
                bad_cost += pair_curve[candidate]
        if global_failure:
            assert bad_cost / ((len(costs) - 1)*total_cost) > .8
    assert observed_failures == {True, False}


def test_predeclared_common_profile_pair_reference_is_a_sharper_special_case():
    exact_pair = math.exp(fractional_log_odds(2, .4 * .05))
    lifted = lift_declared_pair_bound(exact_pair)
    assert 1 / (1 + lifted) == pytest.approx(.2 / (1 + exact_pair))
    assert lifted < count_free_multiplier(.05)
    assert math.isinf(lift_declared_pair_bound(math.inf))
    with pytest.raises(ValueError, match="nonnegative"):
        lift_declared_pair_bound(-1.)
