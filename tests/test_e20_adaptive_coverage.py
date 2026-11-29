"""Deterministic checks for the continuous-level argument in explore/e20_adaptive_coverage.md."""

import math

import numpy as np
import pytest
from scipy import stats

from met.ours36 import State


SQRT_TWO = math.sqrt(2.0)
PROVED_ALPHA_LIMIT = min(1 - math.sqrt(1 - math.exp(-2)), 4 * stats.norm.sf(2.0))
COUNTS = (1.01, 1.25, SQRT_TWO - 1e-5, SQRT_TWO, SQRT_TWO + 1e-5,
          1.5, 2.0, 2.7, 3.0, 6.0, 18.5, 64.0, 300.0)
ANGLES = (0.0, math.pi / 4, math.pi / 2)


def split(count, alpha):
    hill = min(alpha / 2, alpha / count**2)
    return (alpha - hill) / (1 - hill), hill


def constant_state(count, k, h, score, variance):
    """Supply at one candidate the statistics whose cutoffs are being compared."""
    return State(ANGLES, (k,) * 3, (score,) * 3, (variance,) * 3, k + h, count)


@pytest.mark.parametrize("alpha", [0.005, 0.05, PROVED_ALPHA_LIMIT])
def test_hill_critical_value_decreases_across_both_split_regimes(alpha):
    previous = math.inf
    for count in COUNTS:
        _, hill = split(count, alpha)
        critical = stats.f.isf(hill, count, count)
        assert critical < previous
        previous = critical
        if count >= SQRT_TWO:
            scaled_threshold = count * np.log(np.cosh(0.5 * np.log(critical)))
            assert scaled_threshold >= 2.0

        # A zero score passes both score checks; only the hill can reject.
        for factor, accepted in ((1.0 - 1e-6, True), (1.0 + 1e-6, False)):
            state = constant_state(count, critical * factor, 1.0, 0.0, 1.0)
            assert (state.p_at_phi(ANGLES[1], alpha=alpha) > alpha) == accepted


def test_shifted_gamma_and_two_degree_lower_tail_bounds():
    probs = [
        stats.f.sf(np.exp(2.0 * np.arccosh(np.exp(2.0 / count))), count, count)
        for count in COUNTS
    ]
    assert np.all(np.diff(probs) < 0)
    assert min(probs) >= stats.norm.sf(2.0)
    df_two_reference = (1.0 - math.sqrt(1.0 - math.exp(-2.0))) / 2.0
    assert probs[COUNTS.index(2.0)] == pytest.approx(df_two_reference)


@pytest.mark.parametrize("count", [1.5, 2.7, 8.0, 40.0])
@pytest.mark.parametrize("phi", ANGLES)
def test_score_uses_nested_angular_beta_cutoffs_including_boundary_signs(count, phi):
    alpha = 0.05
    score_share, _ = split(count, alpha)
    boundary = phi in (0.0, math.pi / 2)
    # At a boundary only the sign pointing into the parameter range can reject.
    sign = -1.0 if phi == math.pi / 2 else 1.0
    tail = 2 * score_share if boundary else score_share
    # The construction makes the Gaussian score p effectively zero and K/H < 1.
    k = 1e6
    for factor, accepted in ((0.999, False), (1.001, True)):
        cos_squared = stats.beta.isf(tail * factor, 0.5, (count - 1) / 2)
        score = sign * math.sqrt(k * cos_squared)
        state = constant_state(count, k, 2 * k, score, 1.0)
        assert (state.p_at_phi(phi, alpha=alpha) > alpha) == accepted
        if accepted:
            smaller = constant_state(max(1.0, count - 0.4), k, 2 * k, score, 1.0)
            assert smaller.p_at_phi(phi, alpha=alpha) > alpha
        if boundary:
            other_sign = constant_state(count, k, 2 * k, -score, 1.0)
            assert other_sign.p_at_phi(phi, alpha=alpha) > alpha
