"""What the curve and the count do not carry (T86): two experiments they cannot tell apart, and a comparison that
needs each reading's own two lengths.

Claude's reproduction, 2 Dec 2026, of results in exploration E22 (`explore/e22-ours37-proof`, Codex, 1 Dec),
through `tools/what_is_carried.py`, which is written from their statements; nothing is imported from the branch.
Small versions of the tables `python tools/what_is_carried.py` prints, with seeds.
"""
import math
import sys
from pathlib import Path

import numpy as np
import pytest
from scipy import stats

from met.ours37 import isotropic, ours37

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from what_is_carried import (                              # noqa: E402
    A_BLOCK, B_VARIANCE, ERROR_LAWS, PUSH, Q, conditional_p, excess_cost, expected_count, matched_b_block,
    ours37_allowance, rejection_rate, simulate, three_uniforms_tail,
)


def test_the_two_blocks_have_the_same_expected_count():
    pushes, count_a, (low, high) = matched_b_block()
    assert count_a == pytest.approx(7.5000, abs=2e-4)
    assert low < count_a < high                                   # E22: 6.79 to 6.80 and 8.98 to 8.99
    assert low == pytest.approx(6.7927, abs=2e-3) and high == pytest.approx(8.9861, abs=2e-3)
    assert sum(pushes) == pytest.approx(PUSH)
    assert expected_count(pushes[0], B_VARIANCE) + 2 * expected_count(pushes[1], B_VARIANCE) == pytest.approx(count_a, abs=1e-6)


@pytest.fixture(scope="module")
def runs():
    pushes_b, _, _ = matched_b_block()
    rng = np.random.default_rng(2026120203)
    a, pairs_a = simulate(rng, A_BLOCK, 1.0, 40, 20_000)
    b, pairs_b = simulate(rng, pushes_b, B_VARIANCE, 40, 20_000)
    return a, pairs_a, b, pairs_b


def test_same_curve_and_count_in_the_mean_but_not_the_same_number_of_pairs(runs):
    a, pairs_a, b, pairs_b = runs
    assert (pairs_a, pairs_b) == (480, 360)
    for key, value, tol in (("fitted", 108.0, 0.15), ("least", 12.0, 0.06), ("count", 7.50, 0.01)):
        assert a[key].mean() / 40 == pytest.approx(value, abs=tol)
        assert b[key].mean() / 40 == pytest.approx(value, abs=tol)


def test_the_rise_at_the_true_mass_needs_nine_eighths_in_one_and_three_halves_in_the_other(runs):
    """E22's limit: the rise is (variance)(1 + 1/s) chi-square on one component, s = 8 in both."""
    a, _, b, _ = runs
    assert np.quantile(a["rise"], 0.95) == pytest.approx(1.125 * Q, rel=0.04)
    assert np.quantile(b["rise"], 0.95) == pytest.approx(1.5 * Q, rel=0.04)


def test_a_cut_that_is_sharp_in_the_first_misses_in_the_second(runs):
    a, _, b, _ = runs
    sharp = np.quantile(a["rise"], 0.95)
    kept = float(np.mean(b["rise"] <= sharp))
    assert kept == pytest.approx(stats.chi2.cdf(0.75 * Q, 1), abs=0.008)        # 0.9104
    assert kept < 0.93


def test_what_ours37_does_there(runs):
    """It keeps its level in both by being wide in both: about twice the width repeats warrant in A with the
    measured count, about 1.6 times with every pair counted. With every pair counted Student's part tracks the
    size of the fluke (q in A, 4/3 q in B); with the measured count it is the same in both."""
    a, pairs_a, b, pairs_b = runs
    need_a = np.quantile(a["rise"], 0.95)
    total, student_a, _ = ours37_allowance(a["least"], a["greatest"], a["count"])
    _, student_b, _ = ours37_allowance(b["least"], b["greatest"], b["count"])
    assert np.mean(a["rise"] <= total) > 0.999
    assert 1.8 < math.sqrt(np.median(total) / need_a) < 2.4
    assert np.median(student_a) == pytest.approx(np.median(student_b), rel=0.02)
    total_n, exact_a, _ = ours37_allowance(a["least"], a["greatest"], np.full_like(a["least"], float(pairs_a)))
    _, exact_b, _ = ours37_allowance(b["least"], b["greatest"], np.full_like(b["least"], float(pairs_b)))
    assert np.median(exact_a) == pytest.approx(Q, rel=0.03)
    assert np.median(exact_b) == pytest.approx(B_VARIANCE * Q, rel=0.03)
    assert 1.4 < math.sqrt(np.median(total_n) / need_a) < 1.8


def test_the_closed_form_count_here_is_the_code_count():
    rng = np.random.default_rng(7)
    amp = math.sqrt(96.0 / 2.0 / 3.0)
    readings, energies = [], []
    for push in (1.0, 0.0, 0.0, 0.0):
        F = push * amp * np.ones(3) + rng.normal(size=3)
        a = push * amp * np.ones(3) + rng.normal(size=3)
        readings.append(isotropic(list(F), list(a), 1.0, 1.0))
        energies.append(float(F @ F + a @ a))
    assert ours37(readings)["m_eff"] == pytest.approx(sum(3.0 * stats.chi2.cdf(e, 6) for e in energies), abs=1e-9)


# --- the comparison given each reading's fitted vector and the length of its leftover -------------------------

def test_the_excess_cost_is_the_rise_over_the_best_positive_mass():
    rng = np.random.default_rng(1)
    d = np.linspace(-math.pi / 4, math.pi / 4, 20001)
    for _ in range(200):
        H, K = rng.uniform(0, 5, 2)
        S = rng.uniform(-1, 1) * math.sqrt(H * K)
        brute = np.max((K - H) * np.sin(d) ** 2 + S * np.sin(2 * d))
        assert float(excess_cost(np.array(H), np.array(K), np.array(S))) == pytest.approx(brute, abs=1e-6)


@pytest.mark.parametrize("law", ERROR_LAWS)
@pytest.mark.parametrize("N, push", [(1, 0.0), (2, 2.0), (4, 8.0)])
def test_the_comparison_keeps_its_level_whatever_the_sizes_of_the_flukes(law, N, push):
    """Also with a size for each reading, where Student's allowance does not hold its level (T82 (10)): each
    leftover's length is conditioned on. 20,000 series a cell give 0.048 to 0.052 (the tool's table)."""
    rng = np.random.default_rng(5150 + 7 * N)
    assert rejection_rate(rng, law, N, push, 6000) == pytest.approx(0.05, abs=0.012)


def _reading(H, K, S):
    """A 3D fitted vector and leftover with the stated squared lengths and inner product."""
    if H == 0.0 or K == 0.0:
        return [math.sqrt(H), 0.0, 0.0], [0.0, math.sqrt(K), 0.0]
    cos = S / math.sqrt(H * K)
    return [math.sqrt(H), 0.0, 0.0], [math.sqrt(K) * cos, math.sqrt(K) * math.sqrt(1.0 - cos * cos), 0.0]


def test_two_series_with_the_same_curve_count_and_energies_are_decided_differently():
    """E22's matched pair, three readings each, at the candidate mass 1. Every reading has energy 2 and the sums
    of fitted, leftover and cross terms are (3, 3, 0.98) in both, so the curve, the count, the number of readings
    and the list of energies agree. Given each reading's own two lengths, p is 0.343 in one and 0.020 in the other."""
    first = [(1.0, 1.0, 0.0), (1.0, 1.0, 0.0), (1.0, 1.0, 0.98)]
    second = [(2.0, 0.0, 0.0), (0.0, 2.0, 0.0), (1.0, 1.0, 0.98)]
    assert three_uniforms_tail(0.98) == pytest.approx(0.34343, abs=1e-5)
    rng = np.random.default_rng(22)
    ps = []
    for series in (first, second):
        assert [h + k for h, k, _ in series] == [2.0, 2.0, 2.0]
        assert tuple(sum(x[i] for x in series) for i in range(3)) == pytest.approx((3.0, 3.0, 0.98))
        U = np.array([[_reading(*x)[0] for x in series]])
        V = np.array([[_reading(*x)[1] for x in series]])
        ps.append(float(conditional_p(rng, U, V, redraws=39_999, block=4000)[0]))
    assert ps[0] == pytest.approx(three_uniforms_tail(0.98), abs=0.01)
    assert ps[1] == pytest.approx(0.02, abs=0.004)


def test_a_zero_reading_changes_nothing_in_the_comparison():
    """Its fitted vector and its leftover are both zero, so its term in the cross sum is zero in every redraw."""
    first = [(1.0, 1.0, 0.0), (1.0, 1.0, 0.0), (1.0, 1.0, 0.98)]
    U = np.array([[_reading(*x)[0] for x in first]])
    V = np.array([[_reading(*x)[1] for x in first]])
    zero = np.zeros((1, 1, 3))
    p = conditional_p(np.random.default_rng(3), U, V, redraws=39_999, block=4000)[0]
    padded = conditional_p(np.random.default_rng(4), np.concatenate([U, zero], 1), np.concatenate([V, zero], 1),
                           redraws=39_999, block=4000)[0]
    assert padded == pytest.approx(p, abs=0.012)
