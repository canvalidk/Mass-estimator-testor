"""The level of the cut of the curve over positive masses, with readings that share one noise shape (T85).

Claude's check, 2 Dec 2026, of exploration E22's coverage theorem (`explore/e22-ours37-proof`, Codex, 30 Nov) and
of the rule in `met/ours37.py`, through `tools/cut_level.py`, which is written from the rule's statement; nothing
is imported from the branch. The full tables are printed by `python tools/cut_level.py`; these are their small
versions, with seeds.
"""
import math
import sys
from pathlib import Path

import numpy as np
import pytest
from scipy import stats

from met.ours37 import closed_form_u_b_w, isotropic, ours37

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from cut_level import (                                    # noqa: E402
    calibrated_second_coefficient, central_miss, closed_form, crossing, density_ratio_drops, draw, kept_truth, level,
    level_calibrated,
)


def test_the_closed_form_rule_here_is_the_rule_in_ours37():
    rng = np.random.default_rng(20261202)
    cut_compared = 0
    for _ in range(120):
        N, d = int(rng.integers(2, 6)), int(rng.integers(1, 4))
        phi0 = float(rng.choice([0.0, 0.2, math.pi / 4, 1.3, math.pi / 2]))
        push, R = float(rng.choice([0.0, 3.0, 8.0, 20.0, 60.0])), float(rng.choice([0.5, 1.5, 3.0, 5.0]))
        F, a = draw(rng, 1, N, d, phi0, np.full(N, push / math.sqrt(N)), R)
        kept, cut, count, k, l = kept_truth(F, a, phi0, d)
        out = ours37([isotropic(list(F[0, i]), list(a[0, i]), 1.0, 1.0) for i in range(N)])
        truth = math.inf if phi0 >= math.pi / 2 else math.tan(phi0)
        assert any(lo <= truth <= hi for lo, hi in out["intervals"]) == bool(kept[0])
        assert out["m_eff"] == pytest.approx(count[0], abs=1e-9)
        assert out["k_min"] == pytest.approx(k[0], rel=1e-7, abs=1e-7)
        assert out["k_max"] == pytest.approx(l[0], rel=1e-7, abs=1e-7)
        if math.isfinite(cut[0]) or math.isfinite(out["k_cut"]):
            assert out["k_cut"] == pytest.approx(cut[0], rel=1e-6)
            cut_compared += 1
    assert cut_compared >= 50
    for c in (1.3, 2.0, 3.0, 6.5, 12.0):
        u, b, w = closed_form(c)
        # the code finds its quantile by bisection; near a count of one that costs it digits (2e-8 at 1.3)
        assert (float(u), float(b), float(w)) == pytest.approx(closed_form_u_b_w(c, 0.05), rel=1e-6)


@pytest.mark.parametrize("M, value", [(3, 3384.2655), (6, 188.9011), (12, 63.9193)])
def test_the_calibrated_second_coefficient(M, value):
    """E21's note quotes 3386, 188.9 and 63.9; E22 gives 1692.13 for A / 2 at M = 3."""
    A, q = calibrated_second_coefficient(M)
    assert A == pytest.approx(value, rel=1e-6)
    assert central_miss(A, M) == pytest.approx(0.05, abs=1e-10)
    assert q == pytest.approx(stats.f.ppf(0.95, 1, M - 1))


@pytest.mark.parametrize("M", [2, 3, 6, 12, 50, 100])
def test_the_closed_form_is_above_the_calibrated_coefficient_and_both_fall_with_the_count(M):
    """What lets the measured count and the closed form stand in for the calibrated rule at the count M: the
    count is never above M, u and b fall as the count rises, and b(M) >= a(M) > u + u^2."""
    A, q = calibrated_second_coefficient(M)
    dd = M - 1.0
    u, b, _ = closed_form(float(M))
    assert float(u) == pytest.approx(q / dd, rel=1e-9)
    assert float(b) >= A / dd > q / dd + (q / dd) ** 2
    lower = [closed_form(M - f) for f in (0.0, 0.25, 0.5, 0.75) if M - f > 1.0]
    assert all(float(lower[i][0]) < float(lower[i + 1][0]) and float(lower[i][1]) < float(lower[i + 1][1])
               for i in range(len(lower) - 1))
    # b is the upper 5% point of (spread)^2 at zero push: (1 - rho^2)^(dd/2) is uniform, spread = 2 rho / (1 - rho)
    p = math.sqrt(1.0 - 0.05 ** (2.0 / dd))
    assert float(b) == pytest.approx((2.0 * p / (1.0 - p)) ** 2, rel=1e-9)


@pytest.mark.parametrize("dd, q", [(1.0, 161.4476), (2.0, 18.5128), (5.0, 6.6079), (11.0, 4.8443)])
def test_the_crossing_identity(dd, q):
    """On the curve where the angle sits at its upper 5% point, the product the rule compares with A is
    (x^2 + dd q) / dd, and the ratio h falls as the rise x grows: one crossing."""
    previous = math.inf
    for x in (q * 1.01, q * 1.5, q * 4.0, q * 40.0):
        h, low, least, product = crossing(dd, q, x)
        assert low == pytest.approx(least, rel=1e-9)
        assert product == pytest.approx((x * x + dd * q) / dd, rel=1e-8)
        assert h < previous
        previous = h


def test_calibrated_rule_is_exact_at_zero_push_and_keeps_its_level_with_one():
    rng = np.random.default_rng(31337)
    for M in (3, 6):
        coefficient = calibrated_second_coefficient(M)
        assert level_calibrated(rng, M, 0.7, 0.0, 5.0, 400_000, False, coefficient=coefficient) == pytest.approx(0.95, abs=0.0015)
        for phi0, ratio in ((0.1, 1.0), (math.pi / 4, 2.5), (math.pi / 2, 8.0), (1.4, 100.0)):
            assert level_calibrated(rng, M, phi0, ratio * 5.0, 5.0, 400_000, False, coefficient=coefficient) >= 0.9485
            assert level_calibrated(rng, M, phi0, ratio * 5.0, 5.0, 400_000, True, coefficient=coefficient) >= 0.9485


@pytest.mark.parametrize("N, d, phi0, push, R", [
    (12, 1, 0.1, 1000.0, 10.0),       # among the tightest cells: 0.9501 +- 0.0001 at eight million series
    (4, 3, 0.1, 1000.0, 10.0),
    (1, 3, math.pi / 4, 1000.0, 10.0),
    (2, 1, 0.1, 1000.0, 30.0),
])
def test_the_rule_in_ours37_sits_at_its_level_where_the_push_is_strong(N, d, phi0, push, R):
    rng = np.random.default_rng(424242)
    p = level(rng, N, d, phi0, np.full(N, push / math.sqrt(N)), R, 300_000)
    assert 0.9485 <= p <= 0.9530


@pytest.mark.parametrize("N, d, phi0, push, R", [
    (2, 1, 0.0, 0.0, 30.0), (3, 1, math.pi / 4, 2.0, 3.0), (6, 1, 0.1, 8.0, 10.0), (12, 1, math.pi / 2, 32.0, 100.0),
    (1, 3, 0.1, 4.0, 3.0), (2, 3, math.pi / 4, 32.0, 30.0), (4, 3, math.pi / 2 - 0.1, 8.0, 1000.0),
])
def test_the_rule_in_ours37_is_above_its_level_elsewhere(N, d, phi0, push, R):
    rng = np.random.default_rng(777)
    equal = level(rng, N, d, phi0, np.full(N, push / math.sqrt(N)), R, 60_000)
    assert equal >= 0.96
    if N > 1:
        assert level(rng, N, d, phi0, np.array([push] + [0.0] * (N - 1)), R, 60_000) >= 0.96


@pytest.mark.parametrize("M, ratio", [(2, 0.9), (3, 1.0), (6, 1.5)])
def test_a_push_moves_fitted_over_leftover_up_in_the_likelihood_ratio_order(M, ratio):
    """The step of E22's proof that is measured and not re-derived."""
    rng = np.random.default_rng(99)
    values, worst = density_ratio_drops(rng, M, ratio, 600_000, bins=20)
    assert values[0] < 1.0 < values[-1]
    assert worst < 3.0
