"""What the cut of the curve leaves open and where it fails (T87).

Claude's check, 2 Dec 2026, of four results of exploration E22 (`explore/e22-ours37-proof`, Codex, 30 Nov): the
free exponent on the first term, the least last coefficient on one fixed instrument, a tied least, and two
instruments of different noise shapes; and of one of exploration E20 (`explore/e20-ours36-nonemptiness`, Codex,
30 Nov; its T82 (48)): the coefficient on the least that a strong push forces. Through `tools/cut_limits.py`,
`met/ours37.py` and `met/ours36.py`; nothing is imported from the branches.
"""
import math
import sys
from pathlib import Path

import numpy as np
import pytest
from scipy import stats

import met.ours36 as o36
from met.ours37 import Reading, closed_form_u_b_w, isotropic, ours37, scalar

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from cut_limits import (                                   # noqa: E402
    E22_EVERY_SHAPE, E22_FIXED_INSTRUMENT, Q, TRUE_MASS, fixed_instrument_level, ours36_coefficient,
    strong_push_law, two_shapes, two_shapes_draw, two_shapes_readings,
)


# --- (1) the exponent on the first term -------------------------------------------------------------------------

def test_the_exponent_on_the_first_term_decides_a_mass_and_nothing_proved_fixes_it():
    """(10, 10) and (0.8, 0.8), unit errors: the readings agree exactly, the count is 1.4727, and the first term
    is q / w. With w = count - 1 (the code) the cut is 8.13 and mass 0.6, where the curve is 11.84, is left out;
    with w = (count - 1)^2 the cut is 17.19 and it is kept. Both are at least q, both grow without bound as the
    count falls to one, and both are q once the count is two or more."""
    out = ours37([scalar(10.0, 10.0, 1.0, 1.0), scalar(0.8, 0.8, 1.0, 1.0)])
    d = out["m_eff"] - 1.0
    assert out["m_eff"] == pytest.approx(2.0 - math.exp(-100.0) - math.exp(-0.64), abs=1e-9)
    height = out["evidence"].k_at_mass(0.6)
    assert height == pytest.approx(100.64 * 0.16 / 1.36, rel=1e-9)
    assert out["k_min"] == pytest.approx(0.0, abs=1e-12)
    assert out["k_cut"] == pytest.approx(Q / d, rel=1e-7)
    assert Q / d < height < Q / d ** 2
    assert not any(lo <= 0.6 <= hi for lo, hi in out["intervals"])
    for c in (2.0, 3.0, 7.5):
        assert closed_form_u_b_w(c, 0.05)[2] == 1.0


# --- (2) the least last coefficient on one fixed instrument ------------------------------------------------------

def test_on_one_instrument_a_smaller_last_coefficient_holds_the_level():
    """Three pairs, uncorrelated unit noise. E22: the least coefficient that keeps 95% over the positive masses is
    299.104, set by no push and a true mass of zero or infinity; T85's 1692.13 protects every shared noise shape.
    Two million series a cell (the tool's table): 0.9502 and 0.9503 at 299.104; 0.9468 at 250; 0.9747 at 1692.13."""
    rng = np.random.default_rng(299104)
    at_least = fixed_instrument_level(rng, E22_FIXED_INSTRUMENT, 0.0, 0.0, 600_000)
    assert at_least == pytest.approx(0.95, abs=0.0012)
    assert fixed_instrument_level(rng, E22_FIXED_INSTRUMENT, math.pi / 2, 0.0, 600_000) == pytest.approx(0.95, abs=0.0012)
    assert fixed_instrument_level(rng, 150.0, 0.0, 0.0, 600_000) < 0.942
    assert fixed_instrument_level(rng, E22_EVERY_SHAPE, 0.0, 0.0, 600_000) > 0.97
    for phi0, ratio in ((0.0, 0.3), (math.pi / 32, 0.0), (math.pi / 4, 0.0), (math.pi / 4, 0.7)):
        assert fixed_instrument_level(rng, E22_FIXED_INSTRUMENT, phi0, ratio, 300_000) > 0.951
    u, b, _ = closed_form_u_b_w(3.0, 0.05)
    assert b > E22_EVERY_SHAPE > E22_FIXED_INSTRUMENT                 # the code's 5927


# --- (3) a tied least ------------------------------------------------------------------------------------------

def _opposed(n, nudge=0.0):
    return [isotropic([10.0, 0.0, 0.0], [-10.0 + (nudge if i == 0 else 0.0), 0.0, 0.0], 1.0, 1.0) for i in range(n)]


def test_at_a_tie_between_zero_and_infinite_mass_the_only_symmetric_point_is_the_worst_mass():
    """n 3D readings F = 10 e1, a = -10 e1, unit noise: K(m) = 100 n (1 + m)^2 / (1 + m^2), least at 0 and at
    infinity, greatest at 1. Swapping the channels is here the same as turning the readings through 180 degrees,
    so a point that follows the swap (p -> 1 / p) and ignores the turn is 1. With thirty readings the kept set is
    two pieces and 1 is outside it; the code returns 1, marked a convention, with both minimizers beside it."""
    out = ours37(_opposed(30))
    assert out["minimizers"] == (0.0, math.inf)
    assert out["point_is_convention"] and out["point"] == 1.0
    assert [(round(lo, 3), hi if math.isinf(hi) else round(hi, 3)) for lo, hi in out["intervals"]] == [(0.0, 0.277), (3.616, math.inf)]
    assert not any(lo <= out["point"] <= hi for lo, hi in out["intervals"])
    carried = out["evidence"]
    assert carried.k_at_mass(1.0) == pytest.approx(out["k_max"]) and carried.k_at_mass(0.0) == pytest.approx(out["k_min"])
    swapped = ours37([isotropic([-10.0, 0.0, 0.0], [10.0, 0.0, 0.0], 1.0, 1.0) for _ in range(30)])
    assert swapped["point"] == 1.0 and swapped["intervals"] == out["intervals"]


def test_with_twelve_such_readings_every_mass_is_kept_and_a_nudge_moves_the_point_to_an_end():
    """The code's allowance is wide enough at twelve readings to keep every mass (E21's own kept two pieces
    there). One acceleration moved by a millionth of a noise unit breaks the tie and the point is infinite mass."""
    out = ours37(_opposed(12))
    assert out["is_full_ray"] and out["point_is_convention"] and out["point"] == 1.0
    nudged = ours37(_opposed(12, nudge=1e-6))
    assert not nudged["point_is_convention"] and math.isinf(nudged["point"])


# --- (4) two instruments of different noise shapes --------------------------------------------------------------

def test_with_two_noise_shapes_the_stated_level_is_not_kept():
    """E22's two scalar instruments: at most 0.9285 for E21's allowance. The rule of met/ours37.py keeps the true
    mass in 0.901 of series: it is rejected whenever one reading's leftover is more than sqrt(u) = 12.7 times the
    other's, because a mass next to that instrument's own t fits the larger leftover away and the least of the
    curve is then the smaller leftover alone, which is not the size of the fluke."""
    rng = np.random.default_rng(92847)
    Y = two_shapes_draw(rng, 120_000)
    kept, least, greatest, at_truth = two_shapes(Y)
    assert kept.mean() == pytest.approx(0.901, abs=0.004)
    assert kept.mean() < 0.9285
    leftover = np.abs(Y[:, :, 1] - 1e4 * 1e-6)
    event = ((leftover ** 2).sum(1) >= 1000.0) & (leftover.max(1) > 16.0 * leftover.min(1))
    assert event.mean() == pytest.approx(0.0715, abs=0.003)
    assert not kept[event].any()
    u2 = closed_form_u_b_w(2.0, 0.05)[0]
    assert 1.0 - kept.mean() == pytest.approx((4.0 / math.pi) * math.atan(1.0 / math.sqrt(u2)), abs=0.004)
    assert np.median(least / leftover.min(1) ** 2) == pytest.approx(1.0, abs=0.02)
    assert np.median(at_truth / (leftover ** 2).sum(1)) == pytest.approx(1.0, abs=0.02)


def test_the_code_decides_those_series_as_the_closed_form_does():
    rng = np.random.default_rng(92847)
    Y = two_shapes_draw(rng, 40)
    kept = two_shapes(Y)[0]
    for i in range(40):
        readings = [Reading((F,), (a,), tuple(map(tuple, cov))) for F, a, cov in two_shapes_readings(Y[i])]
        out = ours37(readings)
        assert any(lo <= TRUE_MASS <= hi for lo, hi in out["intervals"]) == bool(kept[i])
    assert 0 < int((~kept).sum()) < 40


# --- (6) the coefficient on the least that a strong push forces ---------------------------------------------------

@pytest.mark.parametrize("N", [1, 2, 6])
def test_at_a_strong_push_the_rise_over_the_least_has_the_f_law_at_every_size_of_fluke(N):
    """N full 3D readings, each pushed 1e5 noise units: (3N - 1) rise / least is F(1, 3N - 1), so "rise <= x u
    least" keeps the true mass with the stated level at x = 1 only. The code's coefficient is that u."""
    M = 3 * N
    u = closed_form_u_b_w(float(M))[0]
    assert u == pytest.approx(stats.f.ppf(0.95, 1, M - 1) / (M - 1), rel=1e-6)
    rng = np.random.default_rng(4800 + N)
    for R in (1.0, 40.0):
        (below, below_law), (at, at_law) = strong_push_law(rng, N, (0.8, 1.0), R, 200_000)
        assert at_law == pytest.approx(0.95, abs=1e-6)
        assert at == pytest.approx(0.95, abs=0.002)
        assert below == pytest.approx(below_law, abs=0.002)
        assert below_law < 0.94                               # 0.9386, 0.9302, 0.9237


def test_ours36_has_a_larger_coefficient_than_the_forced_one_and_a_wider_set():
    """ours36 splits its 5% between two checks; at three leftover directions that is 10.44 against 9.26. On three
    strong scalar readings its set is 1.062 times as wide as ours37's."""
    assert ours36_coefficient(3) == pytest.approx(10.4432, abs=1e-4)
    assert closed_form_u_b_w(3.0)[0] == pytest.approx(9.2564, abs=1e-4)
    errors = ((0.3, -0.2), (-0.5, 0.4), (0.1, 0.6))
    (lo36, hi36), = o36.ours36([o36.scalar(1e4 + f, 1e4 + a, 1.0, 1.0) for f, a in errors])["intervals"]
    (lo37, hi37), = ours37([scalar(1e4 + f, 1e4 + a, 1.0, 1.0) for f, a in errors])["intervals"]
    assert (hi36 - lo36) / (hi37 - lo37) == pytest.approx(math.sqrt(10.4432 / 9.2564), rel=2e-3)
