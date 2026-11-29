"""One fluke size shared by the whole series (T82 (9) to (12); problems/O14.md, 29 Nov).

Harvested 29 Nov 2026 from the exploration branch `explore/e19-door-b-shared-fluke` (Antigravity with Can,
28 Nov; its E19-1 and E19-2) and checked here on main's own curve and score through
`tools/shared_fluke_size.py`; nothing is imported from the branch. The gap table, the three ways of
combining two readings' flukes and the sizes of the shortfall are Claude's. Measurements and checks; no
rule is adopted.
"""
import math
import sys
from pathlib import Path

import numpy as np
import pytest
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from shared_fluke_size import (                           # noqa: E402
    AGAINST, AGAINST_WEAK, LOG_MASSES, MIXED, NEAR_PAIR, SPLIT, TINY, at, bell_given_fluke_size, counts, coverage,
    floor_bound, joined_bound, kept_by_fluke_size, kept_masses, lr_bound, lr_cut, lr_rejection, p_second, p_student,
    final_rule_kept, final_rule_level, final_split, scalar, spans_of, two_checks,
)

W_A = math.sqrt(0.5)                                      # 5.5 and 5.6, each +- 0.1: the leftover's root


# --- E19-1: Student's test needs only that the errors are spherical across the series ---------------------

@pytest.mark.parametrize("law", ["shared_cauchy", "shared_t3", "shared_ball"])
@pytest.mark.parametrize("signal", [1.5, 0.0])
def test_students_test_holds_its_level_for_any_one_size_shared_by_the_series(law, signal):
    """Full type (correlated covariances, declared subspaces of 1 to 3). Recorded with 4000 series:
    0.946 to 0.955 with a signal and on noise alone, for a shared Cauchy size, a shared t3 size and errors
    uniform in a ball."""
    kept_t, _ = coverage(law, n=500, seed=11, signal=signal)
    assert kept_t == pytest.approx(0.95, abs=0.03)


def test_the_bell_does_not_hold_its_level_under_a_shared_heavy_tailed_size():
    """Recorded with 4000 series: 0.699 under a shared Cauchy size (0.847 under t3)."""
    _, kept_z = coverage("shared_cauchy", n=500, seed=11)
    assert kept_z < 0.78


def test_with_a_size_for_each_reading_students_test_falls_short_and_most_on_noise_alone():
    """Recorded with 4000 series, each reading with a Cauchy size of its own: 0.836 with a signal and 0.713
    on noise alone (five readings, eleven leftover directions); 0.903 and 0.801 with three readings and
    five. The branch quotes 0.93 for one such case."""
    with_signal, _ = coverage("own_cauchy", n=500, seed=11, signal=1.5)
    noise_alone, _ = coverage("own_cauchy", n=500, seed=11, signal=0.0)
    assert with_signal < 0.90 and noise_alone < 0.80 and noise_alone < with_signal


# --- E19-2a: the floor on the width of a pair that agrees ---------------------------------------------------

def test_the_floor_for_a_pair_one_sigma_apart():
    bound, inflation = floor_bound(W_A)
    assert bound == pytest.approx(3.824, abs=2e-3) and inflation == pytest.approx(26.1, abs=0.3)
    assert bound / math.sqrt(2.0) * 0.1 == pytest.approx(0.270, abs=1e-3)           # in units of mass


def test_the_floor_is_exact_arithmetic_a_narrower_rule_rejects_too_often_at_one_inflation():
    """The two events are independent, so the rejection is at least a product. A rule that keeps |X| <= 3.5
    on every pair at least as close as this one rejects the true mass in more than 5% at an inflation of
    26.1; at the floor itself the product is exactly 5%."""
    v = 26.1
    share = stats.chi2.cdf(W_A * W_A / v, 1)
    assert share * 2 * stats.norm.sf(3.5 / math.sqrt(v)) > 0.05
    bound, inflation = floor_bound(W_A)
    exact = stats.chi2.cdf(W_A * W_A / inflation, 1) * 2 * stats.norm.sf(bound / math.sqrt(inflation))
    assert exact == pytest.approx(0.05, abs=1e-6)


def test_the_floor_passes_the_bell_once_two_readings_are_half_a_sigma_apart():
    """Claude's table. The floor is 1.91 at a gap of 0.5 sigma and 2.29 at 0.6; honest pairs are further
    apart than 0.52 sigma in 71% of series. The joined rule of T82 (4) sits above the floor at every gap."""
    assert floor_bound(0.5 / math.sqrt(2.0))[0] < 1.96 < floor_bound(0.6 / math.sqrt(2.0))[0]
    assert 2 * stats.norm.sf(0.52 / math.sqrt(2.0)) == pytest.approx(0.713, abs=2e-3)
    for gap in (0.1, 0.5, 1.0, 3.0):
        w0 = gap / math.sqrt(2.0)
        assert joined_bound(w0) > floor_bound(w0)[0]
    assert joined_bound(W_A) == pytest.approx(8.985, abs=1e-3)


# --- E19-2b: the likelihood-ratio rule when the inflation is known to be 1 or more ----------------------------

def test_the_likelihood_ratio_rule_under_a_floor_is_wider_than_the_joined_rule():
    assert lr_cut(2) == pytest.approx(10.181, abs=1e-3)
    assert lr_bound(W_A) == pytest.approx(12.368, abs=1e-3) and lr_bound(W_A) > joined_bound(W_A)
    assert lr_bound(0.01 / math.sqrt(2.0)) > 10.9          # it widens a pair that agrees to 0.01 sigma too
    for m in (3, 4, 6, 10):
        w0 = math.sqrt(0.5 * (m - 1))
        assert lr_bound(w0, m) > joined_bound(w0, m)


@pytest.mark.parametrize("v", [1.0, 25.0, 1000.0])
def test_the_likelihood_ratio_rule_holds_its_level_at_every_inflation(v):
    """Recorded with 400000 draws, two readings: 0.0000, 0.0032, 0.0463 at an inflation of 1, 25, 1000 and
    0.0497 at a million. Where the declared sigma is right it never rejects."""
    assert lr_rejection(v, 2, n=200_000) <= 0.052


# --- which story wins on 5 and 6, each +- 0.1 (Claude) ---------------------------------------------------------

def test_how_two_readings_flukes_combine_decides_whether_the_middle_or_the_ends_win():
    """At a mass of 5.5 both readings are 5 sigma off; at 5 (or 6) one is on and one is 10 sigma off.
    The declared Gaussian adds squares: the middle wins by e^25. One size shared by both, set where it fits
    best: the likelihood goes as one over the sum of squares, and the middle wins by 2. A Cauchy size for
    each reading: the ends win by 6.7."""
    middle, end = (5.0, 5.0), (0.0, 10.0)
    squares = lambda e: sum(x * x for x in e)
    assert math.exp(-0.5 * squares(middle)) / math.exp(-0.5 * squares(end)) == pytest.approx(math.exp(25.0))
    assert squares(end) / squares(middle) == pytest.approx(2.0)
    own = lambda e: math.prod(1.0 / (1.0 + x * x) for x in e)
    assert own(end) / own(middle) == pytest.approx(6.69, abs=0.01)


# --- R-2026-11-29-1: the weighting is confidence; every sigma right (Claude) -------------------------------------

def test_with_every_sigma_right_the_bell_keeps_its_level_on_average_and_students_test_at_each_fluke_size():
    """Two direct readings, every declared sigma exactly right. Recorded with 2,000,000 series: both tests
    keep the true mass in 0.950 overall. By band of the size of the fluke that happened (lowest half, next
    35%, next 10%, next 4%, top 1%) the bell keeps 1.00, 1.00, 0.75, 0.53, 0.41 and Student's test 0.950 in
    each. Every miss of the bell is in the 15% of series with the larger flukes, where it misses a third."""
    out = kept_by_fluke_size(2, n=400_000)
    assert out["overall"][0] == pytest.approx(0.95, abs=0.002) and out["overall"][1] == pytest.approx(0.95, abs=0.002)
    bell = [b for b, _ in out["bands"]]
    assert bell[0] == 1.0 and bell[1] == 1.0
    assert bell[2] == pytest.approx(0.75, abs=0.02) and bell[3] == pytest.approx(0.53, abs=0.03) and bell[4] < 0.45
    assert all(s == pytest.approx(0.95, abs=0.012) for _, s in out["bands"])
    assert out["share_large"] == pytest.approx(0.146, abs=0.004) and out["bell_misses_in_large"] == pytest.approx(0.34, abs=0.01)


def test_the_bells_level_given_the_fluke_size_in_closed_form_and_with_five_leftover_directions():
    assert bell_given_fluke_size(1.0) == 1.0
    assert bell_given_fluke_size(5.0) == pytest.approx(0.2564, abs=1e-4)
    five = [b for b, _ in kept_by_fluke_size(5, n=400_000)["bands"]]
    assert five[1] == pytest.approx(0.945, abs=0.01) and five[4] == pytest.approx(0.66, abs=0.03)


# --- E19-7, E19-8: a second check, the fluke a mass requires against what the mass explains ------------------------

@pytest.mark.parametrize("law", ["gaussian", "shared_cauchy"])
def test_the_second_check_is_exact_on_noise_alone_and_independent_of_students_test(law):
    """Full type. Recorded with 3000 series on noise alone: the ratio is above F's 95% point in 0.043 to
    0.052 of series; Student's test at 0.0452 and the second check at 0.005 keep the true mass in 0.948 to
    0.955 together, equal to the product of the two to the third decimal."""
    kept_t, kept_r, both, high = two_checks(law, n=600, signal=0.0)
    assert high == pytest.approx(0.05, abs=0.025)
    assert both == pytest.approx(kept_t * kept_r, abs=0.006) and both == pytest.approx(0.95, abs=0.03)


def test_with_a_signal_the_second_check_stays_silent_at_the_true_mass():
    """Recorded with 3000 series at a signal of 1.5: it never rejects, and the level is Student's share."""
    _, kept_r, both, high = two_checks("gaussian", n=400, signal=1.5)
    assert kept_r == 1.0 and high == 0.0 and both == pytest.approx(1 - SPLIT[0], abs=0.03)


def test_how_the_five_percent_is_split_between_the_two_checks_is_free():
    """The two are independent and each uniform on noise alone, so any rule built from both that keeps the
    level has (1 - w)(1 - h) >= 0.95; every pair on that line does."""
    for w, h in (SPLIT, (0.0253, 0.0253), (0.05, 0.0), (0.0, 0.05)):
        assert (1 - w) * (1 - h) == pytest.approx(0.95, abs=1e-4)


def test_on_force_against_acceleration_the_two_checks_together_keep_no_finite_mass():
    """(10, -3) and (10, -3.1), unit sigmas (Claude's check; not in the branch's summary). The curve is least
    at the far end (18.61; 200 at the near end). Student's test keeps only a band round the worst-fitting
    mass, 0.236 to 0.377, and rejects a mass of a million with p = 0.0104. The second check removes 0.229
    to 0.385. Together nothing between 0.001 and 1000 is kept; the branch's probe returns the two ends."""
    readings = list(AGAINST)
    k_far, _, z_far, m = at(readings, 1e6)
    assert k_far == pytest.approx(18.61, abs=0.01) and at(readings, 1e-6)[0] == pytest.approx(200.0, abs=0.01)
    assert p_student(k_far, z_far, m) == pytest.approx(0.0104, abs=5e-4)
    k, explained, z, m = at(readings, 0.305)
    assert p_student(k, z, m) > 0.99 and p_second(k, explained, m) < 1e-4
    by_t, by_r, both = kept_masses(readings, LOG_MASSES)
    (lo, hi), = spans_of(LOG_MASSES, by_t)
    assert lo == pytest.approx(0.236, abs=2e-3) and hi == pytest.approx(0.377, abs=2e-3)
    assert not both.any()
    assert not kept_masses(readings + [scalar(9.0, -2.9)], LOG_MASSES)[2].any()      # a third such reading: the same


def test_on_a_weak_pair_of_that_kind_they_keep_all_but_a_band_round_the_worst_mass():
    runs = spans_of(LOG_MASSES, kept_masses(list(AGAINST_WEAK), LOG_MASSES)[2])
    assert len(runs) == 2 and runs[0][1] == pytest.approx(0.475, abs=5e-3) and runs[1][0] == pytest.approx(0.632, abs=5e-3)


# --- E19-4, E19-9, E19-10: how readings are counted ----------------------------------------------------------------

def _kept(readings, count):
    runs = spans_of(LOG_MASSES, kept_masses(list(readings), LOG_MASSES, count=count, split=(0.05, 0.0))[0])
    return runs[0][0], runs[-1][1]


def test_a_head_count_jumps_beside_a_reading_that_carries_nothing():
    assert _kept(NEAR_PAIR, "head") == pytest.approx((4.92, 6.18), abs=0.01)
    assert _kept(NEAR_PAIR + (TINY,), "head") == pytest.approx((5.408, 5.702), abs=0.005)


def test_the_scale_free_count_does_not_jump_and_fails_on_readings_of_different_strength():
    assert _kept(NEAR_PAIR + (TINY,), "participation") == pytest.approx((4.92, 6.18), abs=0.01)
    assert counts(list(MIXED))["participation"] == pytest.approx(1.0204, abs=1e-4)
    lo, hi = _kept(MIXED, "participation")
    assert lo == pytest.approx(1e-3) and hi == pytest.approx(1e3)                 # everything on the grid is kept
    assert _kept(MIXED, "head") == pytest.approx((4.943, 5.058), abs=0.002)


def test_the_count_by_each_readings_share_above_its_noise_does_neither_and_is_never_above_the_head_count():
    assert _kept(NEAR_PAIR + (TINY,) * 20, "noise_share") == pytest.approx((4.92, 6.18), abs=0.01)
    assert _kept(MIXED, "noise_share") == pytest.approx((4.943, 5.058), abs=0.002)
    for readings in (NEAR_PAIR, NEAR_PAIR + (TINY,), MIXED, AGAINST_WEAK):
        c = counts(list(readings))
        assert c["noise_share"] <= c["head"] + 1e-12
    assert counts([scalar(1.0, 1.0)] * 4)["noise_share"] == pytest.approx(4 * (1 - math.exp(-1.0)))


def test_students_test_with_that_count_keeps_at_least_its_level():
    """Recorded with 3000 series: 0.999 and 0.995 on noise alone (three and five readings), 0.980 and 0.978
    at a signal of 0.3, and the head count's own level at 1.5; 0.961 to 0.979 under a shared Cauchy size."""
    assert two_checks("gaussian", n=500, signal=0.0, split=(0.05, 0.0), count="noise_share")[0] > 0.97
    assert two_checks("shared_cauchy", n=500, signal=0.3, split=(0.05, 0.0), count="noise_share")[0] > 0.93


# --- the branch's final rule (E19-10, its summary of 29 Nov), measured on main's code (Claude) --------------------

def test_the_final_rule_keeps_the_true_mass_at_least_at_its_level():
    """Recorded with 2000 series in each of 32 cells (two to six readings, scalar and vector, signals 0 to
    5, the declared Gaussian and a shared Cauchy size): 0.956 to 0.999. The split depends on the readings
    and nothing proves this (the branch says so)."""
    assert final_rule_level("gaussian", (1, 2, 2), 1.5, n=300) > 0.94
    assert final_rule_level("shared_cauchy", (1,) * 6, 5.0, n=300) > 0.92
    assert final_rule_level("gaussian", (1, 1), 0.0, n=300) > 0.98


def test_the_splits_cost_falls_with_the_count():
    cost = [stats.norm.ppf(1 - final_split(c)[0] / 2) / 1.959963984540054 - 1 for c in (2, 6, 100)]
    assert cost == pytest.approx([0.0588, 0.0058, 0.0], abs=2e-4)


def test_under_the_final_rule_one_scalar_reading_keeps_every_mass():
    """5.5 +- 0.1 alone: one leftover direction, so nothing of the fluke is seen. T82 (4) gives that reading
    the bell (+- 0.196) and two agreeing readings +- 0.64, wider than one."""
    one = [NEAR_PAIR[0]]
    assert all(final_rule_kept(one, m) for m in (1e-6, 1.0, 5.5, 50.0, 1e6))
    assert 1.959964 * 0.1 == pytest.approx(0.196, abs=1e-3)


def test_under_the_final_rule_the_near_pair_and_six_readings_and_the_opposed_pair():
    masses = np.linspace(4.0, 7.0, 3001)
    (lo, hi), = spans_of(masses, np.array([final_rule_kept(list(NEAR_PAIR), m) for m in masses]))
    assert (lo, hi) == pytest.approx((4.713, 6.387), abs=3e-3)
    six = [scalar(x, 1.0, 0.1, 1e-6) for x in (5.5, 5.6, 5.52, 5.58, 5.47, 5.55)]
    (lo, hi), = spans_of(masses, np.array([final_rule_kept(six, m) for m in masses]))
    assert (lo, hi) == pytest.approx((5.4565, 5.617), abs=3e-3)
    assert not any(final_rule_kept(list(AGAINST), m) for m in LOG_MASSES[::6])     # no finite mass: (15) stands

