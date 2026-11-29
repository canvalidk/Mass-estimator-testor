"""A fluke size for each reading (T75 (8) to (10); problems/O14.md, 29 Nov).

Harvested 29 Nov 2026 from the exploration branch `explore/e18-door-b-spherical` (24 Nov; its E18-1 and
E18-2) and checked here through `tools/own_fluke_sizes.py`, written from main's curve and reading
geometry; nothing is imported from the branch. The farthest-reading and sum rules, the exact form of the
three-point count and the three demands on 5.5, 5.6 and 5, 6 are Claude's. Measurements and checks; no rule
is adopted.
"""
import math
import sys
from pathlib import Path

import pytest
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from own_fluke_sizes import (                              # noqa: E402
    WEIGHTS, bell_under_three_point, closest_rule, example, farthest_rule, least_of, least_rejection, level,
    sum_rule, turned_score,
)


# --- E18-1: counting ------------------------------------------------------------------------------------------

def test_no_test_can_reject_anything_on_four_scalar_readings_with_a_size_each():
    """Given the errors' sizes the sign patterns are equally likely, so a test that rejects any one set of
    readings has at least 1/2^n to answer for: above 5% up to four readings, and up to five for a test that
    treats the two signs alike."""
    assert least_rejection(4) > 0.05 > least_rejection(5)
    assert least_rejection(5, two_sided=True) > 0.05 > least_rejection(6, two_sided=True)
    assert least_rejection(2) == 0.25


def test_the_bell_with_the_declared_variance_exact_and_another_shape():
    """Exact count. The branch quotes 0.742, 0.768, 0.780, 0.785 from simulation."""
    got = [bell_under_three_point(n) for n in (1, 2, 10, 50)]
    assert got == pytest.approx([0.7423, 0.7672, 0.7824, 0.7850], abs=2e-4)


# --- E18-1: two direct readings, variances exact, shape free ----------------------------------------------------

def test_the_closest_reading_rule_gives_one_interval_on_the_near_pair_and_two_islands_on_the_far_pair():
    (lo, hi), = closest_rule((5.5, 5.6), 0.1)
    assert (lo, hi) == pytest.approx((5.289, 5.811), abs=1e-3)
    first, second = closest_rule((5.0, 6.0), 0.1)
    assert first == pytest.approx((4.789, 5.211), abs=1e-3) and second == pytest.approx((5.789, 6.211), abs=1e-3)
    assert not first[0] <= 5.5 <= first[1] and not second[0] <= 5.5 <= second[1]


def test_two_other_rules_of_the_same_standing_give_the_far_pair_less_and_nothing():
    """Claude's. Each keeps the true mass in 95% of series whatever the errors' shape. The farthest-reading
    rule gives 5 and 6 a narrower set than 5.5 and 5.6; the sum rule gives 5 and 6 no mass at all."""
    (lo, hi), = farthest_rule((5.5, 5.6), 0.1)
    (lo_far, hi_far), = farthest_rule((5.0, 6.0), 0.1)
    assert (lo, hi) == pytest.approx((4.968, 6.132), abs=1e-3) and (lo_far, hi_far) == pytest.approx((5.368, 5.632), abs=1e-3)
    assert hi_far - lo_far < hi - lo
    assert sum_rule((5.0, 6.0), 0.1) == [] and sum_rule((5.5, 5.6), 0.1)[0] == pytest.approx((5.106, 5.994), abs=1e-3)


@pytest.mark.parametrize("draw", ["gaussian", "three_point"])
def test_the_three_rules_keep_the_true_mass_under_two_shapes(draw):
    import numpy as np
    rng = np.random.default_rng(4)
    n = 4000
    if draw == "gaussian":
        e = rng.normal(size=(n, 2))
    else:                                                  # variance exactly 1: 0, or plus or minus 3
        e = rng.choice([-3.0, 0.0, 3.0], p=[1 / 18, 8 / 9, 1 / 18], size=(n, 2))
    inside = lambda runs: any(a <= 0.0 <= b for a, b in runs)
    for rule in (closest_rule, farthest_rule, sum_rule):
        kept = np.mean([inside(rule((a, b), 1.0)) for a, b in e])
        assert kept >= 0.95


# --- E18-2: every weight on a reading's leftover length gives an exact test, and they disagree ------------------

@pytest.mark.parametrize("name", list(WEIGHTS))
def test_the_turned_score_holds_its_level_with_a_cauchy_size_for_each_reading(name):
    """Recorded with 600 series: 0.940 to 0.955 for the three weights, with a signal and on noise alone,
    where Student's test with one shared size keeps 0.71 to 0.90 (T82 (10))."""
    assert level(WEIGHTS[name], n=300) == pytest.approx(0.95, abs=0.035)


def test_on_ten_readings_that_agree_and_one_that_does_not_the_weights_disagree():
    """The branch's example, rebuilt from its seed. The curve's least is at 13.78. With no weight that mass
    and 6.5 are kept and 25 is rejected; with a weight that falls with the leftover's length 5 and 25 are kept
    and 6.5 and 13.78, the curve's least, are rejected; with the direction alone all four are kept."""
    data = example()
    point, _ = least_of(data)
    assert point == pytest.approx(13.78, abs=0.02)
    p = {name: [turned_score(data, m, w, draws=1999, seed=18) for m in (5.0, 6.5, point, 25.0)] for name, w in WEIGHTS.items()}
    assert p["none"][1] > 0.25 and p["none"][2] > 0.99 and p["none"][3] < 0.04
    assert p["falling"][0] > 0.5 and p["falling"][1] < 0.01 and p["falling"][2] < 0.05 < p["falling"][3]
    assert min(p["direction_only"]) > 0.2


# --- what three demands give on the two scenes (Claude; R-2026-11-29-1) ---------------------------------------------

def test_the_three_demands_on_the_near_and_far_pairs():
    """Right at its level on average over series: the bell, +- 0.139 on both pairs. Right given the size of
    the series' fluke, at every size: Student's test, +- 0.64 and +- 6.4. Right given the size of each
    reading's fluke, at every size: with two readings nothing can be rejected, so every mass."""
    combined = 0.1 / math.sqrt(2.0)
    assert 1.959964 * combined == pytest.approx(0.139, abs=1e-3)
    t = stats.t.ppf(0.975, 1)
    for gap, half in ((0.1, 0.635), (1.0, 6.35)):
        w = gap / (math.sqrt(2.0) * 0.1)                   # the leftover's root, in sigma
        assert t * w * combined == pytest.approx(half, rel=2e-3)
    assert least_rejection(2) > 0.05
