"""What success means, measured (T88; R-2026-12-02-3, R-2026-12-02-4).

Claude's, 2 Dec 2026. Can's test of a method: pick a true mass, simulate the forces and accelerations that give
rise to it, add errors dictated by the sigmas, and ask of each series whether the true mass is in the kept set.
The share is to be the stated level, neither under nor over, at every push. `tools/success_test.py` scores six
rules on that test; these are its small versions, with seeds, and the checks that its rules are the code in `met/`.
"""
import math
import sys
from pathlib import Path

import numpy as np
import pytest

from met.conditional_lr import conditional_test
from met.full import isotropic as full_isotropic
from met.ours37 import isotropic, ours37
from met.ours37d import ours37d

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from success_test import arc_grid, by_leftover, conditional_p, draw, keeps, read, score, verdict      # noqa: E402

MID = math.pi / 4


def _shares(seed, rules, N, push, nsim=6000):
    return score(np.random.default_rng(seed), rules, N, 3, MID, push, nsim, draws=199)[0]


def test_the_two_ours37_rules_written_in_the_tool_are_the_rules_in_met():
    rng = np.random.default_rng(2026120240)
    for _ in range(40):
        N, d = int(rng.integers(2, 5)), int(rng.integers(1, 4))
        phi0 = float(rng.choice([0.0, 0.2, MID, 1.3, math.pi / 2]))
        F, a = draw(rng, 1, N, d, phi0, float(rng.choice([0.0, 3.0, 8.0, 20.0, 60.0, 200.0])))
        st = read(F, a)
        readings = [isotropic(list(F[0, i]), list(a[0, i]), 1.0, 1.0) for i in range(N)]
        truth = math.inf if phi0 >= math.pi / 2 else math.tan(phi0)
        for rule, code in (("ours37c", ours37), ("ours37d", ours37d)):
            inside = any(lo <= truth <= hi for lo, hi in code(readings)["intervals"])
            assert inside == bool(keeps(rule, st, phi0)[0]), (rule, N, d, phi0)


@pytest.mark.parametrize("N, phi0, push, mass", [(2, MID, 5.0, 1.7), (3, 0.3, 2.0, 1.2), (4, 1.2, 0.0, 0.2),
                                                 (2, MID, 30.0, 1.12), (3, 1.0, 8.0, 2.4)])
def test_the_conditional_rule_written_in_the_tool_is_met_conditional_lr(N, phi0, push, mass):
    """Both p-values are sampled (3999 and 20000 draws); they agree to sampling error."""
    F, a = draw(np.random.default_rng(2026120241 + N), 1, N, 3, phi0, push)
    readings = [full_isotropic(F[0, i], a[0, i], 1.0, 1.0) for i in range(N)]
    reference = conditional_test(readings, mass, null="gaussian", domain="positive", draws=3999, seed=1)["p_value"]
    here = float(conditional_p(read(F, a), math.atan(mass), np.random.default_rng(5), draws=20000)[0])
    assert here == pytest.approx(reference, abs=0.03)


def test_a_cut_of_the_rise_by_a_fixed_recipe_falls_under_the_level_when_the_push_is_weak():
    """40,000 series: 0.780 and 0.802 on two readings at push 0.5; 0.460 and 0.434 on ten."""
    two, ten = _shares(1, ("fixed", "student"), 2, 0.5), _shares(2, ("fixed", "student"), 10, 0.5)
    assert 0.74 < two["fixed"] < 0.82 and 0.76 < two["student"] < 0.84
    assert 0.42 < ten["fixed"] < 0.50 and 0.40 < ten["student"] < 0.48
    strong = _shares(3, ("fixed", "student"), 2, 100.0)
    assert verdict(strong["fixed"], 6000, sds=3.5) == "at" and verdict(strong["student"], 6000, sds=3.5) == "at"


@pytest.mark.parametrize("N, push", [(2, 0.0), (2, 2.0), (10, 0.5), (10, 30.0), (2, 100.0)])
def test_the_conditional_cut_and_the_scale_free_score_are_at_the_level_at_every_push(N, push):
    """40,000 series, 54 cells: 0.9471 to 0.9527 and 0.9472 to 0.9519, every cell within sampling error of 0.95."""
    got = _shares(10 + N + int(push), ("conditional", "scale_free"), N, push)
    assert verdict(got["conditional"], 6000, sds=3.5) == "at"
    assert verdict(got["scale_free"], 6000, sds=3.5) == "at"


@pytest.mark.xfail(strict=True, reason="R-2026-12-02-4 asks for the stated 0.95, not more: ours37c keeps the true "
                   "mass in 0.994 of series at push 10 and in 0.978 at push 1000 (two 3D readings, 40,000 series)")
def test_ours37c_keeps_the_true_mass_at_the_stated_level_and_not_more():
    for seed, push in ((21, 10.0), (22, 1000.0)):
        assert verdict(_shares(seed, ("ours37c",), 2, push)["ours37c"], 6000) == "at"


def test_without_the_floor_the_strongest_pushes_are_at_the_level():
    """40,000 series at push 1000: d 0.9510 and c 0.9780 on two readings; d 0.9511 and c 0.9628 on ten."""
    for seed, N in ((31, 2), (32, 10)):
        got = _shares(seed, ("ours37c", "ours37d"), N, 1000.0, nsim=20000)
        assert verdict(got["ours37d"], 20000, sds=3.5) == "at"
        assert verdict(got["ours37c"], 20000) == "over"


@pytest.mark.xfail(strict=True, reason="R-2026-12-02-4 asks for the stated 0.95, not more: without the floor "
                   "ours37d still keeps the true mass in 0.9997 of series at push 0.5 and 0.987 at push 10 (two 3D "
                   "readings, 40,000 series); the allowance does it")
def test_ours37d_keeps_the_true_mass_at_the_stated_level_and_not_more_at_every_push():
    for seed, push in ((41, 0.5), (42, 10.0)):
        assert verdict(_shares(seed, ("ours37d",), 2, push)["ours37d"], 6000) == "at"


def test_what_else_is_kept_at_a_middling_push():
    """1500 series at push 10, two readings: conditional 0.259, scale-free 0.349, ours37d 0.744 of the arc."""
    rules = ("conditional", "scale_free", "ours37d")
    _, other = score(np.random.default_rng(51), rules, 2, 3, MID, 10.0, 200, arc=500, draws=199)
    assert other["conditional"] < other["scale_free"] < other["ours37d"]
    assert other["conditional"] == pytest.approx(0.26, abs=0.04)
    assert other["scale_free"] == pytest.approx(0.35, abs=0.05)
    assert other["ours37d"] == pytest.approx(0.75, abs=0.05)


def test_at_no_push_a_rule_at_the_level_leaves_each_mass_out_of_one_series_in_twenty():
    """Where the readings carry nothing about the mass, "the stated level and not more" still asks that the true
    mass be left out of one series in twenty, and then so is every other mass. ours37 keeps every mass there."""
    kept, other = score(np.random.default_rng(61), ("conditional", "ours37d"), 2, 3, MID, 0.0, 4000, arc=400, draws=199)
    assert verdict(kept["conditional"], 4000, sds=3.5) == "at"
    assert other["conditional"] == pytest.approx(0.95, abs=0.02)
    assert kept["ours37d"] > 0.995 and other["ours37d"] > 0.995


def test_by_how_well_the_readings_agree_only_the_conditional_cut_is_at_the_level_in_every_fifth():
    """40,000 series at push 30, two readings, the fifths that agree best first: conditional 0.950, 0.949, 0.950,
    0.949, 0.954; scale-free 0.823, 0.948, 0.982, 0.996, 1.000. Both are at the level over all series."""
    fifths = by_leftover(np.random.default_rng(71), ("conditional", "scale_free"), 2, 3, MID, 30.0, 20000, draws=199)
    assert all(verdict(x, 4000, sds=3.5) == "at" for x in fifths["conditional"])
    assert fifths["scale_free"][0] < 0.86 and fifths["scale_free"][-1] > 0.995
    assert fifths["scale_free"] == sorted(fifths["scale_free"])
    assert verdict(float(np.mean(fifths["scale_free"])), 20000, sds=3.5) == "at"


def test_the_scale_free_score_keeps_the_mass_where_the_curve_is_highest_and_not_where_it_is_least():
    """Its statistic is the curve's slope, which is zero at the worst mass as at the best. Readings with the force
    against the acceleration put the curve's greatest value inside the positive masses and its least at an end: the
    score keeps a sliver at the worst mass and neither end. A rule that cuts the rise keeps a mass only with every
    mass that fits better."""
    rng = np.random.default_rng(81)
    a = np.array([[[20.0, 0.0, 0.0], [20.0, 0.0, 0.0]]]) + rng.normal(size=(1, 2, 3))
    st = read(-a + rng.normal(size=(1, 2, 3)), a)
    angles = np.linspace(0.0, 0.5 * math.pi, 20001)
    heights = np.array([st.curve(t)[0] for t in angles])
    worst, best = float(angles[np.argmax(heights)]), float(angles[np.argmin(heights)])
    assert 0.1 < worst < 0.5 * math.pi - 0.1 and best in (0.0, 0.5 * math.pi)
    assert bool(keeps("scale_free", st, worst)[0])
    assert not bool(keeps("scale_free", st, 0.0)[0]) and not bool(keeps("scale_free", st, 0.5 * math.pi)[0])
    for rule in ("conditional", "ours37c", "ours37d"):
        assert bool(keeps(rule, st, best, rng)[0])


def test_the_verdict_and_the_grid():
    assert [verdict(x, 40000) for x in (0.9460, 0.9480, 0.9520, 0.9540)] == ["under", "at", "at", "over"]
    for push in (0.0, 5.0, 300.0):
        angles, weights = arc_grid(MID, push)
        assert angles[0] == 0.0 and angles[-1] == pytest.approx(0.5 * math.pi) and np.all(np.diff(angles) > 0)
        assert weights.sum() == pytest.approx(1.0) and np.any(np.isclose(angles, MID))
