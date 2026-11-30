"""Deterministic checks for the continuously padded weighted angular comparison."""
import math

import numpy as np
import pytest
from scipy.stats import norm, t

from explore.e20_smooth_weighted_angle import SmoothWeightedAngle, _craig_bounds


VARIED = [(11., 10.), (10., 9.), (12., 8.)]


def test_craig_enclosure_agrees_with_cauchy_and_an_independent_gaussian_integral():
    cosines = np.cos(np.arange(128)*math.pi/(2*128))**2
    for s, p in ((.02, .7), (8., .01), (5., 2.)):
        lo, hi = _craig_bounds(s, [0., p, 0.], cosines)
        exact = (2/math.pi)*math.atan(math.sqrt(s/p))
        assert lo <= exact <= hi and hi-lo <= 1/128
    # Two equally weighted coordinates give chi-square(2) in the numerator.
    # Its survival at s*x² is exp(-s*x²/2) for X standard normal.
    lo, hi = _craig_bounds(3., [1., 1.], cosines)
    assert lo <= 1-1/math.sqrt(4) <= hi
    assert _craig_bounds(0., [0., 1.], cosines) == (0., 0.)


def test_smoothing_enlarges_both_sign_tails_of_the_same_weighted_quadratic():
    rule = SmoothWeightedAngle(VARIED[:2], bins=256)
    angle = math.atan(1.8)
    u, v = rule._coordinates(angle)
    g = np.column_stack((np.cos(np.arange(32000)*math.pi/16000),
                         np.sin(np.arange(32000)*math.pi/16000)))
    w = u*u/(1+u*u)
    observed_score = ((w*u)@v)**2/(w@(v*v))
    null_scores = (g@(w*u))**2/((g*g)@w)
    raw_up, raw_low = np.mean(null_scores >= observed_score), np.mean(null_scores <= observed_score)
    (up_lo, up_hi), (low_lo, low_hi) = rule.tail_bounds(angle)
    assert raw_up <= up_hi+.0001 and raw_low <= low_hi+.0001
    assert up_lo > 0 and low_lo > 0


def test_appending_an_exact_or_fading_row_recovers_both_conditional_tails_and_the_cut():
    base = SmoothWeightedAngle(VARIED, bins=128)
    exact = SmoothWeightedAngle([*VARIED, (0., 0.)], bins=128)
    fading = SmoothWeightedAngle([*VARIED, (1e-7, -1e-7)], bins=128)
    for mass in (0., .7, 1.75, 2., math.inf):
        theta = math.atan(mass)
        np.testing.assert_equal(exact.tail_bounds(theta), base.tail_bounds(theta))
        np.testing.assert_allclose(fading.tail_bounds(theta), base.tail_bounds(theta), atol=2e-13)
    bracket = base.bracket_cutoff(max_cells=512)
    assert exact.bracket_cutoff(max_cells=512) == bracket
    near = fading.bracket_cutoff(max_cells=512)
    assert abs(bracket.lower-near.lower) < 1e-10 and abs(bracket.upper-near.upper) < 1e-10
    rise = np.sum((base.force-1.75*base.acceleration)**2)/(1+1.75**2)-base.best
    assert rise < min(bracket.lower, near.lower)


def test_global_bracket_protects_both_decisions_on_the_original_varied_triple():
    rule = SmoothWeightedAngle(VARIED, bins=1024)
    bracket = rule.bracket_cutoff(max_cells=4096, tolerance=.03)
    def rise_at(m):
        return sum((rule.force-m*rule.acceleration)**2)/(1+m*m)-rule.best
    assert 29.10 < bracket.lower <= bracket.upper < 29.20
    assert rise_at(1.75) < bracket.lower <= bracket.upper < rise_at(2.)


@pytest.mark.parametrize("left,right", [(0., .4), (.26, .27), (.44, .440002), (.9, 1.02)])
def test_cell_bounds_enclose_independently_evaluated_objective_within_cell(left, right):
    rows = [(10., -3.), (10., -3.1), (.3, 2.1)]
    rule = SmoothWeightedAngle(rows, bins=96)
    _, upper = rule._cell(left, right)
    for theta in np.linspace(left, right, 9):
        u, v = rule._coordinates(theta)
        k = v@v
        (up, _), (low, _) = rule.tail_bounds(theta)
        share = rule._low_share(k)
        objective = (k-rule.best)*rule._weight(up, low, share, share)
        assert objective <= upper+1e-12


def test_equal_repeats_retain_a_finite_resolution_interval_and_a_single_row_stays_full():
    repeated = SmoothWeightedAngle([(10., 10.)]*3)
    bound = repeated.bracket_cutoff(max_cells=700)
    assert bound.upper == pytest.approx(norm.isf(.025)**2, abs=.02)
    single = SmoothWeightedAngle([(0., 0.), (10., 10.)])
    whole = single.bracket_cutoff()
    assert whole.lower == whole.upper == single.worst-single.best


def test_default_and_small_jitters_remain_covered_but_disagree_on_the_opposed_maximum():
    rows = [(10., -3.), (10., -3.1)]
    v = np.linalg.eigh(np.array(rows).T@np.array(rows))[1][:, 0]
    theta = math.atan(v[0]/v[1])
    for jitter, expected in ((1., True), (1e-12, False)):
        rule = SmoothWeightedAngle(rows, jitter=jitter, bins=1024)
        u, v = rule._coordinates(theta)
        k = v@v
        assert k == pytest.approx(rule.worst)
        (u_lo, u_hi), (l_lo, l_hi) = rule.tail_bounds(theta)
        share = rule._low_share(k)
        if expected:
            assert rule._weight(u_lo, l_lo, share, share) == 1.
        else:
            assert rule._weight(u_hi, l_hi, share, share) == 0.
            # This physical maximum is unique, hence a zero objective here
            # forces the supremum strictly below the maximum by compactness.
            assert rule.floor < rule.worst-rule.best


def test_strong_local_angular_edges_keep_the_student_coefficient_on_unequal_pushes():
    theta = .63
    direction = np.array([math.sin(theta), math.cos(theta)])
    across = np.array([direction[1], -direction[0]])
    q, residual = np.array([1., -1., 2.]), np.array([1., 1., 0.])
    strength = 3000
    rows = strength*q[:, None]*direction + residual[:, None]*across
    rule = SmoothWeightedAngle(rows, bins=1024)
    half = t.isf(.025, 2)  # transverse norm sqrt(2), M-1=2
    for sign in (-1, 1):
        for factor in (.97, 1.03):
            candidate = theta+sign*factor*half/(strength*np.linalg.norm(q))
            share = rule._low_share(rule._coordinates(candidate)[1]@rule._coordinates(candidate)[1])
            assert share == 0
            (lo, hi), _ = rule.tail_bounds(candidate)
            assert (lo > .05) if factor < 1 else (hi < .05)


@pytest.mark.parametrize("rows", [[], [(0., 0.)], [(1., 0.)]])
def test_zero_and_single_coordinate_pivots_have_no_angular_rejection(rows):
    rule = SmoothWeightedAngle(rows)
    assert rule.tail_bounds(.2) == ((1., 1.), (1., 1.))
    bracket = rule.bracket_cutoff()
    assert bracket.lower == bracket.upper
