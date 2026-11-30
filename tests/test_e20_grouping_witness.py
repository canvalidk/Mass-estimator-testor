"""A scalar grouping collision for the actual ours36 state and the repaired mass set."""
import math
from itertools import combinations

import numpy as np
import pytest
from scipy.stats import chi2

from explore.e20_fractional_rise import fractional_log_odds
from explore.e20_transverse_rise import three_scalar_rise_set, transverse_rise_set
from met.ours36 import State, scalar


# Columns are (force, acceleration). All entries are exact dyadics.
FIRST = np.array([[11.5, 8.5], [3.5, 8.5]])
SECOND = FIRST[:, ::-1]
APPENDED = np.array([11.5, 8.5])
COVARIANCE = np.eye(2)


def build_state(rows, grid=361):
    return State.from_readings([scalar(f, a, 1., 1.) for f, a in rows], grid=grid)


def test_two_blocks_have_identical_continuous_five_piece_state():
    # For the unit instrument, with n=(cos(phi),-sin(phi)) and
    # u=(sin(phi),cos(phi)), K=n'Gn, S=n'Gu, C=u'Gu.
    # Identical dyadic Gram matrices establish equality over the whole arc.
    for block in (FIRST, SECOND):
        np.testing.assert_array_equal(block.T @ block, [[144.5, 127.5], [127.5, 144.5]])
        np.testing.assert_array_equal(np.sum(block**2, axis=1), [204.5, 84.5])
    left, right = build_state(FIRST), build_state(SECOND)
    assert left.E == right.E and left.M_eff == right.M_eff
    for name in ("K", "S", "C"):
        np.testing.assert_allclose(getattr(left, name), getattr(right, name), rtol=0, atol=2e-13)
    # The endpoint-only representation is exactly equal even in floating point.
    assert build_state(FIRST, 2) == build_state(SECOND, 2)


def test_orthogonal_mixing_maps_the_two_blocks_with_the_third_reading_fixed():
    # Work with integers so both the transformation and its invariants are exact.
    numerator = np.array([[8, 15], [15, -8]])
    np.testing.assert_array_equal(numerator.T @ numerator, 17**2*np.eye(2, dtype=int))
    np.testing.assert_array_equal(numerator @ (2*FIRST).astype(int), 17*(2*SECOND).astype(int))
    extended = np.array([[8, 15, 0], [15, -8, 0], [0, 0, 17]])
    a = (2*np.vstack((FIRST, APPENDED))).astype(int)
    b = (2*np.vstack((SECOND, APPENDED))).astype(int)
    np.testing.assert_array_equal(extended @ a, 17*b)


def test_same_trial_mixing_turns_padding_into_two_strong_confirming_pushes():
    def report(strengths):
        values = np.asarray(strengths, dtype=float)
        return transverse_rise_set(values, values, COVARIANCE, reading_dimensions=(1, 1),
                                   precision="conditional-rise").intervals

    widths = []
    for scale in [1, 10, 100]:
        assert report([17*scale, 0]) == ((0., math.inf),)
        intervals = report([8*scale, 15*scale])
        (lo, hi), = intervals
        assert lo < 1 < hi
        widths.append(hi-lo)
        if scale == 10:
            np.testing.assert_allclose(intervals, [(0.9838265635889019, 1.0164393166536358)])
    assert widths[2] < widths[1] < widths[0]


def test_mixing_a_single_noise_reading_into_two_confirmations_misses_the_95_percent_level():
    # True mass 1, zero push, unit covariance, radius 10. Enforcing the row
    # symmetry would report the actual pair interval on these artificial rows.
    radius = 10.
    factors = np.array([8., 15.])/17
    r = np.prod(-np.expm1(-.5*(radius*factors)**2))
    gaussian_floor = chi2.isf(.05, 1)/r
    half_angle = math.asin(math.sqrt(gaussian_floor)/radius)
    assert 2*half_angle/math.pi == pytest.approx(0.12558916912554774)
    assert radius**2/2 > gaussian_floor  # every opposite-sign ratio rejects

    angles = list((np.arange(72)+.5)*2*math.pi/72)
    for sign in (-1, 1):
        for offset in (-1e-6, 1e-6):
            angles.append(math.pi/4 + sign*(half_angle+offset))
    for theta in angles:
        force, acceleration = radius*math.cos(theta), radius*math.sin(theta)
        report = transverse_rise_set(factors*force, factors*acceleration, COVARIANCE,
                                     reading_dimensions=(1, 1), precision="conditional-rise")
        kept = any(lo <= 1 <= hi for lo, hi in report.intervals)
        folded_angle = (theta-math.pi/4+math.pi/2) % math.pi - math.pi/2
        assert kept == (abs(folded_angle) < half_angle)


def test_adding_one_identical_reading_or_grouping_raw_readings_preserves_state_collision():
    continuation = build_state([APPENDED])
    grouped = []
    for block in (FIRST, SECOND):
        separate = build_state(block).combine(continuation)
        joint = build_state(np.vstack([block, APPENDED]))
        assert separate == joint
        grouped.append(separate)
    for name in ("K", "S", "C"):
        np.testing.assert_allclose(getattr(grouped[0], name), getattr(grouped[1], name),
                                   rtol=0, atol=2e-13)
    assert grouped[0].E == grouped[1].E and grouped[0].M_eff == grouped[1].M_eff
    first = transverse_rise_set(*FIRST.T, COVARIANCE, reading_dimensions=(1, 1),
                                precision="conditional-rise")
    second = transverse_rise_set(*SECOND.T, COVARIANCE, reading_dimensions=(1, 1),
                                 precision="conditional-rise")
    np.testing.assert_allclose(first.intervals, second.intervals)
    assert first.rise_allowance == pytest.approx(second.rise_allowance)


@pytest.mark.parametrize("tau", [.01, .1, .5, .9, .99])
def test_same_state_and_same_continuation_give_distinct_repaired_sets(tau):
    a = np.vstack([FIRST, APPENDED])
    b = np.vstack([SECOND, APPENDED])
    left = three_scalar_rise_set(*a.T, [COVARIANCE]*3, tau=tau)
    right = three_scalar_rise_set(*b.T, [COVARIANCE]*3, tau=tau)
    assert left.physical_minimum == right.physical_minimum == pytest.approx(19.5110013664028)
    assert left.rise_allowance == pytest.approx(chi2.isf(.05, 1))
    np.testing.assert_allclose(left.intervals, [(0.94956476594, 1.37983404873)])
    assert right.intervals == ((0., math.inf),)
    assert sum((a[:, 0] - 2*a[:, 1])**2)/5 == sum((b[:, 0] - 2*b[:, 1])**2)/5 == 48.55


def test_uniform_bounds_for_the_all_allocations_witness():
    # At identical instrument shapes every pair receives a positive share
    # for all 0<tau<1. On the left a repeated row annihilates its strip.
    a = np.vstack([FIRST, APPENDED])
    b = np.vstack([SECOND, APPENDED])
    energy = np.sum(a**2)
    assert energy == np.sum(b**2) == 493.5
    ham = 2*min(APPENDED**2)
    assert ham == 144.5
    assert energy*math.exp(-ham/2) < 1e-28
    assert energy*math.exp(-84.5/2) < 1e-15  # maximum of all boundary safeguards
    # On the right, no physical mass can fail any matched pair's reference
    # at any share <=.05. KH<=Eij²/4 controls the conditional determinant;
    # s*lambda_max=Pij² controls the global scatter statistic.
    determinants, totals = [], []
    for x, y in combinations(b, 2):
        determinants.append(abs(x[0]*y[1]-x[1]*y[0]))
        totals.append(x@x+y@y)
    assert min(determinants) == 32 and max(totals) == 409
    assert 2/math.pi*math.asin(2*32/409) > .05
    assert (409/32)**2 < math.exp(fractional_log_odds(2, .05))
    # The three-row transverse and sphere-projection bounds likewise allow
    # the full cost range on B, uniformly over the allocation.
    assert np.linalg.eigvalsh(b.T @ b)[0] > 19
    assert 19*math.exp(fractional_log_odds(3, .05)) > energy
    assert .05*energy < min(determinants)


@pytest.mark.parametrize("tau", [.1, .5, .9])
def test_the_discrepancy_persists_without_duplicating_a_reading(tau):
    continuation = APPENDED + np.array([0., 1/8192])
    results = []
    for block in (FIRST, SECOND):
        data = np.vstack([block, continuation])
        assert all(x[0]*y[1] != x[1]*y[0] for x, y in combinations(data, 2))
        results.append(three_scalar_rise_set(*data.T, [COVARIANCE]*3, tau=tau))
    assert results[0].intervals[0][1] < 1.4
    assert results[1].intervals == ((0., math.inf),)
