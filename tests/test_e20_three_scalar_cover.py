"""Fixed-slot, physical-endpoint and contraction checks for the triangle cover."""
import math

import numpy as np
import pytest
from scipy.stats import beta, chi2

from explore.e20_heterogeneous_determinant import determinant_rise_set
from explore.e20_determinant_tail import conditional_determinant_tail
from explore.e20_three_scalar_cover import three_scalar_cost_cap


IDENTITY = np.eye(2)
COV = np.array([IDENTITY, [[1., -.4], [-.4, .8]], [[2., .3], [.3, .6]]])


def raw_cost(mass, force, acceleration, covariances):
    normal = np.array([1., -mass])
    raw = np.asarray(force) - mass * np.asarray(acceleration)
    return float(sum(raw**2 / (normal @ covariances @ normal)))


@pytest.mark.parametrize("row,wanted", [
    ((1., 1.), 1.),       # Physical endpoint at infinity
    ((1., .25), .5),      # Physical endpoint at zero
    ((1., -1.), 16/7),    # Interior normal parallel to C^{-1}x
    ((0., 0.), 0.),
])
def test_single_correlated_row_uses_actual_physical_maximum(row, wanted):
    covs = np.array([[[2., .5], [.5, 1.]], IDENTITY, IDENTITY])
    assert three_scalar_cost_cap([row[0], 0, 0], [row[1], 0, 0], covs) == pytest.approx(wanted)


def test_full_pair_is_clipped_to_pair_maximum_before_pooling():
    # Each active individual maximum is 1. Their sum of residuals is
    # identically 1 because these two unit rows are perpendicular.
    assert three_scalar_cost_cap([1., 0., 0.], [0., 1., 0.], [IDENTITY]*3) == 1.


def test_zero_slot_preserves_pair_at_its_assigned_share_with_continuous_fading():
    force, acceleration = [20., 20.], [10., 10.]
    pair = determinant_rise_set(force, acceleration, COV[:2], alpha=.05/3, preserve_common=True)
    absolute = pair.physical_minimum + pair.rise_allowance
    assert three_scalar_cost_cap([*force, 0.], [*acceleration, 0.], COV) == absolute
    # On this third reading the largest physical singleton cost is e²/2.
    # The unchanged pair and this singleton give an explicit upper cover.
    for e in (.01, .001, .0001):
        padded = three_scalar_cost_cap([*force, e], [*acceleration, e/2], COV)
        assert padded == pytest.approx(absolute + e**2 / 2, abs=2e-13)

    two_slot = determinant_rise_set(force, acceleration, COV[:2], alpha=.05, preserve_common=True)
    assert absolute == pytest.approx(chi2.isf(.05/3, 1))
    assert two_slot.rise_allowance == pytest.approx(chi2.isf(.05, 1))
    assert 5.73 < absolute < 5.74 and 3.84 < two_slot.rise_allowance < 3.85


def test_half_triangle_beats_every_singleton_cover_on_three_strong_agreeing_rows():
    a = np.array([100., 75., -50.])
    cutoff = three_scalar_cost_cap(2*a, a, COV)
    pair_floor = chi2.isf(.05/3, 1)
    assert cutoff == pytest.approx(1.5 * pair_floor)
    assert cutoff < min((2*a)**2 / COV[:, 0, 0])
    assert raw_cost(2., 2*a, a, COV) == 0.


def test_pair_plus_singleton_wins_on_correlated_unequal_instruments():
    force = np.array([30., 15., -22.])
    accel = np.array([15., 7.25, -11.1])
    pair = [0, 2]
    retained = determinant_rise_set(force[pair], accel[pair], COV[pair],
                                    alpha=.05/3, preserve_common=True)
    # The omitted middle row has its most expensive physical fit at mass zero.
    expected = retained.physical_minimum + retained.rise_allowance + 15.**2
    cap = three_scalar_cost_cap(force, accel, COV)
    assert cap == pytest.approx(expected, abs=1e-9)
    assert raw_cost(2., force, accel, COV) < cap < raw_cost(0., force, accel, COV)
    order = [2, 0, 1]
    assert three_scalar_cost_cap(force[order], accel[order], COV[order]) == pytest.approx(cap)


def test_growing_signals_with_fixed_errors_allow_a_bounded_absolute_cost():
    for strength in (50., 1000.):
        f = np.array([2*strength + .25, 1.5*strength - .3, -strength + .2])
        a = np.array([strength - .1, .75*strength + .125, -.5*strength + .1])
        cap = three_scalar_cost_cap(f, a, COV)
        assert raw_cost(2., f, a, COV) < cap < 550
        # The first scalar alone excludes farther trial angles. At both
        # bracket masses its individual cost already exceeds the whole cap.
        for sign in (-1, 1):
            angle = math.atan(2.) + sign*12/strength
            assert raw_cost(math.tan(angle), f[:1], a[:1], COV[:1]) > cap


def test_bad_covariance_is_rejected_even_on_an_empty_slot():
    with pytest.raises(ValueError, match="positive definite"):
        three_scalar_cost_cap([20, 20, 0], [10, 10, 0], [IDENTITY, IDENTITY, np.zeros((2, 2))])


def test_wrong_number_of_slots_is_rejected():
    with pytest.raises(ValueError, match="three scalar"):
        three_scalar_cost_cap([1, 1], [1, 1], [IDENTITY]*2)


def test_global_absolute_hill_keeps_two_row_cutoff_after_padding():
    h = .0125
    assert beta.sf(1-h, 1.5, 1.5) < h
    assert beta.sf(1-h, 1., 1.) == pytest.approx(h)
    for f, a in [([100., 5.], [100., 0.]), ([100., 5., 0.], [100., 0., 0.])]:
        energy = np.dot(f, f) + np.dot(a, a)
        assert np.dot(f, f) / energy == pytest.approx(10025/20025)
        assert np.dot(f, f) < (1-h)*energy


def test_zero_fitted_coordinate_gives_actual_jump_in_weighted_angular_check():
    # At mass zero U is (100,0,0), so every U_i² U_j² weight vanishes.
    # At every positive mass near zero the first two fitted coordinates
    # are nonzero. Only their pair has weight on the padded experiment.
    expected = 2*math.atan(.05)/math.pi
    assert expected < .0375
    for mass in (0., 1e-9):
        lo, hi = conditional_determinant_tail([100., 5.], [100., 0.], [IDENTITY]*2, mass)
        assert lo == pytest.approx(expected, abs=2e-9)
        assert hi == pytest.approx(expected, abs=2e-9)


def test_fading_third_reading_switches_the_only_weighted_pair():
    old = conditional_determinant_tail([1., 1.], [0., 1.], [IDENTITY]*2, 0.)
    np.testing.assert_allclose(old, (.5, .5), atol=2e-12)
    for fading in (.01, .0001):
        # The nonzero fitted coordinates now belong to rows two and three.
        only_pair = conditional_determinant_tail([1., 0.], [1., fading], [IDENTITY]*2, 0.)
        expected = 2*math.atan(fading)/math.pi
        np.testing.assert_allclose(only_pair, (expected, expected), atol=2e-12)
