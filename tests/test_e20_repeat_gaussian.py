"""Conditional Gaussian laws and identifiable mass lines for a repeated scalar pair."""
from fractions import Fraction as F
import math

import numpy as np
import pytest
from scipy.special import ndtr
from scipy.stats import norm

from explore.e20_repeat_gaussian import (
    GaussianRepeatPair, central_normal_cut, ours36_with_gaussian_repeat_guard,
)
from met.ours36 import State, scalar


I = ((1, 0), (0, 1))
UNEQUAL = ((4, 0), (0, 1))


def test_orthogonal_coordinates_for_correlated_noncommuting_covariances():
    c1 = np.array([[3, 1], [1, 2]])
    c2 = np.array([[4, -1], [-1, 2]])
    pair = GaussianRepeatPair(c1, c2)
    # W(C1+C2)-C2 is exactly Cov(Z,D); Gaussianity gives independence.
    np.testing.assert_array_equal(pair.weight @ (c1+c2), c2)
    w, complement = pair.weight, np.eye(2, dtype=int)-pair.weight
    np.testing.assert_array_equal(pair.center_covariance, w@c1@w.T + complement@c2@complement.T)
    z, d = pair.components((2, 5), (4, -2))
    np.testing.assert_array_equal(z - w@d, (4, -2))
    np.testing.assert_array_equal(z + complement@d, (2, 5))


def test_two_different_true_masses_have_exactly_the_same_conditional_center():
    pair = GaussianRepeatPair(I, UNEQUAL)
    np.testing.assert_array_equal(pair.weight, [[F(4, 5), 0], [0, F(1, 2)]])
    np.testing.assert_array_equal(pair.center_covariance, [[F(4, 5), 0], [0, F(1, 2)]])
    # mass 1 with pushes 20 and 10; mass 6/5 with two pushes of 15
    first_center, first_difference = pair.components((20, 20), (10, 10))
    other_center, other_difference = pair.components((18, 15), (18, 15))
    np.testing.assert_array_equal(first_center, (18, 15))
    np.testing.assert_array_equal(other_center, first_center)
    # The law of Z is identical in every positive-probability D-band.
    # The probability of actually observing such a band can differ greatly.
    h = .01
    null_probability = pair.band_probability(other_difference, h)
    assert null_probability == pytest.approx(-math.expm1(-h*h/2))
    assert 3.1e-20 < pair.band_probability(first_difference, h) < 3.2e-20
    variation = pair.band_tv_bound(first_difference, other_difference, h)
    assert variation == pytest.approx(math.tanh(.05*math.sqrt(.7)))
    assert 1-2*.05-variation > .858


def test_finite_band_tv_bound_against_normalized_truncated_densities():
    # In whitened polar coordinates the two truncated densities differ by
    # an exponential tilt along the contrast mean, which is along the x-axis here.
    pair = GaussianRepeatPair(I, I)
    h = .8
    displacement = .7
    roots, weights = np.polynomial.legendre.leggauss(100)
    radii = h*(roots+1)/2
    angles = 2*math.pi*np.arange(512)/512
    base = np.broadcast_to((weights*radii*np.exp(-radii*radii/2))[:, None],
                           (len(radii), len(angles)))
    tilted = base*np.exp(displacement*radii[:, None]*np.cos(angles))
    tv = .5*np.abs(base/base.sum() - tilted/tilted.sum()).sum()
    bound = pair.band_tv_bound((math.sqrt(2)*displacement, 0), (0, 0), h)
    assert .10 < tv < bound < .28
    assert pair.band_tv_bound((0, 2), (0, 2), h) == 0


@pytest.mark.parametrize("mass", [0, F(3, 7), 1, 2, math.inf])
def test_proportional_covariances_remove_the_unrestricted_push_bias(mass):
    pair = GaussianRepeatPair(((4, 1), (1, 2)), ((12, 3), (3, 6)))
    assert pair.residual_geometry(mass)[2] == 0
    assert pair.central_cut(mass) == pytest.approx(norm.isf(.025))


def test_a_nonproportional_pair_can_still_have_a_physical_exceptional_line():
    pair = GaussianRepeatPair(I, ((2, 1), (1, 2)))
    assert pair.residual_geometry(1)[2] == 0
    assert pair.central_cut(1) == pytest.approx(norm.isf(.025))
    assert pair.residual_geometry(2)[2] != 0
    assert pair.central_cut(2) == math.inf
    assert pair.accepts((2, 1), (4, 3), 2)


@pytest.mark.parametrize("alpha,bias", [(.05, 0), (.05, .4), (.05, 10), (.8, .25), (1e-50, 2)])
def test_bounded_push_quantile_is_sharp_for_the_worst_signed_bias(alpha, bias):
    c = central_normal_cut(bias, alpha)
    tail = lambda cut, b: ndtr(-cut+b) + ndtr(-cut-b)
    assert tail(c, bias) == pytest.approx(alpha, rel=1e-11, abs=0)
    assert tail(c, -bias) == pytest.approx(alpha, rel=1e-11, abs=0)
    assert tail(c, bias/2) <= alpha*(1+1e-12)
    assert tail(c-.001, bias) > alpha


def test_false_equal_push_declaration_misses_mass_one_in_the_repeat_band():
    pair = GaussianRepeatPair(I, UNEQUAL)
    # Conditional on any band, the residual under world A above has
    # mean 3 and variance 1.3. Assuming zero push difference gives about 25% coverage.
    n, variance, response = pair.residual_geometry(1)
    assert variance == F(13, 10) and response == F(3, 10)
    assert tuple(n) == (1, -1)
    bias = 10*float(response)/math.sqrt(float(variance))
    c = pair.central_cut(1, 0)
    assert .24 < ndtr(c-bias) - ndtr(-c-bias) < .26
    c = pair.central_cut(1, 10)
    assert ndtr(c-bias)-ndtr(-c-bias) == pytest.approx(.95)
    assert pair.accepts((18, 15), (18, 15), 1, 10)
    assert not pair.accepts((18, 15), (18, 15), 1, 0)
    assert pair.accepts((18, 15), (18, 15), F(6, 5), 0)


def test_invalid_inputs_cannot_create_a_conditional_reference():
    with pytest.raises(ValueError, match="covariance"):
        GaussianRepeatPair(I, ((1, 1), (1, 1)))
    pair = GaussianRepeatPair(I, I)
    with pytest.raises(ValueError, match="radius"):
        pair.band_tv_bound((0, 0), (0, 0), 0)
    with pytest.raises(ValueError, match="mass"):
        pair.central_cut(-1)
    with pytest.raises(ValueError, match="nonnegative"):
        pair.central_cut(1, -1)
    with pytest.raises(ValueError, match="alpha"):
        pair.central_cut(1, 3, alpha=1)


def test_gaussian_repeat_guard_rescues_an_actual_ours36_hill_rejection():
    covariances = [I]*7
    signs = [1]*7
    sample = [(.45, -.45)]*7
    state = State.from_readings([scalar(f, a, 1., 1.) for f, a in sample], grid=5)
    base = state.p_at_mass(1., alpha=.05)
    assert base < .05
    assert math.sqrt(7)*.9/math.sqrt(2) < norm.isf(.025)
    assert ours36_with_gaussian_repeat_guard(base, sample, covariances, 1, signs=signs)

    strong = [(10., 10.)]*7
    state = State.from_readings([scalar(f, a, 1., 1.) for f, a in strong], grid=5)
    false_mass = math.tan(math.pi/8)
    base = state.p_at_mass(false_mass, alpha=.05)
    assert base < .05
    assert not ours36_with_gaussian_repeat_guard(base, strong, covariances, false_mass, signs=signs)


def test_signed_heterogeneous_scales_and_large_contrasts_leave_the_gls_test_unchanged():
    shape = np.array([[3, 1], [1, 2]])
    scales = np.array([1, 2, 3, 4])
    signs = np.array([1, -1, -1, 1])
    covariances = [scale*shape for scale in scales]
    mass = .5
    n = np.array([1., -mass])
    centroid_sd = math.sqrt((n @ shape @ n)/sum(1/scales))
    for z in [norm.isf(.025)-.001, norm.isf(.025)+.001]:
        center = np.array([z*centroid_sd, 0])
        for contrast_size in (0., 25.):
            # These offsets have weighted sum zero in the prespecified signed rows.
            offsets = contrast_size*np.array([[1., 2.], [-2., -4.], [0., 0.], [0., 0.]])
            rows = signs[:, None]*(center + offsets)
            assert ours36_with_gaussian_repeat_guard(0., rows, covariances, mass,
                                                      signs=signs) == (z < norm.isf(.025))
            assert ours36_with_gaussian_repeat_guard(.1, rows, covariances, mass, signs=signs)


def test_guard_is_not_a_conditional_shell_procedure_on_the_repeat_ridge():
    # At R=10 the zero-push centroid is a random angle on a circle in the
    # shrinking-band limit. At an interior grid mass the override changes
    # none of these angular decisions. Its Gaussian guarantee concerns
    # the Rayleigh mixture of the centroid radii.
    count, radius = 7, 10.
    kept = []
    for theta in (np.arange(80)+.5)*2*math.pi/80:
        f = radius*math.cos(theta)/math.sqrt(count)
        a = radius*math.sin(theta)/math.sqrt(count)
        state = State.from_readings([scalar(f, a, 1., 1.)]*count, grid=3)
        base = state.p_at_mass(1., alpha=.05)
        accepted = ours36_with_gaussian_repeat_guard(base, [(f, a)]*count, [I]*count, 1,
                                                     signs=[1]*count)
        assert accepted == (base > .05)
        kept.append(accepted)
    assert .09 <= np.mean(kept) <= .16


def test_guard_preserves_exact_padding_but_can_jump_beside_a_fading_reading():
    def report(sample):
        state = State.from_readings([scalar(f, a, 1., 1.) for f, a in sample], grid=3)
        base = state.p_at_mass(1., alpha=.05)
        assert base < .05
        return ours36_with_gaussian_repeat_guard(base, sample, [I]*len(sample), 1,
                                                 signs=[1]*len(sample))

    pair = [(1.1, -1.1)]*2
    assert not report(pair)
    assert not report([*pair, (0, 0)])
    # The ordinary Gaussian centroid still counts the third instrument's
    # precision on every nonzero observation however small. The standardized
    # residual changes from 2.2 to 2.2 sqrt(2/3) on these sequences.
    for eps in (1e-5, 1e-10, 1e-20):
        assert report([*pair, (eps, eps)])


def test_guard_validates_the_declared_instrument_and_sign_pattern_even_on_an_original_pass():
    with pytest.raises(ValueError, match="proportional"):
        ours36_with_gaussian_repeat_guard(.8, [(1, 1)]*2, [I, UNEQUAL], 1, signs=[1, 1])
    with pytest.raises(ValueError, match="sign"):
        ours36_with_gaussian_repeat_guard(.8, [(0, 0)]*2, [I]*2, 1, signs=[1, 0])
    with pytest.raises(ValueError, match="each row"):
        ours36_with_gaussian_repeat_guard(.8, [(0, 0)], [], 1, signs=[1])


def test_guard_ignores_the_shape_of_a_zero_padding_instrument_at_either_end():
    pair = [(1.1, -1.1)]*2
    for original in (0., .8):
        expected = ours36_with_gaussian_repeat_guard(original, pair, [I, I], 1, signs=[1, 1])
        for index in (0, 2):
            rows, covariances = pair.copy(), [I, I]
            rows.insert(index, (0, 0))
            covariances.insert(index, UNEQUAL)
            assert ours36_with_gaussian_repeat_guard(original, rows, covariances, 1,
                                                     signs=[1]*3) == expected
        for rows in ([], [(2, 1)], [(0, 0)]):
            assert ours36_with_gaussian_repeat_guard(original, rows, [I]*len(rows), 1,
                                                     signs=[1]*len(rows)) == (original > .05)
