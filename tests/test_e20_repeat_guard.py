"""Pressure cases for conditioning a scalar mass interval on repeat contrasts."""
from fractions import Fraction as F
import math

import numpy as np
import pytest

from explore.e20_repeat_guard import _pair_coordinates, three_scalar_repeat_guard, two_scalar_repeat_guard
from explore.e20_transverse_rise import three_scalar_rise_set


I = np.eye(2)
IDENTITY = [I]*3
BANDS = dict(inner_radius=.25, outer_radius=.5)
A = [(11.5, 8.5), (3.5, 8.5), (11.5, 8.5)]
B = [(8.5, 11.5), (8.5, 3.5), (11.5, 8.5)]
FULL = ((0., math.inf),)


def guard(rows, covariances=IDENTITY, **kwargs):
    force, acceleration = np.asarray(rows).T
    return three_scalar_repeat_guard(force, acceleration, covariances, **BANDS, **kwargs)


def base(rows, covariances=IDENTITY):
    force, acceleration = np.asarray(rows).T
    return three_scalar_rise_set(force, acceleration, covariances)


def cost(row, covariance, mass):
    normal = np.array([1, -mass], dtype=object) if mass != math.inf else np.array([0, 1])
    return (normal @ row)**2 / (normal @ covariance @ normal)


@pytest.mark.parametrize("sgn", [1, -1])
def test_proportional_centroid_and_contrast_split_physical_cost_and_noise_exactly(sgn):
    x = np.array([F(5), F(3)])
    y = np.array([F(7), F(-2)])
    c = np.array([[F(5), F(2)], [F(2), F(3)]])
    d = F(7, 3)*c
    mean, mean_cov, scatter, proportional = _pair_coordinates(x, y, c, d, sgn)
    assert proportional
    assert np.all(mean == (7*x+3*sgn*y)/10)
    assert np.all(mean_cov == F(7, 10)*c)
    assert np.all(F(7, 10)*c - F(3, 10)*d == 0)  # covariance with the contrast
    for mass in [F(-3), F(0), F(4, 3), math.inf]:
        k = cost(x, c, mass) + cost(y, d, mass)
        q = cost(x-sgn*y, c+d, mass)
        assert 0 <= q <= scatter
        assert k == cost(mean, mean_cov, mass)+q


@pytest.mark.parametrize("tau", [.1, .5, .9])
def test_conditioning_the_duplicate_widens_A_and_preserves_the_full_B_set(tau):
    assert base(A).intervals[0][1] < 1.4
    assert guard(A, pair=(0, 2), tau=tau).intervals == FULL
    assert guard(B, tau=tau).intervals == FULL
    assert guard(A, pair=(0, 1), tau=tau) == three_scalar_rise_set(
        *np.array(A).T, IDENTITY, tau=tau)


def test_guard_respects_reorderings_signed_trials_and_common_channel_swap():
    rows = np.array([(10., .15)]*3)
    original = guard(rows, joint=True).intervals
    assert original[0][0] == pytest.approx(.0636265940014077)
    assert math.isinf(original[0][1])
    for signs in ([1, -1, 1], [-1, -1, 1]):
        changed = (rows * np.array(signs)[:, None])[[2, 0, 1]]
        np.testing.assert_allclose(guard(changed, joint=True).intervals, original)
        swapped = guard(changed[:, ::-1], joint=True).intervals
        np.testing.assert_allclose(swapped, [(0., 1/original[0][0])])


def test_each_pair_contrast_and_the_full_joint_repeat_are_distinct_promises():
    repeated = [(10., 10.)]*3
    pair_only = guard(repeated).intervals
    np.testing.assert_allclose(pair_only, [(0.8513845879780457, 1.1745573200648385)])
    assert guard(repeated, joint=True).intervals == FULL
    assert guard([(10, 10), (10.1, 9.9), (9.9, 10.1)], joint=True).intervals == FULL
    distinct = [(10., 10.), (20., 20.), (30., 30.)]
    assert guard(distinct, joint=True) == base(distinct)
    np.testing.assert_allclose(base(distinct).intervals, [(.9285189210632357, 1.0769839766484373)])


def test_core_and_taper_are_continuous_at_the_two_declared_band_edges():
    # Scale the appended row along its own line so the base cap stays tight.
    def allowance(delta):
        original = np.array(A[0])
        rows = [A[0], A[1], original*(1+math.sqrt(2)*delta/np.linalg.norm(original))]
        return guard(rows, pair=(0, 2)).rise_allowance

    middle = allowance(.375)
    assert allowance(.25) > middle > allowance(.5)
    for edge in [.25, .5]:
        assert abs(allowance(edge-1e-7)-allowance(edge+1e-7)) < .002


def test_original_two_row_padding_survives_for_separated_pushes_but_changes_for_repeats():
    distinct = [(10, 10), (20, 20), (0, 0)]
    assert guard(distinct, joint=True) == base(distinct)
    repeat = [(10, 10), (10, 10), (0, 0)]
    assert base(repeat).intervals[0][1] < 1.22
    assert guard(repeat, joint=True).intervals == FULL
    assert guard([(10, 10), (10, 10), (.0001, .0001)]).intervals == FULL


@pytest.mark.parametrize("ratio", [1., 1.7])
@pytest.mark.parametrize("distance", [.1, .35, 2.])
@pytest.mark.parametrize("all_shapes", [False, True])
def test_named_pair_guard_has_an_exactly_padding_consistent_two_row_counterpart(ratio, distance, all_shapes):
    first = np.array([10., 10.])
    rows = np.array([first, first + distance*np.ones(2)])
    pair_covs = [I, np.diag([ratio, 1.])]
    before = two_scalar_repeat_guard(*rows.T, pair_covs, all_shapes=all_shapes, **BANDS)
    arbitrary_empty_covariance = np.array([[100., -3.], [-3., 7.]])
    after = guard([*rows, (0, 0)], [*pair_covs, arbitrary_empty_covariance],
                  pair=(0, 1), all_shapes=all_shapes)
    assert after == before


def test_outside_trial_can_still_exclude_masses_after_an_unmatched_pair_repeats():
    rows = [(5., 0.), (5., 0.), (10., 0.)]
    covariances = [I, np.diag([2., 1.]), I]
    assert guard(rows, covariances, pair=(0, 1)) == base(rows, covariances)
    protected = guard(rows, covariances, all_shapes=True, joint=True).intervals
    assert protected[0][0] == pytest.approx(.06864202329425369)
    assert math.isinf(protected[0][1])
    assert not any(lo <= 0 <= hi for lo, hi in protected)


def test_guard_of_union_pays_for_signed_strata_and_keeps_the_original_base_level():
    rows = [(5., 0.), (5., 0.), (10., 0.)]
    covariances = [I, np.diag([2., 1.]), I]
    one = guard(rows, covariances, pair=(0, 1), all_shapes=True, protect_union=True)
    all_pairs = guard(rows, covariances, all_shapes=True, protect_union=True)
    assert one.intervals[0][0] == pytest.approx(.03428843596359355)  # two signs
    assert all_pairs.intervals[0][0] == pytest.approx(.011426263791851505)  # six signed pairs
    assert guard([(10., .15)]*3, joint=True, protect_union=True).intervals == FULL
    separated = [(10., 10.), (20., 20.), (30., 30.)]
    assert guard(separated, joint=True, protect_union=True) == base(separated)
    # Unsupported instrument shapes have no core under the specialized option.
    assert guard(rows, covariances, pair=(0, 1), protect_union=True) == base(rows, covariances)


def test_searching_all_pairs_can_treat_a_very_noisy_zero_as_a_new_repeat():
    rows = [(10., 10.), (20., 20.), (0., 0.)]
    noisy_zero = [I, I, 100000*I]
    named = guard(rows, noisy_zero, pair=(0, 1), all_shapes=True)
    assert named == guard(rows, IDENTITY, pair=(0, 1), all_shapes=True)
    np.testing.assert_allclose(named.intervals, [(.8830638209520545, 1.1324209828026626)])
    assert guard(rows, IDENTITY, all_shapes=True) == named
    assert guard(rows, noisy_zero, all_shapes=True).intervals == FULL


def test_pruning_exact_zero_restores_any_covariance_padding_but_has_a_fading_row_jump():
    two = [(10., 10.), (20., 20.)]
    covariances = [I, I, 100000*I]
    pair_result = two_scalar_repeat_guard(*np.array(two).T, [I, I], all_shapes=True, **BANDS)
    flags = dict(all_shapes=True, joint=True, protect_union=True, prune_zeros=True)
    assert guard(two+[(0, 0)], covariances, **flags) == pair_result
    assert guard([(0, 0), *two], [covariances[2], I, I], **flags) == pair_result
    assert guard([(0, 0), (10, 10), (0, 0)], covariances, **flags).intervals == FULL
    assert guard([(0, 0)]*3, covariances, **flags).intervals == FULL
    for eps in (1e-3, 1e-6, 1e-9):
        assert guard(two+[(eps, eps)], covariances, **flags).intervals == FULL


@pytest.mark.parametrize("zero_covariance", [I, 100000*I, np.array([[.5, .1], [.1, 3.]])])
def test_continuous_guard_has_the_same_limit_for_any_fixed_zero_instrument(zero_covariance):
    pair = [(10., 10.), (20., 20.)]
    options = dict(joint=True, protect_union=True, all_shapes=True, continuous_padding=True)
    expected = two_scalar_repeat_guard(*np.array(pair).T, [I, I], all_shapes=True,
                                       continuous_padding=True, **BANDS)
    assert guard(pair+[(0, 0)], [I, I, zero_covariance], **options) == expected
    for eps in [1e-4, 1e-7, 1e-10]:
        result = guard(pair+[(eps, -eps)], [I, I, zero_covariance], **options)
        np.testing.assert_allclose(result.intervals, expected.intervals, rtol=2e-7)


@pytest.mark.parametrize("weak", [.3, .5, .7, 1.2])
def test_weak_signal_safeguard_is_shared_across_the_padding_face(weak):
    pair = [(100., 100.), (weak, weak)]
    expected = two_scalar_repeat_guard(*np.array(pair).T, [I, I], all_shapes=True,
                                       continuous_padding=True, **BANDS)
    options = dict(joint=True, protect_union=True, all_shapes=True, continuous_padding=True)
    covariances = [I, I, 100000*I]
    boundary = guard(pair+[(0, 0)], covariances, **options)
    assert boundary == expected
    nearby = guard(pair+[(1e-6, 0)], covariances, **options)
    np.testing.assert_allclose(nearby.intervals, expected.intervals, rtol=1e-6)
    before = two_scalar_repeat_guard(*np.array(pair).T, [I, I], **BANDS)
    if weak <= .5:
        assert expected.rise_allowance == pytest.approx(200.5)
        assert expected.intervals[0][0] < before.intervals[0][0]
    elif weak == .7:
        assert before.rise_allowance < expected.rise_allowance < 200.5
        assert expected.intervals[0][0] < .9 < before.intervals[0][0]
    else:
        assert expected == before


def test_finite_disk_safeguard_recovers_contraction_for_one_growing_and_one_weak_push():
    widths = []
    for strength, wanted in [(100, (.8171408508600734, 1.2237792284493672)),
                             (1000, (.980172544861546, 1.020228535518973)),
                             (10000, (.9979995035542064, 1.00200450645383))]:
        rows = [(strength, strength), (.3, .3)]
        report = two_scalar_repeat_guard(*np.array(rows).T, [I, I], **BANDS,
                                         continuous_padding=True, all_shapes=True)
        assert report.rise_allowance == pytest.approx(200.5)
        np.testing.assert_allclose(report.intervals, [wanted], rtol=1e-12)
        lo, hi = report.intervals[0]
        widths.append(strength*(hi-lo))
    np.testing.assert_allclose(widths, [40.25]*3, rtol=.02)


def test_shifted_centroid_disk_lower_tail_is_uniformly_bounded_and_centered_case_sharp():
    # Conditional 4D sphere: the squared radius of the centroid noise is
    # uniform on [0,1], independent of its uniform direction in the plane.
    angle = 2*math.pi*(np.arange(512)+.5)/512
    rr = np.sqrt((np.arange(400)+.5)/400)[:, None]
    beta = .05
    for shift in (0., .35, 1., 1.5):
        energies = (rr*np.cos(angle)+shift)**2 + (rr*np.sin(angle))**2
        probability = np.mean(energies < beta)
        assert probability <= beta+.0003
        if shift <= .35:  # The whole small disk still fits in the reference disk.
            assert probability == pytest.approx(beta, abs=.0003)


def test_disk_bound_retains_the_outside_strong_push_after_two_weak_different_instruments_repeat():
    rows = [(.5, .5), (.5, .5), (100., 100.)]
    cov = [I, np.diag([2., 1.]), I]
    flags = dict(joint=True, all_shapes=True, protect_union=True)
    assert guard(rows, cov, **flags).intervals == FULL
    final = guard(rows, cov, continuous_padding=True, **flags)
    np.testing.assert_allclose(final.intervals, [(.7643611795160097, 1.3082815037330136)])


def test_two_instrument_detector_can_disagree_with_the_combined_covariance_detector():
    rows = [(10, 10), (11, 10), (30, 30)]
    covariances = [I, np.diag([20., 1.]), I]
    flags = dict(joint=True, protect_union=True, all_shapes=True)
    assert guard(rows, covariances, **flags).intervals == FULL
    # (1,0) has raw contrast norm squared 1/21, but half the larger
    # single-instrument squared norm is 1/2, outside the outer band.
    guarded = guard(rows, covariances, continuous_padding=True, **flags)
    assert guarded == base(rows, covariances)


def test_consistent_signed_joint_gate_respects_permutation_channel_units_and_mass_swap():
    rows = np.array([(10., 0.), (10., 0.), (11., 0.)])
    covariances = np.array([I, I, 100*I])
    flags = dict(joint=True, protect_union=True, all_shapes=True)
    assert guard(rows, covariances, **flags).intervals == FULL
    flags["continuous_padding"] = True
    (low, high), = guard(rows, covariances, **flags).intervals
    assert low == pytest.approx(.0003045276241717202) and math.isinf(high)
    transform = np.diag([2., .5])
    for order in ([1, 2, 0], [2, 1, 0]):
        signed = (rows*np.array([-1, 1, -1])[:, None])[order]
        cov = covariances[order]
        np.testing.assert_allclose(guard(signed, cov, **flags).intervals, [(low, high)])
        np.testing.assert_allclose(guard(signed @ transform.T, transform @ cov @ transform.T,
                                         **flags).intervals, [(4*low, high)])
        np.testing.assert_allclose(guard(signed[:, ::-1], cov[:, ::-1, ::-1], **flags).intervals,
                                   [(0., 1/low)])


def test_outside_zero_remains_neutral_for_a_predeclared_union_of_two_signs():
    rows = [(10., 10.), (10.35, 10.35)]
    pair = two_scalar_repeat_guard(*np.array(rows).T, [I, I], **BANDS)
    assert guard(rows + [(0, 0)], pair=(0, 1), protect_union=True) == pair


def test_all_shape_joint_guard_survives_arbitrarily_small_profile_changes():
    rows = [(10., .15)]*3
    for perturbation in (0, 1e-7, 1):
        covariances = [I, np.diag([1+perturbation, 1.]), I]
        assert guard(rows, covariances, joint=True, all_shapes=True).intervals == FULL


@pytest.mark.parametrize("radius,outer", [(-1, 2), (1, 1), (1, math.inf), (float("nan"), 1)])
def test_band_parameters_must_be_declared_nested_finite_radii(radius, outer):
    with pytest.raises(ValueError, match="radii"):
        three_scalar_repeat_guard(*np.array(A).T, IDENTITY, inner_radius=radius, outer_radius=outer)


def test_named_pair_must_have_two_distinct_valid_indices():
    with pytest.raises(ValueError, match="pair"):
        guard(A, pair=(0, 3))
