"""Independent controls for the physical-rise / transverse-scatter comparison."""
import math

import numpy as np
import pytest
from scipy.stats import beta

from explore.e20_transverse_rise import _endpoint_intervals, transverse_rise_set


def kept(result, mass):
    return any(lo <= mass <= hi for lo, hi in result.intervals)


def physical_cost(force, accel, cov, mass):
    if math.isinf(mass):
        return np.dot(accel, accel) / cov[1, 1]
    residual = np.asarray(force) - mass * np.asarray(accel)
    variance = cov[0, 0] - 2 * mass * cov[0, 1] + mass**2 * cov[1, 1]
    return np.dot(residual, residual) / variance


def test_two_costs_alone_conflict_with_strong_signal_angular_null():
    cov = np.eye(2)
    cost = physical_cost([10, 10], [-3, -3.1], cov, .305)
    best = physical_cost([10, 10], [-3, -3.1], cov, math.inf)
    fraction = 1 - best / cost
    assert fraction == pytest.approx(.914869450499)
    assert beta.sf(fraction, .5, .5) == pytest.approx(.188489299110)
    assert fraction < beta.ppf(.95, .5, .5)


def test_opposed_pair_keeps_a_finite_tail_and_rejects_the_worst_mass():
    result = transverse_rise_set([10, 10], [-3, -3.1], np.eye(2))
    assert result.physical_minimum == pytest.approx(18.61)
    assert 0 < result.transverse_scatter < .005
    assert len(result.intervals) == 1
    assert 1 < result.intervals[0][0] < 50
    assert result.intervals[0][1] == math.inf
    assert not kept(result, .305)
    assert kept(result, 50) and kept(result, 1e6)


def test_failed_ours36_correlated_witness_keeps_the_whole_ray():
    result = transverse_rise_set([10, 0, 0], [-10, 0, 0], [[1, -.98], [-.98, 1]])
    assert result.physical_minimum == pytest.approx(100)
    assert result.transverse_scatter == pytest.approx(0)
    assert result.intervals == ((0, math.inf),)


@pytest.mark.parametrize("corr", [-.98, 0., .84])
def test_continuous_arcs_match_physical_cost_and_swap(corr):
    cov = np.array([[4, 3 * corr], [3 * corr, 2.25]])
    force = [16, 12, -3, 8]
    accel = [-2, 1.1, -.5, -1.6]
    result = transverse_rise_set(force, accel, cov)
    swapped = transverse_rise_set(accel, force, cov[::-1, ::-1])
    cut = result.physical_minimum + result.rise_allowance
    for mass in (0., *np.geomspace(.001, 1000, 101), math.inf):
        assert kept(result, mass) == (physical_cost(force, accel, cov, mass) <= cut)
        reciprocal = math.inf if mass == 0 else 1 / mass
        assert kept(result, mass) == kept(swapped, reciprocal)
    for lo, hi in result.intervals:
        for endpoint in (lo, hi):
            if 0 < endpoint < math.inf:
                assert physical_cost(force, accel, cov, endpoint) == pytest.approx(cut)


def test_exactly_aligned_sets_have_positive_width_and_contract_as_signal_grows():
    true_angle = math.pi / 4 + math.pi / 1440
    truth = math.tan(true_angle)
    widths = []
    for amplitude in (1000, 10_000, 100_000):
        result = transverse_rise_set([amplitude * math.sin(true_angle), 0, 0],
                                     [amplitude * math.cos(true_angle), 0, 0], np.eye(2))
        (lo, hi), = result.intervals
        assert lo < truth < hi
        widths.append(math.atan(hi) - math.atan(lo))
    assert widths[0] / widths[1] == pytest.approx(10, rel=1e-5)
    assert widths[1] / widths[2] == pytest.approx(10, rel=1e-5)


def test_half_ray_boundaries_can_give_two_components():
    result = transverse_rise_set([20, 0, 0], [-20, 0, 0], np.eye(2))
    assert len(result.intervals) == 2
    assert result.intervals[0][0] == 0 and result.intervals[-1][1] == math.inf
    assert result.intervals[0][1] < 1 < result.intervals[1][0]


def test_finite_boundary_neighbor_when_rise_is_below_an_ulp_of_the_best_cost():
    cov = [[1., -.98], [-.98, 1.]]
    f, a = [1e9, 0, 0], [-.55e9, 0, 0]
    result = transverse_rise_set(f, a, cov)
    (lo, hi), = result.intervals
    assert hi == math.inf and 1e15 < lo < 1e19
    # At this scale subtracting the two raw costs would round the rise to zero.
    # Use the physical numerator after cancelling the leading m² cost.
    rise = ((1e9**2 - (.55e9)**2) / lo**2
            + 2 * (-.98 * (.55e9)**2 + .55e18) / lo) / (1 + 1.96 / lo + 1 / lo**2)
    assert rise == pytest.approx(result.rise_allowance)
    (swap_lo, swap_hi), = transverse_rise_set(a, f, cov).intervals
    assert swap_lo == 0 and swap_hi == pytest.approx(1 / lo, rel=2e-14, abs=0)


def test_infinity_is_retained_when_it_lies_exactly_on_the_cut():
    # Rise <= 3.75 reduces to 2m <= 3.75 for finite m. Its limit is 3.75.
    intervals = _endpoint_intervals(np.array([.5]), np.array([-2.]), 0., 1., 3.75)
    assert intervals == ((0., 1.875), (math.inf, math.inf))


def test_weak_flat_and_one_scalar_cases_keep_every_mass():
    for f, a in (([0, 0], [0, 0]), ([3, 0], [0, 3]), ([5], [1])):
        assert transverse_rise_set(f, a, np.eye(2)).intervals == ((0, math.inf),)


def test_dimension_dependence_is_visible_on_scalar_zero_padding():
    cov = np.diag([.1**2, 1e-6**2])
    pair = transverse_rise_set([5.5, 5.6], [1, 1], cov)
    padded = transverse_rise_set([5.5, 5.6, 0], [1, 1, 0], cov)
    assert pair.transverse_scatter == pytest.approx(padded.transverse_scatter)
    assert padded.intervals[0][0] > pair.intervals[0][0] + .1


@pytest.mark.parametrize("force, expected", [
    ([5.5, 5.6], (4.27873, 6.82127)),
    ([5., 6.], (0., 18.21275)),
])
def test_near_and_far_comparison_on_two_measured_channels(force, expected):
    result = transverse_rise_set(force, [1, 1], np.diag([.1**2, 1e-6**2]))
    interval, = result.intervals
    assert interval == pytest.approx(expected, abs=1e-5)


def test_true_mass_rise_approaches_directional_fraction_at_strong_signal():
    # Couple increasing pushes by fixed along and residual noise.  The
    # nearest alternative eventually stays inside the positive arc.
    phi = math.atan(0.305)
    residual = np.array([3., -2., .7])
    noise_along = np.array([-.4, .6, -1.2])
    cost = residual @ residual
    fractions = []
    for strength in (100, 1000, 10_000):
        along = np.array([strength, 0., 0.]) + noise_along
        force = math.sin(phi) * along + math.cos(phi) * residual
        accel = math.cos(phi) * along - math.sin(phi) * residual
        result = transverse_rise_set(force, accel, np.eye(2))
        fractions.append(1 - result.physical_minimum / cost)
    target = residual[0]**2 / cost
    assert abs(fractions[-1] - target) < .0002
    assert abs(fractions[-1] - target) < abs(fractions[1] - target) < abs(fractions[0] - target)


@pytest.mark.parametrize("extra", [0., 1e-9])
def test_head_count_gaussian_floor_can_force_the_full_ray_by_padding(extra):
    pair = transverse_rise_set([2, 2], [2, 2], np.eye(2))
    padded = transverse_rise_set([2, 2, extra, extra, extra],
                                 [2, 2, -extra, extra, -extra], np.eye(2))
    assert pair.rise_allowance < 8 < padded.rise_allowance
    assert not kept(pair, 0) and not kept(pair, math.inf)
    assert padded.intervals == ((0, math.inf),)


def test_counted_opposed_pair_keeps_a_tail_and_ignores_appended_zero_blocks():
    cov = np.eye(2)
    pair = transverse_rise_set([10, 10], [-3, -3.1], cov, reading_dimensions=[1, 1])
    assert pair.effective_count == pytest.approx(2)
    assert pair.rise_allowance == pytest.approx(161.4476388)
    (lo, hi), = pair.intervals
    assert lo > .305 and hi == math.inf
    padded = transverse_rise_set([10, 10, 0, 0, 0], [-3, -3.1, 0, 0, 0], cov,
                                 reading_dimensions=[1, 1, 1, 2])
    (pad_lo, pad_hi), = padded.intervals
    assert pad_lo == pytest.approx(lo) and pad_hi == math.inf
    assert padded.effective_count == pair.effective_count
    near = transverse_rise_set([10, 10, 1e-5], [-3, -3.1, -2e-5], cov,
                               reading_dimensions=[1, 1, 1])
    assert near.intervals[0][0] == pytest.approx(lo, rel=1e-7)


def test_counted_set_distinguishes_agreeing_repeats_from_a_single_active_row():
    # Orthogonal row rotation preserves the whole Gram and the physical cost.
    # The distinction comes from how the experiment was divided into readings.
    pair = transverse_rise_set([20, 20], [20, 20], np.eye(2), reading_dimensions=[1, 1])
    strength = 20 * math.sqrt(2)
    single = transverse_rise_set([strength], [strength], np.eye(2), reading_dimensions=[1])
    compressed = transverse_rise_set([strength, 0], [strength, 0], np.eye(2),
                                     reading_dimensions=[1, 1])
    near = transverse_rise_set([strength, 1e-6], [strength, 1e-6], np.eye(2),
                               reading_dimensions=[1, 1])
    assert single.intervals == compressed.intervals == near.intervals == ((0., math.inf),)
    (lo, hi), = pair.intervals
    assert 0 < lo < 1 < hi < math.inf
    assert pair.physical_minimum == pytest.approx(compressed.physical_minimum, abs=1e-24)


@pytest.mark.parametrize("dims", [[], [0, 2], [1], [2.1]])
def test_counted_set_checks_the_declared_reading_dimensions(dims):
    with pytest.raises(ValueError, match="dimension"):
        transverse_rise_set([1, 2], [1, 2], np.eye(2), reading_dimensions=dims)


def test_vector_reading_counts_its_declared_spatial_directions():
    result = transverse_rise_set([10, 0, 0], [-10, 0, 0], [[1, -.98], [-.98, 1]],
                                 reading_dimensions=[3])
    assert result.effective_count > 2.9 and result.intervals == ((0, math.inf),)
    aligned = transverse_rise_set([30, 0, 0], [30, 0, 0], np.eye(2), reading_dimensions=[3])
    (lo, hi), = aligned.intervals
    assert 0 < lo < 1 < hi < math.inf


@pytest.mark.parametrize("force, expected", [
    ([5.5, 5.6], (4.278725, 6.821275)),
    ([5., 6.], (0., 18.212747)),
    ([5.5, 5.5], (4.601536, 6.398464)),
    ([5.5] * 6, (5.395056, 5.604944)),
])
def test_counted_declared_precision_and_disagreement_controls(force, expected):
    result = transverse_rise_set(force, [1] * len(force), np.diag([.1**2, 1e-6**2]),
                                 reading_dimensions=[1] * len(force))
    (interval,) = result.intervals
    assert interval == pytest.approx(expected, abs=1e-5)
