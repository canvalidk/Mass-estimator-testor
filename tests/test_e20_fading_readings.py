"""Independent controls for a fading second reading and the precision floor."""
import itertools
import math

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.stats import beta, chi2, norm, qmc

from explore.e20_transverse_rise import transverse_rise_set
from met.ours36 import State, scalar


FULL = ((0.0, math.inf),)


def confirmation(force, acceleration, dimensions, *, alpha=.05):
    return transverse_rise_set(force, acceleration, np.eye(2), alpha=alpha,
                               reading_dimensions=dimensions, precision="confirmation")


def weighted(force, acceleration, dimensions, *, alpha=.05):
    return transverse_rise_set(force, acceleration, np.eye(2), alpha=alpha,
                               reading_dimensions=dimensions, precision="weighted")


def test_original_count_crossing_on_two_collinear_rows():
    # Below this positive epsilon the scalar count does not exceed one.
    crossing = math.sqrt(-math.log1p(-math.exp(-9)) / 9)
    assert crossing == pytest.approx(.003703113100309)
    m = .1
    # At an interior non-optimal candidate both rows' residuals are proportional
    # to their fitted coordinates. Thus the Student p is exactly zero for c>1.
    limit_z = 3*(1-m)*math.sqrt((1+crossing**2)/(1+m**2))
    bell_right = 2*norm.sf(limit_z)
    score_share = (.05-.025)/(1-.025)
    assert bell_right == pytest.approx(.007217926793956)
    assert bell_right < score_share

    for ratio, expected_full in ((.99, True), (1.01, False)):
        second = 3*ratio*crossing
        state = State.from_readings([scalar(3, 3, 1, 1), scalar(second, second, 1, 1)], grid=33)
        assert (state.M_eff <= 1) == expected_full
        # At this endpoint K=S=C; no approximate angular interpolation is needed.
        assert (state.p_at_phi(0) > .05) == expected_full


def aligned_reference(amplitude, epsilon, alpha):
    h1 = -math.expm1(-amplitude**2)
    h2 = -math.expm1(-(amplitude*epsilon)**2)
    confirmation_prob = h1*h2
    max_rise = amplitude**2 * (1+epsilon**2)
    if confirmation_prob * chi2.cdf(max_rise, 1) <= 1-alpha:
        return (0., math.inf)
    cut_fraction = chi2.ppf((1-alpha)/confirmation_prob, 1) / max_rise
    # The cost is max_rise * (1-m)^2/(1+m^2). The roots are reciprocals.
    lo = (1-cut_fraction)/(1+math.sqrt(cut_fraction*(2-cut_fraction)))
    return lo, 1/lo


@pytest.mark.parametrize("amplitude,alpha", [(3., .05), (10., .05), (4., .1)])
def test_confirmation_curve_on_fading_same_ratio_rows(amplitude, alpha):
    def full_ray_margin(epsilon):
        h1, h2 = (-math.expm1(-s**2) for s in (amplitude, amplitude*epsilon))
        return h1*h2*chi2.cdf(amplitude**2*(1+epsilon**2), 1) - (1-alpha)

    threshold = brentq(full_ray_margin, 0, 1)
    if amplitude == 10:
        assert threshold == pytest.approx(.17308183826)
    elif amplitude == 3:
        assert threshold == pytest.approx(.57814120053)

    lower_bounds = []
    for epsilon in sorted({0., .1, .2, .5, threshold-.001, threshold+.001, 1.}):
        values = [amplitude, amplitude*epsilon]
        (observed,) = confirmation(values, values, [1, 1], alpha=alpha).intervals
        expected = aligned_reference(amplitude, epsilon, alpha)
        assert observed == pytest.approx(expected)
        assert (observed == FULL[0]) == (epsilon < threshold)
        lower_bounds.append(observed[0])
    assert lower_bounds == sorted(lower_bounds)


def test_confirmation_and_previous_student_floor_on_same_ratio_pair():
    previous_threshold = .78388544315
    for epsilon in (.2, previous_threshold-1e-5, previous_threshold+1e-5):
        values = [10, 10*epsilon]
        previous = transverse_rise_set(values, values, np.eye(2), reading_dimensions=[1, 1])
        assert (previous.intervals == FULL) == (epsilon < previous_threshold)
        assert confirmation(values, values, [1, 1]).intervals != FULL


def test_project_mixed_strength_example_recovers_a_bounded_interval():
    force, acceleration = [50, 5.05], [10, 1.]
    current = confirmation(force, acceleration, [1, 1])
    previous = transverse_rise_set(force, acceleration, np.eye(2), reading_dimensions=[1, 1])
    assert current.rise_allowance == pytest.approx(3.841514834)
    assert current.intervals[0] == pytest.approx((4.165113776, 6.231312103))
    assert previous.intervals[0] == pytest.approx((2.081203626, math.inf))


@pytest.mark.parametrize("dimensions,probs", [([2], [.99]), ([2, 1, 1], [.93, .8, .85]),
                                            ([1, 1, 1, 1], [.9, .86, .83, .8])])
def test_vector_and_scalar_gates_against_direct_enumeration_and_zero_padding(dimensions, probs):
    values = []
    for k, prob in zip(dimensions, probs):
        # Exactly the prescribed block energy, independent of the production tally.
        values.extend([math.sqrt(chi2.ppf(prob, 2*k)/2)] + [0.]*(k-1))
    probability = 0.
    for successes in itertools.product((0, 1), repeat=len(dimensions)):
        if sum(k*success for k, success in zip(dimensions, successes)) >= 2:
            probability += math.prod(h if success else 1-h for h, success in zip(probs, successes))
    result = confirmation(values, values, dimensions)
    expected = chi2.ppf(.95/probability, 1)
    assert result.confirmation_probability == pytest.approx(probability)
    assert result.rise_allowance == pytest.approx(expected)
    assert result.intervals != FULL
    padded = [0., *values, 0., 0.]
    after = confirmation(padded, padded, [1, *dimensions, 2])
    assert after.rise_allowance == pytest.approx(result.rise_allowance)
    assert after.intervals[0] == pytest.approx(result.intervals[0])
    if dimensions == [2]:
        # A single vector carries two spatial directions; two scalar windows
        # with just one nonzero reading still have only one active direction.
        assert confirmation(values, values, [1, 1]).intervals == FULL


def test_confirmation_keeps_the_shared_radius_allowance_on_disagreeing_rows():
    cov = np.diag([.1**2, 1e-6**2])
    result = transverse_rise_set([5., 6.], [1., 1.], cov,
                                 reading_dimensions=[1, 1], precision="confirmation")
    assert result.rise_allowance > 100 * chi2.ppf(.95, 1)
    assert result.intervals[0] == pytest.approx((0., 18.21275), abs=1e-5)


def test_weighted_rule_shrinks_with_a_single_growing_push_and_fixed_second_measurement():
    widths = []
    for amplitude in (100., 1000., 10000.):
        force, acceleration = [amplitude, 1.], [amplitude, -.5]
        assert confirmation(force, acceleration, [1, 1]).intervals == FULL
        result = weighted(force, acceleration, [1, 1])
        (lo, hi), = result.intervals
        assert 0 < lo < 1 < hi < math.inf
        widths.append(math.atan(hi)-math.atan(lo))
    assert widths[0]/widths[1] == pytest.approx(10, rel=.01)
    assert widths[1]/widths[2] == pytest.approx(10, rel=.0001)


def test_weighted_rule_has_a_smaller_full_ray_neighborhood_and_no_count_gate():
    cutoff = chi2.ppf(.95, 1)

    def margin(epsilon):
        prob = (-math.expm1(-100))*(-math.expm1(-100*epsilon**2))
        return prob * 100*(1+epsilon**2) - cutoff

    threshold = brentq(margin, 0., .1)
    assert threshold == pytest.approx(.0197879381721)
    for eps in (0., threshold-1e-4, threshold+1e-4, .1, 1.):
        values = [10., 10*eps]
        result = weighted(values, values, [1, 1])
        assert (result.intervals == FULL) == (eps < threshold)
        if eps in (.1, 1.):
            h2 = -math.expm1(-100*eps**2)
            assert result.rise_allowance == pytest.approx(cutoff/h2)
        if eps == 1.:
            assert result.intervals[0] == pytest.approx((.82071064286, 1.21845623509))
    # Each scalar has a positive chance of activation even if the sum of their
    # chances is <1. This finite floor exceeds all the physical rises here.
    quiet = weighted([.5, .5], [.5, .5], [1, 1])
    assert quiet.effective_count < 1
    assert quiet.rise_allowance == pytest.approx(cutoff / (-math.expm1(-.25))**2)
    assert quiet.intervals == FULL


def test_weighted_mixed_strength_and_vector_agreement_include_the_gaussian_floor():
    mixed = weighted([50, 5.05], [10, 1.], [1, 1])
    assert mixed.intervals[0] == pytest.approx((4.1651182784, 6.2313023299))
    values = [math.sqrt(chi2.ppf(.99, 4)/2), 0.]
    result = weighted(values, values, [2])
    assert result.rise_allowance == pytest.approx(chi2.ppf(.95, 1)/.99)
    assert result.intervals != FULL
    assert weighted(values, values, [1, 1]).intervals == FULL
    padded = [0., *values, 0., 0.]
    assert weighted(padded, padded, [1, 2, 2]).intervals[0] == pytest.approx(result.intervals[0])


def test_weighted_radial_calibration_uses_expected_dimension_given_confirmation():
    h1, h2, h3 = .96, .5, .4
    # For three scalar gates, only the triple contributes an extra dimension
    # beyond two in the conditional expectation.
    triple = h1*h2*h3
    r = h1*h2 + h1*h3 + h2*h3 - 2*triple
    expected_dimension = 2 + triple/r
    lengths = np.sqrt(chi2.ppf([h1, h2, h3], 2))
    result = weighted([lengths[0], 0., 0.], [0., lengths[1], lengths[2]], [1, 1, 1])
    scatter = min(lengths[0]**2, lengths[1]**2+lengths[2]**2)
    assert result.confirmation_probability == pytest.approx(r)
    assert result.radial_dimension == pytest.approx(expected_dimension)
    assert result.rise_allowance > chi2.ppf(.95, 1)/r
    observed_odds = result.rise_allowance/scatter

    def angle_tail(theta):
        h = 1+math.cos(theta)
        return (1-(observed_odds/(h+observed_odds))**2)**((expected_dimension-1)/2)

    assert quad(angle_tail, 0, math.pi)[0]/math.pi == pytest.approx(.05, abs=2e-10)


def near_pair_central_tail(t, theta):
    def conditional_tail(v):
        # A leading direction outside the physical arc fits best at an endpoint.
        best = 0. if v <= math.pi/2 else min(math.sin(v)**2, math.cos(v)**2)
        gain = max(0., math.sin(theta-v)**2-best)
        return 2*math.sqrt(gain*(t+gain))/(t+2*gain)

    value, _ = quad(conditional_tail, 0, math.pi, points=[theta, math.pi/2, 3*math.pi/4],
                    epsabs=1e-12, epsrel=1e-12)
    return value/math.pi


def test_near_pair_observed_rise_is_below_necessary_central_cut_on_same_instrument():
    mass = 6.5
    theta = math.atan(mass*1e-6/.1)
    matrix = np.array([[5.5/.1, 1e6], [5.6/.1, 1e6]])
    scatter = np.linalg.svd(matrix, compute_uv=False)[-1]**2
    # The row cross-product is positive, so its whole-line minimum is physical.
    cost = ((5.5-mass)**2+(5.6-mass)**2)/(.1**2+(mass*1e-6)**2)
    assert (cost-scatter)/scatter == pytest.approx(360.9999995856)
    assert (cost-scatter)/scatter < 362

    tail = near_pair_central_tail(362, theta)
    lower_bound = (2/math.sqrt(362))/(1+2/362) * (
        (1+.5*(1+.5*(1-math.pi/4)))/math.pi - math.sqrt(6.5e-5))
    assert lower_bound == pytest.approx(.05085667072)
    assert .05 < lower_bound < tail
    assert tail == pytest.approx(.05351303245, abs=2e-10)
    cutoff = brentq(lambda t: near_pair_central_tail(t, theta)-.05, 362., 500.)
    assert cutoff == pytest.approx(414.95601553, abs=1e-5)


def test_near_pair_tail_using_channel_norms_and_relative_angle():
    # A uniform point on S³ gives independent uniform force energy fraction and
    # relative angle between its two two-dimensional channels. This computes
    # the rejection event directly, without using the leading-axis integrand.
    draws = qmc.Sobol(2, scramble=False).random_base2(18)
    force_energy = draws[:, 0]
    acceleration_energy = 1-force_energy
    cross = np.sqrt(force_energy*acceleration_energy)*np.cos(2*math.pi*draws[:, 1])
    scatter = (1-np.hypot(force_energy-acceleration_energy, 2*cross))/2
    best = np.where(cross >= 0., scatter, np.minimum(force_energy, acceleration_energy))
    theta = math.atan(6.5e-5)
    cost = (math.cos(theta)**2*force_energy + math.sin(theta)**2*acceleration_energy
            - math.sin(2*theta)*cross)
    fraction = np.mean(cost-best > 362*scatter)
    assert fraction == pytest.approx(.053513, abs=.0002)


def test_conditional_whole_line_comparison_matches_cross_product_criterion():
    energy = 100.
    for best in (1., 45., 80.):
        for dimension in (2., 2.75, 6.):
            q = beta.isf(.0375, .5, (dimension-1)/2)
            for cost in np.linspace(best, energy, 79):
                fitted = energy-cost
                cross = math.sqrt(q*fitted*cost)
                reference = np.linalg.eigvalsh([[fitted, cross], [cross, cost]])[0]
                # For fixed lengths the whole-line rise increases with |cross|.
                assert (cost-best <= cost-reference) == ((1-q)*cost*fitted <= best*(energy-best))


@pytest.mark.parametrize("forces,accelerations,sds,expected", [
    ([5.5, 5.6], [1, 1], [.1, 1e-6], (4.70215561, 6.39784439)),
    ([5., 6.], [1, 1], [.1, 1e-6], (0., 13.97844505)),
    ([5.5+.02*(i-2.5) for i in range(6)], [1]*6, [.1, 1e-6], (5.41998481, 5.58001519)),
    ([50, 5.05], [10, 1], [1., 1.], (4.16511828, 6.23130233)),
    ([10, 10], [-3, -3.1], [1., 1.], (3.40095391, math.inf)),
])
def test_conditional_rise_on_project_readings_with_and_without_zero_blocks(forces, accelerations, sds, expected):
    cov = np.diag(np.square(sds))
    dimensions = [1]*len(forces)
    result = transverse_rise_set(forces, accelerations, cov, reading_dimensions=dimensions,
                                 precision="conditional-rise")
    (interval,) = result.intervals
    assert interval == pytest.approx(expected, abs=2e-7)
    if forces == [5.5, 5.6]:
        # Invert the residual cost on this instrument from the reference rise.
        unit = np.column_stack([np.asarray(forces)/sds[0], np.asarray(accelerations)/sds[1]])
        best = min(np.linalg.svd(unit, compute_uv=False))**2
        rise = ((5.5-6.5)**2 + (5.6-6.5)**2)/(sds[0]**2 + (6.5*sds[1])**2) - best
        assert result.rise_allowance == pytest.approx(143.76802128, abs=1e-6)
        assert rise > result.rise_allowance and interval[1] < 6.5
    padded = transverse_rise_set([0., *forces, 0., 0.], [0., *accelerations, 0., 0.], cov,
                                 reading_dimensions=[1, *dimensions, 2], precision="conditional-rise")
    assert padded.intervals[0] == pytest.approx(expected, abs=2e-7)
    assert padded.radial_dimension == pytest.approx(result.radial_dimension)


def test_conditional_rise_on_correlated_vector_with_a_boundary_best():
    # Positive mass cannot match the sign of these two channels. The covariance
    # makes the physical interval so short that it all lies inside the noise floor.
    result = transverse_rise_set([10, 0, 0], [-10, 0, 0], [[1., -.98], [-.98, 1.]],
                                 reading_dimensions=[3], precision="conditional-rise")
    assert result.physical_minimum == pytest.approx(100.)
    assert result.rise_allowance == pytest.approx(chi2.isf(.05, 1))
    assert result.intervals == FULL


def test_conditional_envelope_is_continuous_at_both_radial_switches():
    # For a positive best and eigenvalues ell*s,s, the radial cap changes
    # formula at ell=1+t. Its intersection with the conditional envelope changes
    # formula at ell=(1+t)/(1-odds_q/t).
    def global_tail(t):
        def conditional(angle):
            h = 1+math.cos(angle)
            return math.sqrt(h*(h+2*t))/(h+t)
        return quad(conditional, 0., math.pi)[0]/math.pi

    t = brentq(lambda value: global_tail(value)-.0125, 1000., 20000.)
    odds_q = 1 / math.tan(.0375*math.pi/2)**2
    scatter = 30.
    for switch in (1+t, (1+t)/(1-odds_q/t)):
        allowances = []
        for factor in (1-1e-8, 1., 1+1e-8):
            ell = switch*factor
            lo, hi = math.sqrt(scatter/2), math.sqrt(ell*scatter/2)
            result = transverse_rise_set([hi, lo], [hi, -lo], np.eye(2), reading_dimensions=[1, 1],
                                         precision="conditional-rise")
            cap = min(t, ell-1)
            if ell > 1+cap:
                cap = min(cap, odds_q/(1-(1+cap)/ell))
            assert result.rise_allowance/scatter == pytest.approx(cap, rel=2e-10)
            allowances.append(result.rise_allowance)
        assert max(allowances)/min(allowances) < 1.000001
