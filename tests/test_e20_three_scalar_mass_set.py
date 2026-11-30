"""End-to-end checks of the continuous three-scalar research mass set."""
import math

import numpy as np
import pytest
from scipy.stats import chi2

from explore.e20_heterogeneous_cost import scalar_cost_profile
from explore.e20_transverse_rise import three_scalar_rise_set, transverse_rise_set


I = np.eye(2)


def contains(result, m):
    return any(lo <= m <= hi for lo, hi in result.intervals)


def test_three_coherent_readings_narrow_the_two_reading_interval():
    covs = [I]*3
    two = transverse_rise_set([10., 10.], [10., 10.], I, reading_dimensions=(1, 1),
                              precision="conditional-rise")
    three = transverse_rise_set([10.]*3, [10.]*3, covs, reading_dimensions=(1, 1, 1),
                                precision="padding-transfer")
    shared = transverse_rise_set([10.]*3, [10.]*3, I, reading_dimensions=(1, 1, 1),
                                 precision="padding-transfer")
    assert three == shared
    assert three.rise_allowance == pytest.approx(chi2.isf(.05, 1))
    (left, right), = three.intervals
    assert two.intervals[0][0] < left < 1 < right < two.intervals[0][1]
    for m in (left, right):
        assert 300*(1-m)**2/(1+m*m) == pytest.approx(chi2.isf(.05, 1))


def test_perpendicular_row_and_two_component_contour_survive_padding():
    pair = transverse_rise_set([10., 10.], [-3., -3.1], [I, np.diag([2., 1.])],
                               precision="conditional-rise", reading_dimensions=(1, 1))
    covs = [I, np.diag([2., 1.]), [[1., -.2], [-.2, 2.]]]
    for e in (0., 1e-5):
        padded = three_scalar_rise_set([10., 10., e], [-3., -3.1, 0.], covs)
        assert len(padded.intervals) == len(pair.intervals) == 2
        np.testing.assert_allclose(padded.intervals, pair.intervals, atol=1e-7, rtol=1e-7)
    # The formerly discontinuous angular check at candidate zero is internal:
    # on this control both readings retain their actual two-row mass set.
    pair = transverse_rise_set([100., 5.], [100., 0.], I, reading_dimensions=(1, 1),
                               precision="conditional-rise")
    for e in (0., .00001):
        padded = three_scalar_rise_set([100., 5., 0.], [100., 0., e], [I]*3)
        np.testing.assert_allclose(padded.intervals, pair.intervals, atol=2e-8, rtol=2e-8)


def test_three_rational_cost_curve_including_both_physical_endpoints():
    covs = [I, np.diag([2., 1.]), np.diag([1., 3.])]
    f, a = np.array([10., 10., .125]), np.array([-3., -3.1, 0.])
    cut = 166.5
    profile = scalar_cost_profile(f, a, covs, level=cut)
    (lo, left), (right, hi) = profile.intervals
    assert lo == 0 and hi == math.inf and left < .37 < right
    for m in (left, right):
        raw = sum((ff-m*aa)**2 / (c[0, 0]+m*m*c[1, 1])
                  for ff, aa, c in zip(f, a, covs))
        assert raw == pytest.approx(cut, abs=1e-12)


def test_all_zero_and_single_scalar_remain_full_for_every_slot():
    for n in range(4):
        f = np.zeros(3)
        if n < 3:
            f[n] = 100.
        result = three_scalar_rise_set(f, f, [I]*3)
        assert result.intervals == ((0., math.inf),)
        assert result.confirmation_probability == 0.


def test_near_agreement_keeps_information_when_one_instrument_differs():
    f, a = [10.05, 10., 9.95], [9.95, 10., 10.05]
    same = three_scalar_rise_set(f, a, [I]*3)
    different = three_scalar_rise_set(f, a, [I, I, np.diag([2., 1.])])
    np.testing.assert_allclose(same.intervals, [(0.85138343, 1.17455891)], atol=1e-8)
    np.testing.assert_allclose(different.intervals, [(0.59082625, 1.65849781)], atol=1e-8)
    assert contains(different, 1.) and not contains(different, 2.)


def test_two_valid_allocations_reverse_the_decision_at_the_same_rival_mass():
    f1, a1, c1 = [10.05, 10., 9.95], [9.95, 10., 10.05], [I, I, np.diag([2., 1.])]
    f2, a2 = [10.05, 9.95, .25], [9.95, 10.05, .25]
    c2 = [I, np.diag([1.7, 1.]), np.diag([.65, 1.])]
    for f, a, cov, expected in [(f1, a1, c1, (False, True)), (f2, a2, c2, (True, False))]:
        rival = 1.35
        cost = sum((ff-rival*aa)**2/(c[0, 0]+rival*rival*c[1, 1]) for ff, aa, c in zip(f, a, cov))
        for tau, verdict in zip((.1, .9), expected):
            result = three_scalar_rise_set(f, a, cov, tau=tau)
            assert bool(cost <= result.physical_minimum + result.rise_allowance) is verdict
            assert contains(result, rival) is verdict
