"""Independent controls for the two-scalar conditional determinant comparison."""
import math

import numpy as np
import pytest
from scipy.stats import chi2

from explore.e20_heterogeneous_determinant import determinant_rise_set


IDENTITY = np.eye(2)
MISMATCH = np.diag([4., 1.])
PRECISE = np.diag([.01, 1e-12])


@pytest.mark.parametrize("force,acceleration,covs,interval", [
    ([5.5, 5.6], [1, 1], [PRECISE, PRECISE], (4.70215561, 6.39784439)),
    ([5, 6], [1, 1], [PRECISE, PRECISE], (0., 13.97844641)),
    ([50, 5.05], [10, 1], [IDENTITY, IDENTITY], (4.16511828, 6.23130233)),
    ([10, 10], [-3, -3.1], [IDENTITY, IDENTITY], (33.15288629, math.inf)),
    ([10, 10], [-3, -3.1], [IDENTITY, np.diag([1.01, 1])], (33.15201516, math.inf)),
    ([10, 10], [-3, -3.1], [IDENTITY, MISMATCH], (0., math.inf)),
])
def test_pressure_controls(force, acceleration, covs, interval):
    result = determinant_rise_set(force, acceleration, covs)
    assert len(result.intervals) == 1
    assert result.intervals[0] == pytest.approx(interval, rel=2e-7)


def test_growing_coherent_heterogeneous_pair_uses_only_instrument_floor():
    widths = []
    for amplitude in (10., 100., 1000.):
        values = [amplitude, amplitude]
        result = determinant_rise_set(values, values, [IDENTITY, MISMATCH])
        assert result.angular_cost_cap == 0.
        assert result.physical_minimum == 0.
        (lo, hi), = result.intervals
        assert 0 < lo < 1 < hi < math.inf
        for endpoint in (lo, hi):
            # Evaluate the raw, two-instrument residual cost independently.
            raw = (amplitude*(1-endpoint))**2
            cost = raw * (1/(1+endpoint**2) + 1/(4+endpoint**2))
            assert cost == pytest.approx(chi2.ppf(.95, 1), rel=2e-10)
        widths.append((hi-lo)*amplitude)
    assert widths[-1] == pytest.approx(widths[-2], rel=2e-4)


def test_exact_zero_and_fading_readings():
    for small in (0., 1e-7):
        result = determinant_rise_set([10, small], [10, small], [IDENTITY, MISMATCH])
        assert result.intervals == ((0., math.inf),)


def test_exchange_and_unit_changes_on_correlated_instruments():
    rows = np.array([[8., 3.], [6., 2.3]])
    covs = np.array([[[1.2, -.3], [-.3, .7]], [[.7, .1], [.1, .5]]])
    original = determinant_rise_set(*rows.T, covs)
    swapped = determinant_rise_set(*rows[::-1].T, covs[::-1])
    assert original.rise_allowance == pytest.approx(swapped.rise_allowance)
    assert np.asarray(original.intervals) == pytest.approx(np.asarray(swapped.intervals))
    scale = np.diag([3., .5])
    converted = determinant_rise_set(*(rows @ scale).T, scale @ covs @ scale)
    assert converted.rise_allowance == pytest.approx(original.rise_allowance)
    assert np.asarray(converted.intervals) == pytest.approx(np.asarray(original.intervals)*6)


def test_circle_bounds_at_simple_and_triple_zeros():
    # Each sublevel is a union of at most four arcs (two degree-2 harmonics).
    # The uniform grid therefore estimates its probability to within 8/n.
    n = 65536
    phi = 2*math.pi*np.arange(n)/n
    share = .0375
    delta = math.sin(math.pi*share/2)
    universal = math.sin(math.pi*share/4)**3/(8*math.sqrt(2))
    for phase in (0., .3, math.pi/2):
        for amplitude in (0., .0125, .2, -.5, 2., 50.):
            ratio = abs(amplitude)
            slope = (max(0., math.sqrt(1-(delta+ratio)**2)-2*ratio)
                     if delta+ratio < 1 else 0.)
            lower = max(universal, delta-ratio, min(delta, math.pi*share*slope/2))
            values = np.cos(phi-phase) + amplitude*np.sin(2*phi)
            assert np.mean(np.abs(values) <= lower) <= share + 8/n
