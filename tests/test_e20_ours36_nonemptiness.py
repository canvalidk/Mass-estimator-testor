"""Checks for T82 (19)–(20) on the merged ours36 probe."""

import math

import pytest
from scipy.stats import beta, chi2

from met.ours36 import Reading, State, isotropic, ours36


def opposed_reading(amplitude):
    rho = -49 / 50
    covariance = [
        [1.0 if i == j else rho if abs(i - j) == 3 else 0.0 for j in range(6)]
        for i in range(6)
    ]
    return Reading([amplitude, 0, 0], [-amplitude, 0, 0], covariance)


def midpoint_reading():
    angle = math.pi / 4 + math.pi / 1440
    return isotropic(
        [10000 * math.sin(angle), 0, 0],
        [10000 * math.cos(angle), 0, 0],
        1, 1,
    )


def test_correlated_hill_maximum_compared_to_independent_beta_law():
    rho = -49 / 50
    energy = chi2.ppf(2 / 3, df=6)
    amplitude = math.sqrt((1 - rho) * energy / 2)
    result = ours36([opposed_reading(amplitude)])
    state = result["state"]
    assert state.E == pytest.approx(energy)
    assert state.M_eff == pytest.approx(2)
    assert state.K[0] == pytest.approx(amplitude**2)
    assert state.K[-1] == pytest.approx(amplitude**2)
    for phi, cost in zip(state.phi_grid, state.K):
        sine, cosine = math.sin(phi), math.cos(phi)
        expected = amplitude**2 * (sine + cosine)**2 / (1 - 2 * rho * sine * cosine)
        assert cost == pytest.approx(expected, abs=1e-12)
    best_fraction = 1 - min(state.K) / state.E
    best_tail = beta.cdf(best_fraction, state.M_eff / 2, state.M_eff / 2)
    assert best_tail == pytest.approx(1 / 100)
    assert best_tail < 1 / 80


@pytest.mark.xfail(strict=True, reason="T82 (19): R-2026-11-24-4 requires a member, but ours36 rejects the whole ray.")
def test_correlated_reading_has_a_nonempty_compatibility_set():
    assert ours36([opposed_reading(10)])["intervals"]


def test_orthogonal_endpoint_projections_exhaust_the_candidate_span():
    # Anisotropy and correlations within each channel are allowed. The signal
    # in the first reading is restricted to the diagonal in the plane.
    covariance = [
        [1, 0.5, 0, 0], [0.5, 2, 0, 0],
        [0, 0, 3, -0.4], [0, 0, -0.4, 1],
    ]
    component = 1 / math.sqrt(2)
    restricted = Reading([5, -1], [-4, 3], covariance, [[component], [component]])
    unrestricted = isotropic([0, 2, 3], [2, 1, -4], 1, 2)
    state = State.from_readings([restricted, unrestricted])
    assert state.M_eff > 1
    assert state.K[0] + state.K[-1] == pytest.approx(state.E)
    best_fraction = 1 - min(state.K) / state.E
    assert best_fraction >= 0.5 - 1e-12
    assert beta.cdf(best_fraction, state.M_eff / 2, state.M_eff / 2) >= 0.5 - 1e-12


@pytest.mark.parametrize(
    ("force", "acceleration", "phi"),
    [
        ([10, 0, 0], [10, 0, 0], math.pi / 4),  # interior
        ([3, 0, 0], [-10, 0, 0], 0),            # left endpoint
        ([10, 0, 0], [-3, 0, 0], math.pi / 2),  # right endpoint
        ([10, 0, 0], [0, 10, 0], math.pi / 4),  # every mass minimizes K
    ],
)
def test_best_mass_survives_with_orthogonal_endpoints(force, acceleration, phi):
    state = State.from_readings([isotropic(force, acceleration, 1, 1)])
    cost, score, _ = state.eval_phi(phi)
    assert cost == pytest.approx(min(state.K), abs=1e-12)
    if phi == 0:
        assert score <= 0
    elif phi == math.pi / 2:
        assert score >= 0
    else:
        assert score == pytest.approx(0, abs=1e-12)
    assert state.p_at_phi(phi) > 0.05


def test_grid_minimum_and_continuous_fit_on_aligned_midpoint():
    phi = math.pi / 4 + math.pi / 1440
    reading = midpoint_reading()
    coarse = ours36([reading])
    fine = ours36([reading], grid=721)
    assert coarse["k_min"] == pytest.approx((10000 * math.sin(math.pi / 1440))**2)
    assert coarse["point"] == pytest.approx(math.tan(phi))
    assert coarse["state"].p_at_phi(phi) == pytest.approx(1)
    assert fine["k_min"] == pytest.approx(0, abs=1e-12)
    lo, hi = fine["intervals"][0]
    assert lo == pytest.approx(math.tan(phi))
    assert hi == pytest.approx(math.tan(phi))


@pytest.mark.xfail(strict=True, reason="T82 (20): default grid misses the aligned best mass between two nodes.")
def test_exported_set_contains_the_aligned_best_mass():
    true_mass = math.tan(math.pi / 4 + math.pi / 1440)
    intervals = ours36([midpoint_reading()])["intervals"]
    assert any(lo <= true_mass <= hi for lo, hi in intervals)
