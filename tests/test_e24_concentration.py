"""Finite checks for the identities and limiting predictions in E24."""
import math
from statistics import NormalDist

import numpy as np
import pytest
from scipy.optimize import brentq
from scipy.stats import chi2

from met.ours37e_clr import exact_clr_p_arc


def test_angle_cost_rise_is_eigengap_times_squared_sine():
    rng = np.random.default_rng(371)
    t, v = rng.normal(size=(2, 30))
    t[0] += 8
    g = np.array([[t @ t, t @ v], [v @ t, v @ v]])
    eigvals, axes = np.linalg.eigh(g)
    best = math.atan2(axes[1, 1], axes[0, 1])
    for delta in np.linspace(-0.71, 0.79, 27):
        residual = v * math.cos(delta) - t * math.sin(delta)
        excess = residual @ residual - eigvals[0]
        assert excess == pytest.approx(np.diff(eigvals)[0] * math.sin(delta-best)**2)


@pytest.mark.parametrize("n,energy", [(3, 1e6), (1_000_000, 32_000)])
def test_interior_clr_edges_near_limiting_normal_width(n, energy):
    # Deterministic scatter with a typical residual length and nonzero score.
    # The second experiment has 0.032 signal energy per component.
    truth = math.pi / 4
    s = math.sqrt(n + energy)
    cross = 0.6 * s
    gap = math.hypot(energy, 2 * cross)
    best = truth + 0.5 * math.atan2(2 * cross, energy)
    rate = s / energy
    assert (best - truth) / rate == pytest.approx(0.6, abs=0.001)
    for h in (-2.15, -1.8, 1.8, 2.15):
        angle = best + rate * h
        delta = angle - truth
        along = n + energy * math.cos(delta)**2 + cross * math.sin(2*delta)
        d = gap * math.sin(rate*h)**2
        p = exact_clr_p_arc(d, along, angle, math.pi / 2, n)
        assert (p > 0.05) == (abs(h) < NormalDist().inv_cdf(0.975))


def test_same_conditional_lr_boundary_has_two_distinct_alternative_scores():
    phi = math.pi / 4
    c = brentq(lambda x: exact_clr_p_arc(x, 100, phi, math.pi/2, 3) - 0.05, 1e-5, 10)
    t = np.array([10., 0., 0.])
    scores = []
    for v in (np.array([math.sqrt(c), 0, 0]), np.array([0, math.sqrt(100+2*c), 0])):
        force, acceleration = (t+v)/math.sqrt(2), (t-v)/math.sqrt(2)
        if force @ acceleration >= 0:
            least = np.linalg.svd(np.column_stack((force, acceleration)), compute_uv=False)[-1]**2
        else:
            least = min(force @ force, acceleration @ acceleration)
        k = v @ v
        d = k - least
        assert d == pytest.approx(c)
        scores.append(d * (1 + k/(101 + k)))
    assert scores[1] > 1.4 * scores[0]


@pytest.mark.parametrize("truth", [0.0, 0.64, math.pi / 2])
def test_mixed_design_outer_bound_shrinks_as_amplitude_grows(truth):
    # Exact scalar Gaussian residuals for two different covariance blocks.
    # Test a superset of the CLR set: cost no larger than true cost plus q.
    sf, sa = np.array([0.6, 2.0]), np.array([1.7, 0.8])
    signal = np.array([1.0, -0.4])
    ef, ea = np.array([0.3, -1.3]), np.array([0.7, 0.9])
    noise = np.linalg.norm(np.r_[ef, ea])
    radius = noise + math.sqrt(noise**2 + chi2.ppf(0.95, 2))
    for amp in (20, 200, 2000):
        angles = np.clip(truth + np.linspace(-20, 20, 501) / amp, 0, math.pi/2)
        sn, cs = np.sin(angles)[:, None], np.cos(angles)[:, None]
        den = np.hypot(cs*sf, sn*sa)
        noiseless = amp * signal * np.sin(truth - angles)[:, None] / den
        residual = noiseless + (cs*sf*ef - sn*sa*ea) / den
        allowed = np.sum(residual**2, axis=1) <= noise**2 + chi2.ppf(0.95, 2)
        assert allowed.any() and not allowed.all()
        assert np.max(np.linalg.norm(noiseless[allowed], axis=1)) <= radius
        assert np.max(amp * abs(np.sin(angles[allowed] - truth))) <= radius / np.linalg.norm(
            signal / np.maximum(sf, sa)
        )
