"""Regression checks for `tools/physics_benchmark.py` (pure stdlib)."""
import math
import random

import pytest

from met.ours37e import exact_clr_p_arc, prepare_p_value
from tools.physics_benchmark import (
    _common_k_and_extrema,
    _draw_correlated_3d,
    _make_correlated_reading,
    _theta_arc_and_pos,
    _tls_wald_interval_t,
    run_regime_2,
)


@pytest.mark.parametrize("rho", [-0.8, -0.4, 0.0, 0.4, 0.8])
def test_benchmark_correlated_scatter_matches_ours37e_to_machine_precision(rho):
    rng = random.Random(20261203 + int(round(10 * rho)))
    A, B, C, raw = _draw_correlated_3d(rng, 2, 1.0, 2.5, rho=rho)
    e_tot, k_of_t, _, k_min, _, _, _ = _common_k_and_extrema(A, B, C, rho)
    k1 = k_of_t(1.0)
    th1, arc = _theta_arc_and_pos(1.0, rho)
    p_fast = exact_clr_p_arc(max(0.0, k1 - k_min), max(0.0, e_tot - k1), th1, arc, 6)
    readings = [_make_correlated_reading(F, a, 1.0, 1.0, rho) for F, a in raw]
    p_lib = prepare_p_value(readings)(1.0)
    assert p_fast == pytest.approx(p_lib, abs=1e-12)


def test_tls_wald_matches_gum_propagation_at_strong_signal():
    # Aligned strong 1D-in-3D reading F = (50, 0, 0), a = (10, 0, 0), sigma_F = sigma_a = 1:
    # m_hat = 5.0; GUM variance = (1 + 25) / 100 = 0.26 -> SE = sqrt(0.26)
    A, B, C = 2500.0, 500.0, 100.0
    _, _, _, _, _, t_u, _ = _common_k_and_extrema(A, B, C, 0.0)
    assert t_u == pytest.approx(5.0, rel=1e-12)
    lo, hi = _tls_wald_interval_t(A, B, C, 0.0, t_u)
    expected_half = 1.959963984540054 * math.sqrt(0.26)
    assert 0.5 * (lo + hi) == pytest.approx(5.0, abs=1e-12)
    assert 0.5 * (hi - lo) == pytest.approx(expected_half, rel=1e-12)


def test_regime_2_misalignment_sweep_runs(capsys):
    run_regime_2()
    out = capsys.readouterr().out
    assert "REGIME 2:" in out
    assert "[0.753, 1.327]" in out
    assert "[0, inf]" in out
    assert "[0, 0.014] U [72.401, inf]" in out
