import math

import pytest

from met.ours34 import Reading, isotropic, scalar
from met.ours37 import Evidence
from met.ours37e_evidence import accelerate_evidence, prepare_evidence


@pytest.mark.parametrize("chart", [None, 0.24, 3.7])
@pytest.mark.parametrize("limited", [False, True])
def test_common_curve_and_projection_match_whitened_readings(chart, limited):
    spatial = ((1.0, 0.25), (0.25, 1.5))
    channel = ((4.0, 0.6), (0.6, 0.25))
    cov = tuple(tuple(channel[i//2][j//2] * spatial[i%2][j%2]
                      for j in range(4)) for i in range(4))
    subspace = ((0.6,), (0.8,)) if limited else None
    readings = [Reading((4, -1), (3, 2), cov, subspace),
                Reading((-7, 3), (-2, 0.5), cov, subspace)]
    direct = Evidence.from_readings(readings, grid=25, scale=chart, count_mode="exact")
    fast = prepare_evidence(readings, grid=25, scale=chart)
    energy = sum(x*x for pre, sw in direct._exact_terms for x in pre.zW)
    for original, reduced in [(direct, fast), (direct.swapped(), fast.swapped()),
                              (direct, accelerate_evidence(direct))]:
        assert reduced.clr_geometry()["e_tot"] == pytest.approx(energy, rel=1e-13)
        for j in range(24):
            phi = math.pi*j/46
            k = original.eval_k(phi)
            assert reduced.eval_k(phi) == pytest.approx(k, rel=2e-13)
            assert reduced.along_energy(phi) == pytest.approx(energy-k, rel=2e-13, abs=1e-13)
            sin, cos = math.sin(phi), math.cos(phi)
            curvature = sum(pre.eval_phi_pq(cos, sin)[2] if sw else pre.eval_phi_pq(sin, cos)[2]
                            for pre, sw in original._exact_terms)
            assert reduced.curvature(phi) == pytest.approx(curvature, rel=2e-13)
        assert reduced.extrema()[:3] == pytest.approx(original.extrema()[:3], rel=5e-8)


@pytest.mark.parametrize("push", [1e10, 1e14])
def test_small_leftover_survives_large_signals(push):
    # Reference from the physical residual at mass 2. A subtraction of Gram
    # energies would lose both halves of the squared scatter at this size.
    readings = [scalar(2*push + 1, push, 1, 1), scalar(2*push - 1, push, 1, 1)]
    ev = prepare_evidence(readings)
    assert ev.k_at_mass(2.0) == pytest.approx(0.4, rel=1e-13)
    assert ev.extrema()[1] == pytest.approx(0.4, rel=1e-13)
    assert ev.extrema()[0] == pytest.approx(2.0, rel=1e-12)
    assert ev.swapped().k_at_mass(0.5) == ev.k_at_mass(2.0)


@pytest.mark.parametrize("mass", [1, 2, 3])
def test_exact_fit_at_extreme_push(mass):
    a = (1e16, 1e16, 0)
    r = isotropic(tuple(mass*x for x in a), a, 1, 1)
    ev = prepare_evidence([r])
    assert ev.extrema()[0] == mass
    assert ev.k_at_mass(mass) < 1e-25
    assert ev.extrema()[1] < 1e-25


def test_zero_count_and_heterogeneous_pool_after_reduction():
    r = isotropic((10, 0), (4, 1), 0.4, 0.2)
    z = isotropic((0, 0), (0, 0), 12.0, 1.0)
    t = scalar(2.0, -0.3, 1, 1)
    fast = prepare_evidence([r, z], grid=11)
    assert fast.M_eff == 4 and fast.clr_geometry()["n"] == 2
    mixed = fast + prepare_evidence([t], grid=11)
    direct = Evidence.from_readings([r, z, t], grid=11, count_mode="exact")
    for mass in (0, 0.7, 3, math.inf):
        assert mixed.k_at_mass(mass) == pytest.approx(direct.k_at_mass(mass), rel=5e-12)


def test_point_only_and_unit_changes_preserve_conditional_probability():
    from met.ours37e import p_value
    r = isotropic((20.5, -2.0, 1.4), (4.1, -1.0, 0.6), 0.7, 0.2)
    mass = 4.65
    expected = p_value(prepare_evidence([r]), mass)
    assert 0.01 < expected < 0.99
    for factor in (1e-150, 1e-2, 1e150):
        ev = prepare_evidence([r.scaled(factor)], point_only=True)
        assert len(ev.K) == 2
        assert p_value(ev, mass*factor) == pytest.approx(expected, abs=2e-12)
