"""Candidate sweeps, optional acceleration and resolution at large component counts."""
import math

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.special import gammaincc

from met import ours37e_clr as clr
from met.ours37e import isotropic, ours37e, prepare_p_value, scalar


def test_batch_broadcasts_through_block_boundaries():
    rises = np.linspace(0, 25, 600)
    energies = np.linspace(0, 100, 600)
    angles = np.array([[0.0], [0.73], [math.pi / 2]])
    p = clr.exact_clr_p_arc_many(rises, energies, angles, math.pi / 2, 6)
    for alpha in (0.01, 0.05, 0.5):
        assert np.array_equal(clr.clr_keeps_arc_many(rises, energies, angles, math.pi / 2, 6, alpha), p > alpha)
    for i, angle in enumerate(angles[:, 0]):
        for j in (0, 12, 511, 512, 599):
            assert p[i, j] == pytest.approx(
                clr.exact_clr_p_arc(rises[j], energies[j], angle, math.pi / 2, 6), abs=1e-13
            )


@pytest.mark.parametrize("count, energy", [(300, 1200), (30000, 33000), (300000, 600000)])
def test_large_count_quadrature_resolves_chi_square_transition(count, energy, monkeypatch):
    # Integrate the unsplit analytic pieces independently with adaptive QUADPACK.
    args = (3.84, energy, 0.785, 1.57, count)
    expected, segments = clr._clr_segments(*args)
    for lo, hi, left, right, scale in segments:
        def integrand(z):
            w = scale * (right - z) * (z - left)
            return math.exp(-z*z/2) * gammaincc((count-1)/2, w/2) / math.sqrt(2*math.pi)

        a, b = max(lo, -12), min(hi, 12)
        if a < b:
            expected += quad(integrand, a, b, epsabs=1e-13)[0]
    assert clr.exact_clr_p_arc(*args) == pytest.approx(expected, abs=1e-12)
    monkeypatch.setattr(clr, "np", None)
    assert clr.exact_clr_p_arc(*args) == pytest.approx(expected, abs=1e-10)


def test_prepared_candidate_evaluator_agrees_with_interval_report():
    readings = [scalar(4, 2, 0.5, 0.5), scalar(5, 2, 0.5, 0.5)]
    report = ours37e(readings)
    probe = prepare_p_value(readings)
    for m in (0, 0.01, 0.5, 1, 2, 3, 10, 1e12, math.inf):
        assert probe(m) == pytest.approx(report["p_at"](m), abs=1e-12)
        assert (probe(m) > 0.05) == any(lo <= m <= hi for lo, hi in report["intervals"])


def test_exact_aligned_mass_survives_when_angular_roundtrip_exceeds_interval_width():
    readings = [isotropic((3e16, 3e16, 0), (1e16, 1e16, 0), 1, 1)]
    report = ours37e(readings)
    assert report["p_at"](3) == prepare_p_value(readings)(3) == 1.0
    assert report["intervals"] == [(3.0, 3.0)]
    assert report["unresolved_float_edges"]


def test_sub_float_interval_retains_enclosure_when_no_float_mass_is_kept():
    from fractions import Fraction
    a = 1e25
    f = 3 * a
    truth = Fraction(f) / Fraction(a)  # exact ratio of the two stored measurements
    report = ours37e([isotropic((f, f, 0), (a, a, 0), 1, 1)])
    [(lo, hi)] = report["intervals"]
    assert Fraction(lo) < truth < Fraction(hi)
    assert hi - lo <= 3 * math.ulp(float(truth))
    assert report["unresolved_float_edges"]
