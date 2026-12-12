"""Seeded split-search regression for the vectorized and stdlib two-body paths."""
import sys

import pytest

import met.ours37e as estimator
from met.ours37 import Evidence


@pytest.mark.parametrize("stdlib_only", [True, False])
def test_asymmetric_correlated_split_counts(monkeypatch, stdlib_only):
    if stdlib_only:
        monkeypatch.setitem(sys.modules, "numpy", None)
    first = Evidence.from_readings(
        [estimator.Reading((2.0,), (0.9,), ((1.0, 0.6), (0.6, 1.0)))],
        grid=17, count_mode="exact",
    )
    second = Evidence.from_readings(
        [estimator.Reading((1.5,), (0.85,), ((1.0, -0.4), (-0.4, 0.5)))],
        grid=17, count_mode="exact",
    )
    g1, g2 = map(estimator._analyze_common_geometry, (first, second))
    k1, k2 = first.extrema()[1], second.extrema()[1]
    # Seeded exceedances + one, recorded from PR #8's original scalar implementation.
    expected = (2, 1, 23, 62, 14, 11)
    for mass, numerator in zip((0.0, 1.0, 2.0, 4.0, 12.0, 120.0), expected):
        p = estimator._two_body_lump_p(first, second, mass, k1, k2, g1, g2, draws=61, seed=19)
        assert p == numerator / 62


def test_common_force_reuses_dual_for_quote_and_mass_sweep(monkeypatch):
    a = [estimator.scalar(5.0, 1.0, 0.1, 1e-6)]
    b = [estimator.scalar(3.0, 1.0, 0.1, 1e-6)]
    evidence = estimator.common_force_evidence(a, b, grid=31)
    dual = estimator.quote(evidence._common_force_dual, draws=41, seed=7)

    def unexpected_rebuild(*args, **kwargs):
        pytest.fail("the reciprocal evidence was already prepared")

    monkeypatch.setattr(estimator, "lump_evidence", unexpected_rebuild)
    result = estimator.quote(evidence, draws=41, seed=7)
    assert result["evidence"] is evidence
    for (lo, hi), (dual_lo, dual_hi) in zip(result["intervals"], reversed(dual["intervals"])):
        assert (lo, hi) == pytest.approx((1 / dual_hi, 1 / dual_lo))
    evaluate = estimator.prepare_p_value(evidence, draws=41, seed=7)
    for mass in (1.7, 1.9, 2.0):
        assert evaluate(mass) == dual["p_at"](1 / mass) == result["p_at"](mass)
