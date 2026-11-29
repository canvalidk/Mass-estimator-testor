"""A lumped body's set made by projecting a joint region of its two parts (T74 (7)).

Harvested 29 Nov 2026: exploration E14's E14-4, the `ours35` probe's `lump` (on main since 24 Nov, its
two-body sets not checked until now) and exploration E19's probe. The width under Fisher's combination and
the measurement on `ours35` are Claude's (`tools/two_body_projection.py`).
"""
import math
import sys
from pathlib import Path

import numpy as np
import pytest
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from two_body_projection import body, probe, width_factor_fisher, width_factor_squares      # noqa: E402


def test_the_projected_set_is_a_quarter_wider_with_squares_and_a_fifth_with_fishers_combination():
    assert width_factor_squares() == pytest.approx(1.2489, abs=1e-3)
    assert width_factor_fisher() == pytest.approx(1.2109, abs=1e-3)
    # so it keeps the true total more often than its level in the Gaussian limit
    assert 1 - 2 * stats.norm.sf(width_factor_squares() * 1.959964) == pytest.approx(0.9856, abs=1e-3)
    assert 1 - 2 * stats.norm.sf(width_factor_fisher() * 1.959964) == pytest.approx(0.9824, abs=1e-3)


def test_the_true_split_passing_is_enough_so_the_level_is_kept_by_construction():
    """Two exact normal scores, one for each part at its true mass: their squares add to chi-square with 2
    degrees, so the true pair is in the region in exactly 95% of series."""
    assert stats.chi2.cdf(stats.chi2.ppf(0.95, 2), 2) == pytest.approx(0.95)
    rng = np.random.default_rng(8)
    z = rng.normal(size=(200_000, 2))
    assert np.mean((z ** 2).sum(axis=1) <= stats.chi2.ppf(0.95, 2)) == pytest.approx(0.95, abs=0.002)


def test_ours35s_lumped_set_on_two_clean_bodies():
    """Recorded with 150 series a cell (`tools/two_body_projection.py`): the true total is kept in 0.993,
    0.993 and 1.000 of series at signals of 8, 2 and 0.5, and at 8 the set is 1.248 times as wide as the
    parts' widths added in quadrature. Here, one seeded pair of bodies at a signal of 8."""
    rng = np.random.default_rng(4)
    first, second = body(rng, 2.0, 6, 8.0), body(rng, 3.0, 6, 8.0)
    result = probe.lump(first, second, grid=41)
    (lo, hi), = result["set"]
    assert lo < 5.0 < hi and result["p_value"](5.0) > 0.05
    widths = [s[0][1] - s[0][0] for s in (first["set"], second["set"])]
    assert (hi - lo) / math.hypot(*widths) == pytest.approx(1.25, abs=0.08)
