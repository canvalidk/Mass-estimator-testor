"""Two inputs on which met/ours36.py does not return what the pages ask of a kept set.

Found by exploration E20 (`explore/e20-ours36-nonemptiness`, Codex, 29-30 Nov; its T82 (19) and its note on
main's T82 (15)); reproduced on main's code by Claude, 2 Dec 2026. `met/ours36.py` is a probe and is left as it
is; `met/ours37.py` was written to answer these two (`tests/test_ours37.py`). Each test states what is asked and
is a strict xfail naming what the code returns.
"""
import math

import pytest

from met.ours36 import Reading, ours36, scalar


@pytest.mark.xfail(strict=True, reason="the kept set is never empty (R-2026-11-24-4): ours36 returns no mass, "
                                       "intervals == [], with its own point at infinite mass and a least of 100")
def test_one_correlated_3d_reading_keeps_some_mass():
    rho = -49.0 / 50.0
    covariance = [[1.0 if i == j else (rho if abs(i - j) == 3 else 0.0) for j in range(6)] for i in range(6)]
    result = ours36([Reading([10.0, 0.0, 0.0], [-10.0, 0.0, 0.0], covariance)])
    assert math.isinf(result["point"]) and result["k_min"] == pytest.approx(100.0)
    assert not result["is_empty"]


@pytest.mark.xfail(strict=True, reason="masses next to the best mass cost barely more than it and are kept "
                                       "(T82 (15)): ours36 returns the two end points alone, [(0, 0), (inf, inf)]")
def test_the_opposed_pair_keeps_large_finite_masses_beside_infinite_mass():
    result = ours36([scalar(10.0, -3.0, 1.0, 1.0), scalar(10.0, -3.1, 1.0, 1.0)])
    assert math.isinf(result["point"])
    assert any(lo <= 1e9 <= hi for lo, hi in result["intervals"])
