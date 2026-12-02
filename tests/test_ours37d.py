"""ours37d (`met/ours37d.py`): ours37c without the switch (R-2026-12-02-4).

Claude's, 2 Dec 2026. What is carried is ours37c's, imported; these tests are about the one step that differs, the
quoted cut, and about what follows from removing the larger-of-two-cuts step. How often each version keeps the
true mass is in `tests/test_success_test.py` (T88).
"""
import math

import numpy as np
import pytest

from met.ours37 import Evidence, chi2_1_ppf, closed_form_u_b_w, isotropic, ours37, quote as quote_c, scalar
from met.ours37d import lump as lump_d, ours37d


def _series(rng, N, d, phi0, push):
    dirs = rng.normal(size=(N, d))
    dirs /= np.linalg.norm(dirs, axis=1, keepdims=True)
    F = math.sin(phi0) * (push / math.sqrt(N)) * dirs + rng.normal(size=(N, d))
    a = math.cos(phi0) * (push / math.sqrt(N)) * dirs + rng.normal(size=(N, d))
    return [isotropic(list(F[i]), list(a[i]), 1.0, 1.0) for i in range(N)]


def _inside(inner, outer, slack=1e-9):
    return all(any(lo >= a - slack and hi <= b + slack for a, b in outer) for lo, hi in inner)


def test_d_is_c_where_the_floor_is_not_the_larger_cut_and_inside_c_where_it_is():
    rng = np.random.default_rng(2026120237)
    same = smaller = 0
    for _ in range(48):
        N, d = int(rng.integers(2, 6)), int(rng.integers(1, 4))
        readings = _series(rng, N, d, float(rng.choice([0.2, math.pi / 4, 1.3])), float(rng.choice([3.0, 20.0, 80.0, 300.0])))
        c, dd = ours37(readings), ours37d(readings)
        assert dd["point"] == c["point"] and dd["k_min"] == c["k_min"] and dd["m_eff"] == c["m_eff"]
        assert not dd["is_empty"]
        if not math.isfinite(c["k_cut"]):
            continue
        u, b, w = closed_form_u_b_w(c["m_eff"], 0.05)
        k, l = c["k_min"], c["k_max"]
        if u * k + b * k * k / (l - k) >= chi2_1_ppf(0.95) / w:
            assert dd["k_cut"] == pytest.approx(c["k_cut"], rel=1e-12)
            assert dd["intervals"] == c["intervals"]
            same += 1
        else:
            assert dd["k_cut"] < c["k_cut"]
            assert _inside(dd["intervals"], c["intervals"])
            smaller += 1
    assert same >= 6 and smaller >= 6


def test_the_two_scenes_of_17_november_are_unchanged_and_six_agreeing_readings_get_narrower():
    near = [scalar(5.5, 1.0, 0.1, 1e-6), scalar(5.6, 1.0, 0.1, 1e-6)]
    far = [scalar(5.0, 1.0, 0.1, 1e-6), scalar(6.0, 1.0, 0.1, 1e-6)]
    six = [scalar(5.5 + 0.02 * (i - 2.5), 1.0, 0.1, 1e-6) for i in range(6)]
    assert ours37d(near)["intervals"][0] == pytest.approx((4.9147, 6.1853), abs=1e-3)      # Student's cut both
    assert ours37d(far)["intervals"][0] == pytest.approx((0.0, 11.853), abs=1e-2)
    assert ours37d(near)["intervals"] == ours37(near)["intervals"]
    # six readings spread less than their sigmas predict: c stops at the declared-sigma width, d does not
    assert ours37(six)["intervals"][0] == pytest.approx((5.42, 5.58), abs=2e-3)
    assert ours37d(six)["intervals"][0] == pytest.approx((5.4607, 5.5393), abs=2e-3)


def test_readings_that_agree_exactly_keep_the_best_mass_alone_whatever_the_sigmas():
    """What removing the floor does at its far end. With no leftover there is no allowance."""
    for sd in (0.1, 10.0):
        pair = [scalar(5.5, 1.0, sd, 1e-6 * sd), scalar(5.5, 1.0, sd, 1e-6 * sd)]
        out = ours37d(pair)
        assert len(out["intervals"]) == 1 and not out["is_empty"]
        assert out["intervals"][0] == pytest.approx((5.5, 5.5), abs=1e-6)
    three = [isotropic([2.0 * x, 0.0, 0.0], [x, 0.0, 0.0], 1.0, 1.0) for x in (3.0, 4.0, 5.0)]
    assert ours37d(three)["intervals"][0] == pytest.approx((2.0, 2.0), abs=1e-9)
    assert ours37(three)["intervals"][0] == pytest.approx((1.5002, 2.8326), abs=1e-3)       # c: the floor


def test_one_scalar_reading_keeps_every_mass_and_one_3d_reading_is_cut_by_its_own_misalignment():
    assert ours37d([scalar(5.5, 1.0, 0.1, 1e-6)])["is_full_ray"]
    one = [isotropic([10.0, 0.3, 0.0], [2.0, 0.05, -0.03], 0.1, 0.1)]
    assert ours37d(one)["intervals"][0] == pytest.approx((4.7702, 5.2537), abs=1e-3)
    assert ours37(one)["intervals"][0] == pytest.approx((4.5448, 5.5535), abs=1e-3)


def test_two_bodies_are_composed_as_in_c_and_cut_without_the_floor():
    rng = np.random.default_rng(2026120238)
    first, second = _series(rng, 3, 3, math.atan(2.0), 30.0), _series(rng, 3, 3, math.atan(0.5), 30.0)
    dd = lump_d(first, second, grid=121)
    assert isinstance(dd["evidence"], Evidence)
    c = quote_c(dd["evidence"])                      # c's cut of the same composed object
    assert dd["point"] == c["point"] and dd["k_min"] == c["k_min"] and dd["m_eff"] == c["m_eff"]
    assert not dd["is_empty"] and _inside(dd["intervals"], c["intervals"])
