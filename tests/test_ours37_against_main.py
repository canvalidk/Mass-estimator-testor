"""ours37 (met/ours37.py, on main by pull request since 30 Nov 2026) against main's own code, for what it
carries: its curve against met.evidence (T73), its point against the curve's least (T81), adding the readings of
one body, a zero reading, two bodies composed before the cut against met.evidence's lump and common_force (T74),
and the kept set under a change of units, a rotation and the swap. Claude's check, 2 Dec 2026 (step 2a of the
harvest of explorations E21 and E22). The level of the kept set is not checked here.

Found by the check: when a part's count is at most one (one scalar reading, say), `lump_evidence` does not
compose its curve at all; the rule "at a count of one or less every mass is kept", which belongs to the quoted
set, is applied to what is carried. The strict xfail below states both numbers.
"""
import math

import numpy as np
import pytest

from met.evidence import Curve, common_force as main_common_force, leftover, lump as main_lump
from met.full import Reading
from met.ours37 import (
    Evidence,
    common_force_evidence,
    lump,
    lump_evidence,
    ours37,
)


def _series(rng, true_m=2.0, push=4.0, n=None, dmax=3, full=False):
    d = dmax if full else int(rng.integers(1, dmax + 1))
    out = []
    for _ in range(int(rng.integers(2, 6)) if n is None else n):
        k = d if full else int(rng.integers(1, d + 1))
        q, _ = np.linalg.qr(rng.normal(size=(d, d)))
        a = q[:, :k] @ rng.normal(size=k) * push
        mix = rng.normal(size=(2 * d, 2 * d))
        cov = 0.2 * (mix @ mix.T) / (2 * d) + 0.05 * np.eye(2 * d)
        y = np.concatenate([true_m * a, a]) + np.linalg.cholesky(cov) @ rng.normal(size=2 * d)
        out.append(Reading(y[:d], y[d:], 0.5 * (cov + cov.T), subspace=q[:, :k]))
    return out


def _scalar(force, acceleration, force_sd=0.1, acceleration_sd=0.02):
    return Reading([force], [acceleration], np.diag([force_sd ** 2, acceleration_sd ** 2]))


def _mass_reading(force, acceleration=1.0):
    """A direct reading of the mass, +- 0.1: the force to 0.1 at an acceleration known to one part in a million."""
    return _scalar(force, acceleration, 0.1, 1e-6)


def _ends(result):
    return [e for pair in result["intervals"] for e in pair]


def test_curve_least_and_point_agree_with_main_on_the_full_type():
    rng = np.random.default_rng(37)
    for _ in range(12):
        readings = _series(rng)
        carried, curve = Evidence.from_readings(readings), Curve(readings, scale=1.0)
        for m in (0.0, 0.05, 0.3, 1.0, 2.0, 6.0, 80.0, math.inf):
            assert carried.k_at_mass(m) == pytest.approx(float(curve(m)), rel=1e-10, abs=1e-10)
        out, ref = ours37(readings), leftover(readings, scale=1.0)
        assert out["k_min"] == pytest.approx(ref["least"], rel=1e-9, abs=1e-9)
        assert not out["point_is_convention"]
        assert out["point"] == pytest.approx(ref["mass"], rel=1e-6)


def test_readings_of_one_body_add_and_a_zero_reading_adds_nothing():
    rng = np.random.default_rng(3701)
    for _ in range(6):
        first, second = _series(rng), _series(rng, dmax=1)
        joined = Evidence.from_readings(first) + Evidence.from_readings(second)
        whole = Evidence.from_readings(first + second)
        assert joined.M_eff == pytest.approx(whole.M_eff, abs=1e-12)
        for m in (0.0, 0.05, 0.3, 1.0, 2.0, 6.0, 80.0, math.inf):      # by mass: the two charts need not be the same
            assert joined.k_at_mass(m) == pytest.approx(whole.k_at_mass(m), rel=1e-10, abs=1e-10)
    pair = [_mass_reading(5.5), _mass_reading(5.6)]
    zero = _mass_reading(0.0, acceleration=0.0)
    before, after = ours37(pair), ours37(pair + [zero])
    assert after["m_eff"] == before["m_eff"] == pytest.approx(2.0, abs=1e-9)
    assert after["intervals"] == before["intervals"]
    assert before["intervals"][0] == pytest.approx((4.91469, 6.18531), abs=1e-4)
    far = ours37([_mass_reading(5.0), _mass_reading(6.0)])
    assert far["point"] == pytest.approx(5.5, abs=1e-4)
    assert far["intervals"][0] == pytest.approx((0.0, 11.8531), abs=1e-3)
    six = ours37([_mass_reading(5.5 + 0.02 * (i - 2.5)) for i in range(6)])["intervals"][0]
    assert six[1] - six[0] == pytest.approx(2.0 * 1.959964 * 0.1 / math.sqrt(6.0), abs=1e-3)      # the Gaussian width


def test_counting_every_reading_entered_lets_a_zero_reading_narrow_the_set():
    """`count_mode="exact"` counts each reading entered. A zero reading leaves the curve alone and adds one to
    that count. 5.5 and 5.6, each +- 0.1: [4.915, 6.185] becomes [5.398, 5.702], a quarter of the width. 5 and 6:
    [0, 11.85] becomes [3.98, 7.02] with one zero reading and [5.17, 5.83] with ten."""
    pair = [_mass_reading(5.5), _mass_reading(5.6)]
    far = [_mass_reading(5.0), _mass_reading(6.0)]
    zero = _mass_reading(0.0, acceleration=0.0)
    assert ours37(pair, count_mode="exact")["intervals"][0] == pytest.approx((4.91469, 6.18531), abs=1e-4)
    out = ours37(pair + [zero], count_mode="exact")
    assert out["m_eff"] == pytest.approx(3.0)
    assert out["intervals"][0] == pytest.approx((5.39788, 5.70212), abs=1e-4)
    assert ours37(far + [zero], count_mode="exact")["intervals"][0] == pytest.approx((3.9788, 7.0212), abs=1e-3)
    assert ours37(far + [zero] * 10, count_mode="exact")["intervals"][0] == pytest.approx((5.1682, 5.8318), abs=1e-3)


def test_two_bodies_composed_before_the_cut_agree_with_main():
    rng = np.random.default_rng(3737)
    for _ in range(2):
        first = _series(rng, true_m=2.0, n=3, full=True)
        second = _series(rng, true_m=3.0, n=3, full=True)
        c1, c2 = Curve(first, scale=1.0), Curve(second, scale=1.0)
        joined, shared = lump_evidence(first, second), common_force_evidence(first, second)
        counts = Evidence.from_readings(first).M_eff + Evidence.from_readings(second).M_eff
        assert joined.M_eff == pytest.approx(counts - 1.0, abs=1e-12)        # the two leftover counts add
        for total in (0.0, 2.0, 5.0, 6.5, 60.0, math.inf):
            assert joined.k_at_mass(total) == pytest.approx(float(main_lump(c1, c2, total)[0]), rel=1e-7, abs=1e-7)
        for total in (0.0, 0.9, 1.2, 3.0, math.inf):
            assert shared.k_at_mass(total) == pytest.approx(
                float(main_common_force(c1, c2, total)[0]), rel=1e-7, abs=1e-7)


SECOND = [(3.0, 1.0), (3.1, 1.0), (2.95, 1.0)]


def test_a_part_with_two_scalar_readings_is_composed():
    first = [_scalar(2.0, 1.0), _scalar(2.05, 1.0)]
    second = [_scalar(*fa) for fa in SECOND]
    joined = lump_evidence(first, second)
    c1, c2 = Curve(first, scale=1.0), Curve(second, scale=1.0)
    for total in (3.0, 4.0, 5.0, 6.0, 8.0):
        assert joined.k_at_mass(total) == pytest.approx(float(main_lump(c1, c2, total)[0]), rel=1e-7)
    out = lump(first, second)
    assert out["intervals"][0] == pytest.approx((4.8440, 5.2432), abs=1e-3)


@pytest.mark.xfail(strict=True, reason=(
    "met/ours37.py states the carried composite as K1 [] K2 with the leftover counts added, before any cut. With "
    "one scalar reading of the first body (2.0 +- 0.1; count 1) and three of the second, at a total of 3.0 "
    "K1 [] K2 is 286.31 (met.evidence.lump) and lump_evidence returns 0.92: the first body's curve is left out "
    "whenever its count is at most one, and the quoted set for the sum is [2.81, inf] with the point a convention"))
def test_a_part_with_one_scalar_reading_is_composed_too():
    first = [_scalar(2.0, 1.0)]
    second = [_scalar(*fa) for fa in SECOND]
    assert Evidence.from_readings(first).M_eff == pytest.approx(1.0, abs=1e-9)
    joined = lump_evidence(first, second)
    c1, c2 = Curve(first, scale=1.0), Curve(second, scale=1.0)
    for total in (3.0, 4.0, 5.0, 6.0, 8.0):
        assert joined.k_at_mass(total) == pytest.approx(float(main_lump(c1, c2, total)[0]), rel=1e-6)


def _units(readings, s, t):
    out = []
    for r in readings:
        d = len(r.force)
        scale = np.diag([s] * d + [t] * d)
        out.append(Reading(np.asarray(r.force) * s, np.asarray(r.acceleration) * t, scale @ np.asarray(r.cov) @ scale))
    return out


def _rotated(readings, q):
    out = []
    for r in readings:
        d = len(r.force)
        both = np.block([[q, np.zeros((d, d))], [np.zeros((d, d)), q]])
        out.append(Reading(q @ np.asarray(r.force), q @ np.asarray(r.acceleration), both @ np.asarray(r.cov) @ both.T))
    return out


def _swapped(readings):
    out = []
    for r in readings:
        d = len(r.force)
        flip = np.block([[np.zeros((d, d)), np.eye(d)], [np.eye(d), np.zeros((d, d))]])
        out.append(Reading(np.asarray(r.acceleration), np.asarray(r.force), flip @ np.asarray(r.cov) @ flip.T))
    return out


def test_the_kept_set_follows_units_rotations_and_the_swap():
    """Moderate changes of units only; the code's failure at extreme ones is tests/test_ours37_units.py."""
    rng = np.random.default_rng(2037)
    for _ in range(10):
        readings = _series(rng, push=float(rng.choice([0.3, 1.0, 3.0])), n=4, full=True)
        base = ours37(readings)
        ends = _ends(base)
        s, t = 3.7, 0.41
        moved = ours37(_units(readings, s, t))
        q, _ = np.linalg.qr(rng.normal(size=(3, 3)))
        turned = ours37(_rotated(readings, q))
        flipped = ours37(_swapped(readings))
        back = sorted((1.0 / e if e > 0 else math.inf) if math.isfinite(e) else 0.0 for e in _ends(flipped))
        for other in (moved, turned, flipped):
            assert other["m_eff"] == pytest.approx(base["m_eff"], abs=1e-9)
            assert len(other["intervals"]) == len(base["intervals"])
        for e, e_units, e_turn, e_swap in zip(ends, _ends(moved), _ends(turned), back):
            if e == 0.0 or math.isinf(e):
                assert e_units == e and e_turn == e and e_swap == e
            else:
                assert e_units / (s / t) == pytest.approx(e, rel=1e-8)
                assert e_turn == pytest.approx(e, rel=1e-8)
                assert e_swap == pytest.approx(e, rel=1e-8)


def test_the_kept_set_is_a_cut_of_the_curve_and_holds_its_least():
    """Never empty, and a mass is kept exactly when the curve there is at or below one height."""
    rng = np.random.default_rng(377)
    masses = np.concatenate([[0.0], np.geomspace(1e-3, 1e3, 241), [math.inf]])
    for _ in range(10):
        readings = _series(rng, push=float(rng.choice([0.2, 1.0, 4.0])))
        out = ours37(readings)
        assert out["intervals"]
        if not out["point_is_convention"]:
            assert any(lo <= out["point"] <= hi for lo, hi in out["intervals"])
        carried, cut = out["evidence"], out["k_cut"]
        for m in masses:
            height = carried.k_at_mass(m)
            inside = any(lo <= m <= hi for lo, hi in out["intervals"])
            if abs(height - cut) > 1e-6 * max(1.0, cut):
                assert inside == (height <= cut)


def test_as_the_declared_noise_shrinks_on_readings_no_mass_explains_the_set_stops_moving():
    """T30's row: bounded confidence that does not vanish. The least, the greatest and the allowance all scale as
    one over the noise variance, so the kept set, in units of mass, no longer depends on the declared noise."""
    far = [ours37([_scalar(5.0, 1.0, s, 1e-5 * s), _scalar(6.0, 1.0, s, 1e-5 * s)]) for s in (0.1, 1e-3, 1e-5)]
    for result in far:
        assert result["point"] == pytest.approx(5.5, rel=1e-9)
        assert _ends(result) == pytest.approx([0.0, 11.8531], abs=1e-4)
    two = []
    for s in (0.1, 1e-3, 1e-6):
        cov = s * s * np.eye(6)
        two.append(ours37([Reading([5.0, 0.3, 0.0], [1.0, 0.0, 0.0], cov), Reading([6.0, 0.0, -0.2], [1.0, 0.0, 0.1], cov)]))
    for result in two:
        assert result["point"] == pytest.approx(5.56406, rel=1e-6)
        assert _ends(result) == pytest.approx([4.78134, 6.64002], abs=1e-5)
    assert two[2]["k_min"] == pytest.approx(1e10 * two[0]["k_min"], rel=1e-6)

