"""`met/ours37.py` against a change of units (L3), on readings that agree exactly.

Found by exploration E22 (`explore/e22-ours37-proof`, `explore/e22_export_audit.md`, Codex, 30 Nov) in E21's code;
reproduced by Claude on main's `met/ours37.py`, 2 Dec 2026. The rule on the exact curve is covariant; the code's
search for the ends of the kept set is not. Both numbers are left as they are (README, "How work gets into the
tester", rule 5): the tests that state the disagreement are strict xfails.

Three scalar readings (F, a) = (10, 8), unit standard errors. With the force unit multiplied by s the readings are
(10 s, 8) with standard errors (s, 1), and the same mass has coordinate m = 1.25 s. In u = m / s the curve is
K = 3 (10 - 8 u)^2 / (1 + u^2), its least is 0 at u = 1.25, and the 95% set is 3 (10 - 8 u)^2 <= q (1 + u^2) with
q = 3.841459: u in [1.04537347, 1.50566671], whatever s is.
"""
import math

import pytest

from met.ours37 import ours37, scalar

EXACT = (1.04537347, 1.50566671)


def _exact_interval(q=3.841458820694124):
    # 3 (10 - 8u)^2 = q (1 + u^2)  <=>  (192 - q) u^2 - 480 u + (300 - q) = 0
    a, b, c = 192.0 - q, -480.0, 300.0 - q
    disc = math.sqrt(b * b - 4.0 * a * c)
    return (-b - disc) / (2.0 * a), (-b + disc) / (2.0 * a)


def _kept(s):
    r = ours37([scalar(10.0 * s, 8.0, s, 1.0) for _ in range(3)])
    return r, [(lo / s, hi / s) for lo, hi in r["intervals"]]


def test_the_exact_interval_is_the_one_stated():
    lo, hi = _exact_interval()
    assert lo == pytest.approx(EXACT[0], abs=1e-8)
    assert hi == pytest.approx(EXACT[1], abs=1e-8)


@pytest.mark.parametrize("s", [1.0, 2.0 ** -20, 2.0 ** 20])
def test_moderate_unit_changes_leave_the_set_alone(s):
    r, kept = _kept(s)
    assert len(kept) == 1
    assert kept[0][0] == pytest.approx(EXACT[0], abs=1e-6)
    assert kept[0][1] == pytest.approx(EXACT[1], abs=1e-6)
    assert r["point"] / s == pytest.approx(1.25, abs=1e-6)


@pytest.mark.xfail(strict=True, reason=(
    "L3 on the exact curve gives u in [1.04537347, 1.50566671] at every s; at s = 2^-47 met/ours37.py returns "
    "the single point u = 1.21596008 and excludes the exact fit u = 1.25 (E22's export audit; the angle search "
    "works to an absolute tolerance, and the whole kept set lies within 1.1e-14 rad of zero in these units)"))
def test_force_unit_times_two_to_the_minus_47():
    r, kept = _kept(2.0 ** -47)
    assert len(kept) == 1
    lo, hi = kept[0]
    assert lo <= 1.25 <= hi
    assert lo == pytest.approx(EXACT[0], abs=1e-6)
    assert hi == pytest.approx(EXACT[1], abs=1e-6)


@pytest.mark.parametrize("power", [10, 20])
def test_the_large_mass_set_at_sizes_the_code_handles(power):
    # The loss is gradual, not a cliff at 2^54. Relative error of the point / of the lower end, measured 2 Dec:
    # 2^20: 9e-10 / 7e-9;  2^30: 2e-6 / 1e-6;  2^36: 3e-5 / 3e-3;  2^40: 4e-4 / 2e-4;  2^45: 1.4e-2, and the
    # lower end has moved up to the point (exact: 0.469134 of it).
    m0 = 2.0 ** power
    r = ours37([scalar(m0, 1.0, 1.0, 1.0) for _ in range(3)])
    lo, hi = r["intervals"][0]
    assert r["point"] == pytest.approx(m0, rel=1e-6)
    assert lo == pytest.approx(m0 / (1.0 + math.sqrt(3.841458820694124 / 3.0)), rel=1e-5)
    assert math.isinf(hi)


@pytest.mark.xfail(strict=True, reason=(
    "three readings (F, a) = (2^54, 1), unit standard errors: the curve is 3 (F - m)^2 / (1 + m^2), least 0 at "
    "the finite mass m = 2^54, and the exact 95% set is every m >= 2^54 / (1 + sqrt(q / 3)) = 0.469134 * 2^54 "
    "(the acceleration is one standard error from zero, so the set runs to infinity); met/ours37.py returns the "
    "point infinity and the single-point set {infinity}, which leaves out 2^54 (E22's export audit: every kept "
    "angle falls inside the code's snap to infinity)"))
def test_a_large_finite_mass_is_kept_and_is_the_point():
    m0 = 2.0 ** 54
    r = ours37([scalar(m0, 1.0, 1.0, 1.0) for _ in range(3)])
    assert r["point"] == pytest.approx(m0, rel=1e-6)
    assert len(r["intervals"]) == 1
    lo, hi = r["intervals"][0]
    assert lo == pytest.approx(m0 / (1.0 + math.sqrt(3.841458820694124 / 3.0)), rel=1e-6)
    assert math.isinf(hi)
