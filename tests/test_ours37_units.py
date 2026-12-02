"""`met/ours37.py` under a change of units (L3) and at masses far from one in the units used.

History. Exploration E22 (`explore/e22-ours37-proof`, `explore/e22_export_audit.md`, Codex, 30 Nov) found in E21's
code that a change of the force unit by 2^-47 made three readings that agree exactly return one point that was not
their own fit, and that a mass of 2^54 in the units used was returned as infinity. Claude reproduced both on main's
`met/ours37.py` on 2 Dec 2026 (strict xfails in this file, commit `cae8834`) and repaired the code the same day:

- the chart is in noise units: the mass at angle phi is scale * tan(phi), with the scale taken from the declared
  covariances, so the angles the search works with are the same in every choice of units;
- each half of the arc is searched on the chart where it lies next to zero (the masses above the scale on the
  swapped chart), with tolerances relative to the angle, so a very large mass keeps as many digits as a very
  small one;
- a tie between two least values is judged against the least itself, not against the curve's greatest value.

The rule was never at fault. What is left is in the last test: sizes whose squares overflow a double.

The reference here is exact rational arithmetic on the readings as given, then 80 decimal digits; it uses nothing
from `met/` but the three coefficients of the allowance.
"""
import math
import random
from decimal import Decimal, getcontext
from fractions import Fraction

import pytest

from met.ours37 import chi2_1_ppf, closed_form_u_b_w, isotropic, ours37, scalar

getcontext().prec = 80
Q = 3.841458820694124
EXACT = (1.04537347, 1.50566671)


def _dec(x):
    f = Fraction(x)
    return Decimal(f.numerator) / Decimal(f.denominator)


def reference(pairs, count):
    """Unit noise shape. pairs: (F vector, a vector). The best mass, the least, and the ends of the kept set
    K(m) <= cut, i.e. (B - cut) m^2 - 2 C m + (A - cut) <= 0, to 80 digits (C > 0 and a finite set assumed)."""
    A = _dec(sum(Fraction(x) ** 2 for F, a in pairs for x in F))
    B = _dec(sum(Fraction(x) ** 2 for F, a in pairs for x in a))
    C = _dec(sum(Fraction(x) * Fraction(y) for F, a in pairs for x, y in zip(F, a)))
    rho = (((A - B) / 2) ** 2 + C * C).sqrt()
    least, greatest = (A + B) / 2 - rho, max(A, B)
    best = ((A - B) + ((A - B) ** 2 + 4 * C * C).sqrt()) / (2 * C)
    u, b, w = (_dec(v) for v in closed_form_u_b_w(float(count), 0.05))
    cut = min(greatest, least + max(_dec(chi2_1_ppf(0.95)) / w, u * least + b * least * least / (greatest - least)))
    root = (C * C - (B - cut) * (A - cut)).sqrt()
    ends = sorted(((C - root) / (B - cut), (C + root) / (B - cut)))
    return best, least, ends


def _exact_interval():
    # 3 (10 - 8u)^2 = Q (1 + u^2)  <=>  (192 - Q) u^2 - 480 u + (300 - Q) = 0
    a, b, c = 192.0 - Q, -480.0, 300.0 - Q
    disc = math.sqrt(b * b - 4.0 * a * c)
    return (-b - disc) / (2.0 * a), (-b + disc) / (2.0 * a)


def test_the_exact_interval_is_the_one_stated():
    lo, hi = _exact_interval()
    assert lo == pytest.approx(EXACT[0], abs=1e-8)
    assert hi == pytest.approx(EXACT[1], abs=1e-8)


@pytest.mark.parametrize("s", [1.0, 2.0 ** -20, 2.0 ** 20, 2.0 ** -47, 2.0 ** 47, 2.0 ** -200, 2.0 ** 200, 1e-9, 3.7e11,
                               1e-150, 7.3e150])
def test_a_change_of_the_force_unit_leaves_the_set_alone(s):
    """Three scalar readings (F, a) = (10, 8), unit standard errors; the force unit multiplied by s. In u = m / s
    the curve is 3 (10 - 8u)^2 / (1 + u^2) and the 95% set is [1.04537347, 1.50566671] whatever s is. At
    s = 2^-47 the code used to return the single point u = 1.21596008."""
    r = ours37([scalar(10.0 * s, 8.0, s, 1.0) for _ in range(3)])
    lo, hi = _exact_interval()
    assert len(r["intervals"]) == 1
    assert r["intervals"][0][0] / s == pytest.approx(lo, rel=1e-11)
    assert r["intervals"][0][1] / s == pytest.approx(hi, rel=1e-11)
    assert r["point"] / s == pytest.approx(1.25, rel=1e-12)
    assert not r["point_is_convention"]


@pytest.mark.parametrize("t", [2.0 ** -60, 1e7])
def test_a_change_of_the_acceleration_unit_leaves_the_set_alone(t):
    r = ours37([scalar(10.0, 8.0 * t, 1.0, t) for _ in range(3)])
    lo, hi = _exact_interval()
    assert r["intervals"][0][0] * t == pytest.approx(lo, rel=1e-11)
    assert r["intervals"][0][1] * t == pytest.approx(hi, rel=1e-11)
    assert r["point"] * t == pytest.approx(1.25, rel=1e-12)


@pytest.mark.parametrize("power", [10, 20, 30, 45, 54, 90, 150])
def test_a_large_finite_mass_is_kept_and_is_the_point(power):
    """Three readings (F, a) = (2^p, 1), unit standard errors: the curve is 3 (F - m)^2 / (1 + m^2), least 0 at
    m = 2^p, and the set is every m from the lower root of 3 (F - m)^2 = Q (1 + m^2) to infinity (the acceleration
    is one standard error from zero). At p = 54 the code used to return the point infinity and the set {infinity};
    at p = 45 its point was 1.4% off."""
    m0 = 2.0 ** power
    r = ours37([scalar(m0, 1.0, 1.0, 1.0) for _ in range(3)])
    a, b, c = Fraction(3) - Fraction(Q), -6 * Fraction(m0), 3 * Fraction(m0) ** 2 - Fraction(Q)
    lower = (-_dec(b) - (_dec(b) ** 2 - 4 * _dec(a) * _dec(c)).sqrt()) / (2 * _dec(a))
    assert r["point"] == pytest.approx(m0, rel=1e-12)
    assert not r["point_is_convention"]
    assert len(r["intervals"]) == 1
    assert r["intervals"][0][0] == pytest.approx(float(lower), rel=1e-10)
    assert math.isinf(r["intervals"][0][1])


@pytest.mark.parametrize("power", [20, 54, 150])
def test_a_very_small_mass_mirrors_a_very_large_one(power):
    big = ours37([scalar(2.0 ** power, 1.0, 1.0, 1.0) for _ in range(3)])
    small = ours37([scalar(1.0, 2.0 ** power, 1.0, 1.0) for _ in range(3)])
    assert small["point"] * big["point"] == pytest.approx(1.0, rel=1e-12)
    assert small["intervals"][0][0] == 0.0
    assert small["intervals"][0][1] * big["intervals"][0][0] == pytest.approx(1.0, rel=1e-10)


@pytest.mark.parametrize("d, n", [(1, 3), (3, 1), (3, 2)])
def test_against_an_eighty_digit_reference_as_the_force_grows(d, n):
    """Readings with ordinary noise on a force 2e5 to 2e22 noise units long: the point to twelve digits, the ends
    to ten."""
    rng = random.Random(5 + 10 * d + n)
    for m0 in (3.3e3, 3.3e6, 3.3e9, 3.3e12, 3.3e14, 3.3e17, 3.3e20):
        pairs = []
        for i in range(n):
            a = [(30.0 + rng.gauss(0, 1)) * (1 + 0.1 * i) * (1.0 if j == 0 else 0.3 * j) for j in range(d)]
            pairs.append(([m0 * x + rng.gauss(0, 1) for x in a], [x + rng.gauss(0, 1) for x in a]))
        best, least, ends = reference(pairs, d * n)
        r = ours37([isotropic(F, a, 1.0, 1.0) for F, a in pairs])
        assert r["point"] == pytest.approx(float(best), rel=1e-12)
        assert r["k_min"] == pytest.approx(float(least), rel=1e-5, abs=1e-9)
        assert len(r["intervals"]) == 1
        assert r["intervals"][0][0] == pytest.approx(float(ends[0]), rel=1e-10)
        assert r["intervals"][0][1] == pytest.approx(float(ends[1]), rel=1e-10)


def test_against_the_reference_when_both_channels_are_large():
    """Mass 1.7, two 3D readings, both vectors 1e2 to 1e11 noise units long: the kept set is 3e-11 of the point
    wide at the last size and its ends still agree to ten digits. (At 1e13 the least itself runs out of digits.)"""
    rng = random.Random(11)
    for size in (1e2, 1e5, 1e8, 1e11):
        pairs = []
        for i in range(2):
            a = [size * (1 + 0.3 * i) * (1.0 if j == 0 else 0.4 * j) + rng.gauss(0, 1) for j in range(3)]
            pairs.append(([1.7 * x + rng.gauss(0, 1) for x in a], [x + rng.gauss(0, 1) for x in a]))
        best, least, ends = reference(pairs, 6)
        r = ours37([isotropic(F, a, 1.0, 1.0) for F, a in pairs])
        assert r["point"] == pytest.approx(float(best), rel=1e-12)
        assert r["k_min"] == pytest.approx(float(least), rel=1e-4)
        assert r["intervals"][0][0] == pytest.approx(float(ends[0]), rel=1e-10)
        assert r["intervals"][0][1] == pytest.approx(float(ends[1]), rel=1e-10)


def test_a_zero_reading_of_another_instrument_changes_nothing_at_all():
    """The chart's scale leaves exact zero readings out, so appending one cannot move even the last digit (L20)."""
    pair = [scalar(5.5, 1.0, 0.1, 1e-6), scalar(5.6, 1.0, 0.1, 1e-6)]
    zero = scalar(0.0, 0.0, 0.3, 7.0)
    before, after = ours37(pair), ours37(pair + [zero, zero])
    assert after["intervals"] == before["intervals"]
    assert after["point"] == before["point"]
    assert after["k_cut"] == before["k_cut"]


def test_the_point_of_a_flat_curve_follows_the_units():
    """Where every mass is kept and the point is a convention, the convention is the declared scale, which changes
    with the units as a mass does (it was the number 1 in whatever units were in use)."""
    zeros = [scalar(0.0, 0.0, 0.2, 0.1), scalar(0.0, 0.0, 0.2, 0.1)]
    out = ours37(zeros)
    assert out["point_is_convention"] and out["point"] == pytest.approx(2.0)
    moved = ours37([scalar(0.0, 0.0, 0.2 * 1000.0, 0.1), scalar(0.0, 0.0, 0.2 * 1000.0, 0.1)])
    assert moved["point"] == pytest.approx(2000.0)


@pytest.mark.xfail(strict=True, reason=(
    "three readings (F, a) = (2^400, 1): the squares of the readings overflow a double, and met/ours37.py returns "
    "the point infinity where the least is at the finite mass 2^400. Right to 2^150 (1.4e45 noise units); the "
    "point is 0.1% off at 2^200. No measurement is this long in noise units; it is the code's edge, stated"))
def test_sizes_whose_squares_overflow():
    m0 = 2.0 ** 400
    r = ours37([scalar(m0, 1.0, 1.0, 1.0) for _ in range(3)])
    assert r["point"] == pytest.approx(m0, rel=1e-6)
