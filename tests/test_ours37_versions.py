"""The three rules that have gone under the name ours37, side by side.

    a   met/ours37a.py   exploration E21's first commit, 77f4c98 (30 Nov 2026, 20:46)
    b   met/ours37b.py   exploration E21's second commit, e7f2c37 (30 Nov, 22:35)
    c   met/ours37.py    on main since c656bcf (30 Nov, 23:30); its searches repaired at 5a6016c (2 Dec), rule unchanged

A letter is a rule: two versions have different letters when some input gets a different answer in exact
arithmetic. A repair of the code does not get one.

    one body     a, b: keep the masses whose rise above the least k is at most max{q, u k + a(c) k^2 / (l - k)},
                       a(c) = A(c) / (c - 1) from a stored calibration integral
                 c:    max{q / w, u k + b(c) k^2 / (l - k)}, w = min(1, c - 1), b(c) in closed form
    two bodies   a:    each body's p-values at its part of the split, combined
                 b, c: the two curves composed and the counts added, then the cut

Exploration E22's theorems are about the one-body rule of a and b. T85, T86, T87 and `problems/O20.md` are about c.

a and b were taken across from the branch unchanged on 2 Dec 2026, at Can's word (`problems/O18.md`, 2 Dec). Their
own tests, the branch's, are `tests/test_ours37a.py` and `tests/test_ours37b.py`. This file is Claude's: what is the
same in the three, what differs, and what is known to break in a and b, as strict xfails that name both numbers.
"""
import hashlib
import math
import sys
from pathlib import Path

import numpy as np
import pytest

import met.ours37a as version_a
import met.ours37b as version_b
from met.ours37 import closed_form_u_b_w, isotropic, lump, ours37, scalar

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from cut_level import calibrated_second_coefficient, central_miss      # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
ours37a, ours37b = version_a.e21_probe, version_b.e21_probe
EARLIER = {"a": version_a, "b": version_b}

# sha256 of explore/e21_positive_sublevel.py on explore/e21-positive-sublevel at 77f4c98 and at e7f2c37
BRANCH_FILES = {
    "a": "cbaefd06444220b58ce9bc5a0f1aa600350bac1b24fa62fddc3f6ee11af05bc4",
    "b": "398c018543500d4271d13b564a8bd8eff8a35edf4e364506e0bd3b8aac552cd8",
}


def _ends(result):
    return [e for pair in result["intervals"] for e in pair]


def _direct(masses, sd=0.1):
    """Direct readings of a mass: the force to `sd` at an acceleration known to one part in a million."""
    return [scalar(m, 1.0, sd, 1e-6) for m in masses]


def _random_series(rng):
    n = int(rng.integers(1, 5))
    mass = float(np.exp(rng.normal()))
    push = float(rng.choice([0.0, 0.5, 2.0, 8.0]))
    size = float(rng.choice([0.3, 1.0, 3.0]))
    out = []
    for _ in range(n):
        d = rng.normal(size=3)
        d /= np.linalg.norm(d)
        force = mass * push * d + size * rng.normal(size=3)
        acceleration = push * d + size * rng.normal(size=3)
        out.append(isotropic(list(map(float, force)), list(map(float, acceleration)), 1.0, 1.0))
    return out


# --- what was taken across ----------------------------------------------------------------------------------------

@pytest.mark.parametrize("letter", ["a", "b"])
def test_the_earlier_versions_are_the_branch_files_byte_for_byte(letter):
    text = (ROOT / "met" / f"ours37{letter}.py").read_bytes()
    header, _, body = text.partition(b"# END OF HEADER\n")
    assert all(line.startswith(b"#") for line in header.splitlines())
    assert hashlib.sha256(body).hexdigest() == BRANCH_FILES[letter]


# --- what is the same ---------------------------------------------------------------------------------------------

@pytest.mark.parametrize("masses, ends", [
    ([5.5, 5.6], [4.91469, 6.18531]),
    ([5.0, 6.0], [0.0, 11.8531]),
    ([5.4, 5.5, 5.6, 5.45, 5.55, 5.5], [5.41998, 5.58002]),
])
def test_on_the_standing_scenes_the_three_return_one_set(masses, ends):
    for rule in (ours37a, ours37b, ours37):
        assert _ends(rule(_direct(masses))) == pytest.approx(ends, abs=1e-4)


def test_for_one_body_a_and_b_are_one_rule():
    rng = np.random.default_rng(3701)
    for _ in range(40):
        series = _random_series(rng)
        first, second = ours37a(series), ours37b(series)
        assert first["intervals"] == second["intervals"]
        assert first["point"] == second["point"]


# --- one body: where c differs from a and b -----------------------------------------------------------------------

def test_the_last_coefficient_at_one_3d_reading_is_1666_in_a_and_5927_in_c_and_the_root_is_1692():
    stored = version_a.exact_qF_and_A(3.0)[1] / 2.0
    exact = calibrated_second_coefficient(3.0)[0] / 2.0
    assert stored == pytest.approx(1665.97, abs=0.01)
    assert exact == pytest.approx(1692.13, abs=0.01)
    assert closed_form_u_b_w(3.0)[1] == pytest.approx(5927.03, abs=0.01)
    assert version_b.exact_qF_and_A(3.0) == version_a.exact_qF_and_A(3.0)


def test_c_is_wider_where_the_last_part_or_the_floor_matters():
    one_reading = [isotropic([5.0, 0.3, 0.0], [1.0, 0.0, 0.1], 0.1, 0.1)]
    assert _ends(ours37a(one_reading)) == pytest.approx([3.6404, 7.9257], abs=1e-3)       # last coefficient 1666
    assert _ends(ours37(one_reading)) == pytest.approx([3.5373, 8.4299], abs=1e-3)        # last coefficient 5927
    weak_pair = [scalar(10.0, 10.0, 1.0, 1.0), scalar(0.8, 0.8, 1.0, 1.0)]                # count 1.47, least 0
    assert _ends(ours37a(weak_pair)) == pytest.approx([0.7552, 1.3242], abs=1e-3)         # floor q
    assert _ends(ours37(weak_pair)) == pytest.approx([0.6596, 1.5160], abs=1e-3)          # floor q / 0.47


def test_c_keeps_every_mass_a_keeps():
    rng = np.random.default_rng(37)
    differ = 0
    for _ in range(60):
        series = _random_series(rng)
        inner, outer = ours37a(series)["intervals"], ours37(series)["intervals"]
        for lo, hi in inner:
            assert any(lo2 <= lo * (1 + 1e-9) + 1e-12 and hi * (1 - 1e-9) - 1e-12 <= hi2 for lo2, hi2 in outer)
        differ += _ends({"intervals": inner}) != pytest.approx(_ends({"intervals": outer}), rel=1e-6)
    assert differ >= 5


def _agreeing_pair(t):
    return [scalar(10.0, 10.0, 1.0, 1.0), scalar(t, t, 1.0, 1.0)]


def test_as_one_of_two_agreeing_readings_fades_c_widens_and_a_jumps():
    """(10, 10) beside (t, t), unit errors: they agree exactly, so the least is zero and only the floor acts. a's
    floor is q at every count above one: the set stays [0.755, 1.324] and would jump to every mass at a count of
    one; in a's code it jumps at a count of 1.2907, where the stored coefficient overflows. c's floor is
    q / (c - 1): the set widens as the count falls."""
    above, below = ours37a(_agreeing_pair(0.5861)), ours37a(_agreeing_pair(0.5860))
    assert above["m_eff"] == pytest.approx(1.2907, abs=1e-4)
    assert _ends(above) == pytest.approx([0.7549, 1.3248], abs=1e-3)
    assert _ends(ours37a(_agreeing_pair(2.0))) == pytest.approx([0.7587, 1.3180], abs=1e-3)
    assert below["is_full_ray"]
    assert _ends(ours37(_agreeing_pair(0.5861))) == pytest.approx(_ends(ours37(_agreeing_pair(0.5860))), rel=1e-3)
    sets = [ours37(_agreeing_pair(t))["intervals"][0] for t in (2.0, 1.0, 0.7, 0.5, 0.45)]
    widths = [math.log(hi / lo) for lo, hi in sets]
    assert widths == sorted(widths)
    assert sets[-1] == pytest.approx((0.4906, 2.0383), abs=1e-3)


def _floor_set(t, count):
    """The rule of c on the exactly agreeing pair, by hand: (100 + t^2)(1 - m)^2 / (1 + m^2) <= q / (count - 1)."""
    r = 3.841458820694124 / (count - 1.0) / (100.0 + t * t)
    root = math.sqrt(r * (2.0 - r))
    return (1.0 - root) / (1.0 - r), (1.0 + root) / (1.0 - r)


def test_the_hand_computed_floor_set_is_the_code_set_at_a_count_of_1_18():
    result = ours37(_agreeing_pair(0.45))
    assert result["m_eff"] == pytest.approx(1.18331, abs=1e-5)
    assert _ends(result) == pytest.approx(_floor_set(0.45, result["m_eff"]), rel=1e-9)


@pytest.mark.xfail(strict=True, reason="found 2 Dec: at a count of 1.1617 the rule of c keeps [0.4633, 2.1583] on "
                                       "this pair (least zero, floor q / 0.1617); the code keeps every mass, "
                                       "because below a count of 1.177 its last coefficient is stored as "
                                       "infinity and the least it finds is 6e-30, not zero")
def test_c_code_follows_its_rule_on_exactly_agreeing_readings_at_a_count_near_one():
    result = ours37(_agreeing_pair(0.42))
    assert result["m_eff"] == pytest.approx(1.16172, abs=1e-5)
    assert _floor_set(0.42, result["m_eff"]) == pytest.approx((0.4633, 2.1583), abs=1e-4)
    assert _ends(result) == pytest.approx(_floor_set(0.42, result["m_eff"]), rel=1e-6)


# --- two bodies: where a differs from b and c ---------------------------------------------------------------------

def test_two_bodies_lumped_a_combines_p_values_and_b_and_c_compose_the_curves():
    first = [isotropic([2.0, 0.1, 0.0], [1.0, 0.0, 0.05], 0.1, 0.1), isotropic([4.1, 0.0, 0.1], [2.0, 0.1, 0.0], 0.1, 0.1)]
    second = [isotropic([3.0, 0.0, 0.1], [1.0, 0.05, 0.0], 0.1, 0.1), isotropic([5.9, 0.1, 0.0], [2.0, 0.0, 0.1], 0.1, 0.1)]
    assert _ends(version_a.lump(first, second)) == pytest.approx([4.626, 5.426], abs=2e-3)
    assert _ends(version_b.lump(first, second)) == pytest.approx([4.682, 5.362], abs=2e-3)
    assert _ends(lump(first, second)) == pytest.approx([4.682, 5.362], abs=2e-3)


# --- what is known to break in a and b ----------------------------------------------------------------------------

@pytest.mark.xfail(strict=True, reason="the file says A(M, alpha) is the exact root of its calibration integral and "
                                       "its note gives 3386 at three directions; the root is 3384.27 and the code "
                                       "returns 3331.93, with which the rule at no push rejects 0.05031, not 0.05")
def test_the_stored_coefficient_is_the_root_of_its_integral():
    assert version_a.exact_qF_and_A(3.0)[1] == pytest.approx(calibrated_second_coefficient(3.0)[0], rel=1e-3)


def test_with_the_stored_coefficient_the_rule_at_no_push_rejects_a_little_more_than_its_level():
    stored = version_a.exact_qF_and_A(3.0)[1]
    assert stored == pytest.approx(3331.93, abs=0.01)
    assert central_miss(stored, 3.0) == pytest.approx(0.050313, abs=2e-6)
    assert central_miss(calibrated_second_coefficient(3.0)[0], 3.0) == pytest.approx(0.05, abs=1e-9)


@pytest.mark.parametrize("letter", ["a", "b"])
@pytest.mark.xfail(strict=True, reason="L3: three readings (10, 8) with the force unit multiplied by 2^-47 keep "
                                       "[1.04537, 1.50567] around 1.25 in the old unit; the code returns the one "
                                       "point 1.21596 (E22's export audit; repaired in c, tests/test_ours37_units.py)")
def test_a_change_of_the_force_unit_leaves_the_set_alone(letter):
    s = 2.0 ** -47
    result = EARLIER[letter].e21_probe([scalar(10.0 * s, 8.0, s, 1.0) for _ in range(3)])
    assert [e / s for e in _ends(result)] == pytest.approx([1.04537347, 1.50566671], rel=1e-6)
    assert result["point"] / s == pytest.approx(1.25, rel=1e-6)


@pytest.mark.parametrize("letter", ["a", "b"])
@pytest.mark.xfail(strict=True, reason="three readings (2^54, 1) have their least at the mass 2^54 and keep every "
                                       "mass from 0.469 * 2^54 up; the code returns infinite mass and the set "
                                       "{infinity} (E22's export audit; repaired in c)")
def test_a_large_finite_mass_is_the_point(letter):
    m0 = 2.0 ** 54
    result = EARLIER[letter].e21_probe([scalar(m0, 1.0, 1.0, 1.0) for _ in range(3)])
    assert result["point"] == pytest.approx(m0, rel=1e-6)
    assert result["intervals"][0][0] == pytest.approx(0.469134 * m0, rel=1e-4)


def test_c_on_the_same_two_inputs():
    s = 2.0 ** -47
    result = ours37([scalar(10.0 * s, 8.0, s, 1.0) for _ in range(3)])
    assert [e / s for e in _ends(result)] == pytest.approx([1.04537347, 1.50566671], rel=1e-8)
    m0 = 2.0 ** 54
    result = ours37([scalar(m0, 1.0, 1.0, 1.0) for _ in range(3)])
    assert result["point"] == pytest.approx(m0, rel=1e-12)
    assert result["intervals"][0][0] == pytest.approx(0.469134 * m0, rel=1e-5)
