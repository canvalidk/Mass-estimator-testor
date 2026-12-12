"""ours37e (`met/ours37e.py`): Layer-1 curve with the exact Gaussian conditional LR cut.

Written 2 Dec 2026 (Antigravity, at Can's request). Pure Python stdlib + pytest (no numpy/scipy
required). Checks simulated 0.95 coverage on the 2 Dec success condition (R-2026-12-02-3 to -5;
T88 (2)), deterministic 1D quadrature accuracy across common & correlated geometries, misaligned
and anti-aligned 3D behavior, exact L3/L4/L16/L20/L25 symmetries, and two-body composition.
"""
from fractions import Fraction
import math
import random

import pytest

from met.ours34 import chi2_sf
from met.ours37 import Evidence
from met.ours37e import (
    Reading,
    common_force,
    common_force_known,
    exact_clr_p_arc,
    isotropic,
    lump,
    lump_evidence,
    lump_known,
    ours37e,
    p_value,
    prepare_p_value,
    quote,
    scalar,
)


def _draw_common_3d_abc(rng, N, phi0, push):
    s0, c0 = math.sin(phi0), math.cos(phi0)
    p_per = push / math.sqrt(N)
    A = B = C = 0.0
    for _ in range(N):
        for j in range(3):
            sig = p_per if j == 0 else 0.0
            f = s0 * sig + rng.gauss(0.0, 1.0)
            a = c0 * sig + rng.gauss(0.0, 1.0)
            A += f * f
            B += a * a
            C += f * a
    K0 = A * c0 * c0 - 2.0 * C * s0 * c0 + B * s0 * s0
    mid = 0.5 * (A + B)
    rho = math.hypot(0.5 * (A - B), C)
    kmin = max(0.0, mid - rho if C >= 0.0 else min(A, B))
    tau = max(0.0, A + B - K0)
    return max(0.0, K0 - kmin), tau, kmin


def _verdict(share, nsim, level=0.95, sds=3.5):
    slack = sds * math.sqrt(level * (1.0 - level) / nsim)
    return "under" if share < level - slack else "over" if share > level + slack else "at"


# --- 1. Decision-by-decision agreement & exact 0.95 coverage (2 Dec success condition) ---

def test_ours37e_intervals_match_exact_clr_p_decision_by_decision():
    rng = random.Random(2026120201)
    for _ in range(36):
        N = rng.choice([1, 2, 4])
        d = rng.choice([1, 3])
        phi0 = rng.choice([0.0, 0.2, 0.25 * math.pi, 1.3, 0.5 * math.pi])
        push = rng.choice([0.0, 1.0, 5.0, 20.0, 100.0])
        s0, c0 = math.sin(phi0), math.cos(phi0)
        p_per = push / math.sqrt(N)
        rs = []
        A = B = C = 0.0
        for _i in range(N):
            f = [s0 * (p_per if j == 0 else 0.0) + rng.gauss(0.0, 1.0) for j in range(d)]
            a = [c0 * (p_per if j == 0 else 0.0) + rng.gauss(0.0, 1.0) for j in range(d)]
            rs.append(isotropic(f, a, 1.0, 1.0))
            A += sum(x * x for x in f)
            B += sum(x * x for x in a)
            C += sum(x * y for x, y in zip(f, a))
        K0 = A * c0 * c0 - 2.0 * C * s0 * c0 + B * s0 * s0
        mid = 0.5 * (A + B)
        rho = math.hypot(0.5 * (A - B), C)
        kmin = max(0.0, mid - rho if C >= 0.0 else min(A, B))
        tau = max(0.0, A + B - K0)
        direct_keep = exact_clr_p_arc(max(0.0, K0 - kmin), tau, phi0, 0.5 * math.pi, N * d) > 0.05
        res = ours37e(rs)
        assert not res["is_empty"]
        m_true = math.inf if phi0 >= 0.5 * math.pi else math.tan(phi0)
        code_keep = any(lo <= m_true <= hi for lo, hi in res["intervals"])
        assert code_keep == direct_keep


@pytest.mark.parametrize("N, push", [
    (1, 0.0), (1, 5.0), (1, 100.0),
    (2, 0.0), (2, 0.5), (2, 2.0), (2, 10.0), (2, 30.0), (2, 1000.0),
    (10, 0.0), (10, 0.5), (10, 10.0), (10, 100.0),
])
def test_exact_level_at_every_push_3d(N, push):
    rng = random.Random(1000 + 37 * N + int(push))
    nsim = 2000
    phi0 = 0.25 * math.pi
    kept = 0
    for _ in range(nsim):
        obs, tau, _ = _draw_common_3d_abc(rng, N, phi0, push)
        if exact_clr_p_arc(obs, tau, phi0, 0.5 * math.pi, 3 * N) > 0.05:
            kept += 1
    assert _verdict(kept / nsim, nsim) == "at"


def test_exact_level_even_for_one_scalar_reading():
    rng = random.Random(2026120202)
    nsim = 2000
    phi0 = 0.4
    s0, c0 = math.sin(phi0), math.cos(phi0)
    for push in (0.0, 2.0, 20.0):
        kept = 0
        for _ in range(nsim):
            f = s0 * push + rng.gauss(0.0, 1.0)
            a = c0 * push + rng.gauss(0.0, 1.0)
            A, B, C = f * f, a * a, f * a
            K0 = A * c0 * c0 - 2.0 * C * s0 * c0 + B * s0 * s0
            mid = 0.5 * (A + B)
            rho = math.hypot(0.5 * (A - B), C)
            kmin = max(0.0, mid - rho if C >= 0.0 else min(A, B))
            tau = max(0.0, A + B - K0)
            if exact_clr_p_arc(max(0.0, K0 - kmin), tau, phi0, 0.5 * math.pi, 1) > 0.05:
                kept += 1
        assert _verdict(kept / nsim, nsim) == "at"


def test_exact_level_across_every_fifth_of_leftover():
    rng = random.Random(2026120203)
    nsim = 5000
    phi0 = 0.25 * math.pi
    pairs = []
    for _ in range(nsim):
        obs, tau, kmin = _draw_common_3d_abc(rng, 2, phi0, 30.0)
        hit = 1 if exact_clr_p_arc(obs, tau, phi0, 0.5 * math.pi, 6) > 0.05 else 0
        pairs.append((kmin, hit))
    pairs.sort()
    for g in range(5):
        share = sum(h for _, h in pairs[g * 1000 : (g + 1) * 1000]) / 1000.0
        assert _verdict(share, 1000) == "at"


# --- 2. Misaligned and anti-aligned 3D vectors, no ghosts, no point collapse ---

def test_misaligned_3d_vector_widens_continuously_and_splits_anti_aligned():
    widths = []
    for deg in (0, 45, 70):
        rad = math.radians(deg)
        r = [isotropic([10.0, 0.0, 0.0], [10.0 * math.cos(rad), 10.0 * math.sin(rad), 0.0], 1.0, 1.0)]
        res = ours37e(r)
        assert res["shape"] == "interval"
        lo, hi = res["intervals"][0]
        assert lo < 1.0 < hi
        widths.append(hi - lo)
    assert widths[0] < widths[1] < widths[2]

    # 90 deg perpendicular -> completely flat curve -> [0, inf]
    r90 = [isotropic([10.0, 0.0, 0.0], [0.0, 10.0, 0.0], 1.0, 1.0)]
    res90 = ours37e(r90)
    assert res90["is_full_ray"] and res90["intervals"] == [(0.0, math.inf)]

    # 120 deg and 180 deg anti-aligned -> split into [0, m_lo] U [m_hi, inf], rejecting hilltop m = 1
    for deg in (120, 180):
        rad = math.radians(deg)
        r = [isotropic([10.0, 0.0, 0.0], [10.0 * math.cos(rad), 10.0 * math.sin(rad), 0.0], 1.0, 1.0)]
        res = ours37e(r)
        assert res["shape"] == "disconnected"
        assert len(res["intervals"]) == 2
        assert res["intervals"][0][0] == 0.0 and math.isinf(res["intervals"][1][1])
        assert res["intervals"][0][1] < 0.1 and res["intervals"][1][0] > 10.0
        assert res["p_at"](1.0) < 1e-10
        assert res["p_at"](0.0) == 1.0 and res["p_at"](math.inf) == 1.0


def test_opposite_endpoint_ghost_is_rejected_at_m_true_zero():
    """Unlike scale-free / per-reading spherical rules (T82 (50)), ours37e rejects m = inf when F ~ 0, a = 100."""
    r = [
        isotropic([0.3, -0.4, 0.2], [70.0, 0.5, -0.3], 1.0, 1.0),
        isotropic([-0.2, 0.1, -0.5], [70.0, -0.2, 0.4], 1.0, 1.0),
    ]
    res = ours37e(r)
    assert res["intervals"][0][0] == 0.0 and res["intervals"][0][1] < 0.1
    assert res["p_at"](math.inf) < 1e-10


def test_exact_agreement_never_collapses_to_a_point():
    """Unlike ours37d, exact agreement (k = 0) respects the declared sigma and never shrinks to {m*}."""
    pair_sd10 = [scalar(5.5, 1.0, 10.0, 1e-5), scalar(5.5, 1.0, 10.0, 1e-5)]
    res = ours37e(pair_sd10)
    lo, hi = res["intervals"][0]
    assert lo == 0.0 and hi > 15.0

    three_3d = [isotropic([2.0 * x, 0.0, 0.0], [x, 0.0, 0.0], 1.0, 1.0) for x in (3.0, 4.0, 5.0)]
    res3 = ours37e(three_3d)
    lo3, hi3 = res3["intervals"][0]
    assert lo3 < 1.6 and hi3 > 2.6


# --- 3. Standing scenes (illustration of behavior, not pass/fail per R-2026-12-02-5) ---

def test_standing_scenes_and_single_scalar():
    near = [scalar(5.5, 1.0, 0.1, 1e-6), scalar(5.6, 1.0, 0.1, 1e-6)]
    far = [scalar(5.0, 1.0, 0.1, 1e-6), scalar(6.0, 1.0, 0.1, 1e-6)]
    six = [scalar(5.5 + 0.02 * (i - 2.5), 1.0, 0.1, 1e-6) for i in range(6)]
    one = [scalar(5.5, 1.0, 0.1, 1e-6)]

    r_near = ours37e(near)["intervals"][0]
    r_far = ours37e(far)["intervals"][0]
    r_six = ours37e(six)["intervals"][0]
    r_one = ours37e(one)["intervals"][0]

    # Exact Gaussian widths: 1.96 * 0.1 / sqrt(N)
    assert r_near == pytest.approx((5.55 - 0.13859, 5.55 + 0.13859), abs=1e-4)
    assert r_far == pytest.approx((5.50 - 0.13859, 5.50 + 0.13859), abs=1e-4)
    assert r_six == pytest.approx((5.50 - 0.08002, 5.50 + 0.08002), abs=1e-4)
    assert r_one == pytest.approx((5.50 - 0.19600, 5.50 + 0.19600), abs=1e-4)


# --- 4. Exact symmetries: L3 units, L4 swap, L16 rotations, L20 exact-zero, L25 blocks ---

def test_l3_unit_invariance_across_300_orders_of_magnitude():
    base = [
        isotropic([6.0, 0.5, -0.2], [2.0, 0.1, 0.1], 0.4, 0.2),
        isotropic([4.0, -0.3, 0.1], [1.4, 0.0, 0.2], 0.4, 0.2),
    ]
    r0 = ours37e(base)
    lo0, hi0 = r0["intervals"][0]
    for exp in (-150, -47, 45, 150):
        lam = 10.0 ** exp
        rs = ours37e([r.scaled(lam) for r in base])
        lo, hi = rs["intervals"][0]
        assert lo / lam == pytest.approx(lo0, rel=1e-12)
        assert hi / lam == pytest.approx(hi0, rel=1e-12)
        assert rs["point"] / lam == pytest.approx(r0["point"], rel=1e-8)


def test_l4_swap_symmetry():
    base = [
        isotropic([6.0, 0.5, -0.2], [2.0, 0.1, 0.1], 0.4, 0.2),
        isotropic([4.0, -0.3, 0.1], [1.4, 0.0, 0.2], 0.4, 0.2),
    ]
    swapped = [
        Reading(
            r.acceleration,
            r.force,
            tuple(tuple(r.cov[(i + 3) % 6][(j + 3) % 6] for j in range(6)) for i in range(6)),
        )
        for r in base
    ]
    r0 = ours37e(base)
    r_sw = ours37e(swapped)
    assert 1.0 / r_sw["intervals"][0][1] == pytest.approx(r0["intervals"][0][0], rel=1e-12)
    assert 1.0 / r_sw["intervals"][0][0] == pytest.approx(r0["intervals"][0][1], rel=1e-12)
    assert 1.0 / r_sw["point"] == pytest.approx(r0["point"], rel=1e-8)


def test_l16_rotation_invariance_and_l25_block_addition():
    r1 = isotropic([6.0, 0.5, -0.2], [2.0, 0.1, 0.1], 0.4, 0.2)
    r2 = isotropic([4.0, -0.3, 0.1], [1.4, 0.0, 0.2], 0.4, 0.2)

    # Rotate 3D coordinates by orthogonal matrix Q (arbitrary rotation around z then x)
    c, s = math.cos(0.7), math.sin(0.7)
    def rot(v):
        x, y, z = v
        return (c * x - s * y, s * x + c * y, z)

    rot_rs = [isotropic(rot(r.force), rot(r.acceleration), 0.4, 0.2) for r in (r1, r2)]
    base_res = ours37e([r1, r2])
    rot_res = ours37e(rot_rs)
    assert rot_res["intervals"][0] == pytest.approx(base_res["intervals"][0], rel=1e-12)

    # L25: order invariance and block addition e1 + e2 == e2 + e1 == combined
    e1 = Evidence.from_readings([r1], count_mode="exact")
    e2 = Evidence.from_readings([r2], count_mode="exact")
    res_add1 = quote(e1 + e2)
    res_add2 = quote(e2 + e1)
    assert res_add1["intervals"][0] == pytest.approx(base_res["intervals"][0], rel=1e-12)
    assert res_add2["intervals"][0] == pytest.approx(base_res["intervals"][0], rel=1e-12)


def test_l20_exact_zero_reading_neutrality_and_tiny_nonzero_sensitivity():
    base = [isotropic([6.0, 0.5, -0.2], [2.0, 0.1, 0.1], 0.4, 0.2)]
    z0 = isotropic([0.0, 0.0, 0.0], [0.0, 0.0, 0.0], 0.4, 0.2)
    r0 = ours37e(base)
    rz = ours37e(base + [z0])
    assert rz["n"] == r0["n"] == 3
    assert rz["intervals"] == r0["intervals"]

    # Empty / all-zero series returns full ray [0, inf]
    assert ours37e([z0])["is_full_ray"]

    # A tiny nonzero reading increments n (T83 (2): exact integer count cannot be continuous at 0)
    tiny = isotropic([1e-9, 0.0, 0.0], [1e-9, 0.0, 0.0], 0.4, 0.2)
    rt = ours37e(base + [tiny])
    assert rt["n"] == 6


# --- 5. Correlated common geometry and heterogeneous mixed covariances ---

def test_correlated_anisotropic_common_geometry_uses_exact_1d_path():
    rho = 0.65
    sf, sa = 2.0, 0.5
    S = [[1.0, 0.3, -0.2], [0.3, 1.5, 0.1], [-0.2, 0.1, 0.8]]
    cov = [[0.0] * 6 for _ in range(6)]
    for i in range(3):
        for j in range(3):
            cov[i][j] = sf * sf * S[i][j]
            cov[i][3 + j] = rho * sf * sa * S[i][j]
            cov[3 + i][j] = rho * sf * sa * S[i][j]
            cov[3 + i][3 + j] = sa * sa * S[i][j]
    rs = [
        Reading((6.0, 1.0, -2.0), (1.5, 0.4, -0.5), cov),
        Reading((-3.0, 4.0, 1.0), (-0.8, 1.1, 0.3), cov),
    ]
    res = ours37e(rs)
    assert res["exact_geometry"] is True
    assert not res["is_empty"]
    assert res["p_at"](res["point"]) == 1.0
    # Matches direct reading-space MC (verified at m0 = 3.5 -> ~0.6823)
    assert p_value(rs, 3.5) == pytest.approx(0.68233, abs=1e-4)


def test_heterogeneous_mixed_covariances_fallback():
    het = [
        isotropic([10.0, 0.2, -0.1], [2.0, 0.0, 0.1], 0.5, 0.1),
        isotropic([5.0, -0.1, 0.2], [1.0, 0.1, 0.0], 0.1, 0.5),
    ]
    res = ours37e(het, draws=199)
    assert res["exact_geometry"] is False
    assert not res["is_empty"]
    lo, hi = res["intervals"][0]
    assert lo < res["point"] < hi
    assert 4.0 < lo < 4.7 and 5.3 < hi < 6.0


# --- 6. Two-body composition (L5 lump & L14 common_force) ---

def test_lump_evidence_retains_single_scalar_parts_and_strong_lump_has_no_2dof_tax():
    # Single scalar bodies are NOT dropped in Layer 1 (fixes met/ours37.py's M_eff <= 1 drop bug)
    s1 = [scalar(5.0, 1.0, 0.1, 1e-6)]
    s2 = [scalar(3.0, 1.0, 0.1, 1e-6)]
    comp = lump_evidence(s1, s2)
    assert comp.k_at_mass(10.0) == pytest.approx(200.0, rel=1e-4)

    # Strong-signal lump: exact Gaussian error propagation sqrt(0.1^2 + 0.1^2) * 1.95996 = 0.27718
    lp_s = lump(s1, s2)
    assert lp_s["intervals"][0] == pytest.approx((8.0 - 0.27718, 8.0 + 0.27718), abs=1e-3)
    # quote(lump_evidence) agrees with lump
    assert quote(comp)["intervals"][0] == pytest.approx(lp_s["intervals"][0], rel=1e-9)

    # Two-reading bodies: sqrt(0.1^2/2 + 0.2^2/2) * 1.95996 = 0.30990
    b1 = [scalar(5.0, 1.0, 0.1, 1e-6), scalar(5.0, 1.0, 0.1, 1e-6)]
    b2 = [scalar(3.0, 1.0, 0.2, 1e-6), scalar(3.0, 1.0, 0.2, 1e-6)]
    lp = lump(b1, b2)
    assert lp["intervals"][0] == pytest.approx((8.0 - 0.30990, 8.0 + 0.30990), abs=1e-3)

    # Exact L4 duality: common_force(b1, b2) == 1 / lump(swapped b1, swapped b2)
    cf = common_force(b1, b2)
    assert cf["point"] == pytest.approx(1.0 / (1.0 / 5.0 + 1.0 / 3.0), rel=1e-6)
    e1 = Evidence.from_readings(b1, count_mode="exact")
    e2 = Evidence.from_readings(b2, count_mode="exact")
    lp_sw = lump(e1.swapped(), e2.swapped())
    assert cf["intervals"][0][0] == pytest.approx(1.0 / lp_sw["intervals"][0][1], rel=1e-9)
    assert cf["intervals"][0][1] == pytest.approx(1.0 / lp_sw["intervals"][0][0], rel=1e-9)


def test_lump_known_and_common_force_known():
    body = [scalar(5.0, 1.0, 0.1, 1e-6)]
    lk = lump_known(body, 2.5)
    assert lk["point"] == pytest.approx(7.5, abs=1e-5)
    assert lk["intervals"][0] == pytest.approx((7.5 - 0.19600, 7.5 + 0.19600), abs=1e-3)

    cfk = common_force_known(body, 5.0)
    assert cfk["point"] == pytest.approx(2.5, abs=1e-5)
    lo, hi = cfk["intervals"][0]
    assert lo < 2.5 < hi


# --- 7. E24 audited numerical edge-case regressions (pure stdlib) ---

def _scalar_strip_reference(c, tau, left, right):
    """Independent n=1 arc probability via Gaussian strip intersection (E24)."""
    t = math.sqrt(tau)
    radius = math.hypot(t, math.sqrt(c))
    free = math.atan2(math.sqrt(c), t)

    def crossing(forward, backward):
        if forward >= free or math.pi - backward <= free:
            return math.sqrt(c)
        cands = []
        if forward:
            cands.append((c / (radius + t) + 2.0 * t * math.sin(0.5 * forward) ** 2) / math.sin(forward))
        if backward:
            cands.append((radius + t * math.cos(backward)) / math.sin(backward))
        return min(cands)

    return sum(
        0.5 * math.erfc(crossing(a, b) / math.sqrt(2.0))
        for a, b in ((left, right), (right, left))
    )


@pytest.mark.parametrize("arc", [0.3, math.pi / 2.0, 2.0 * math.pi / 3.0, math.pi])
def test_e24_scalar_arc_against_independent_strip_intersection(arc):
    for left in (0.0, 0.11 * arc, 0.62 * arc, arc):
        for tau in (0.0, 1e-31, 0.7, 4.2, 1e6):
            for c in (0.3, 3.4):
                expected = _scalar_strip_reference(c, tau, left, arc - left)
                assert exact_clr_p_arc(c, tau, left, arc, 1) == pytest.approx(expected, abs=2e-13)


@pytest.mark.parametrize("n", [1, 3, 12])
@pytest.mark.parametrize("left,right", [(0.0, 2.0 * math.pi / 3.0), (0.2, 1.7), (0.4, 0.3)])
def test_e24_zero_along_energy_checks_interior_right_angle(n, left, right):
    reach = min(max(left, right), 0.5 * math.pi)
    expected = chi2_sf(3.5 / (math.sin(reach) ** 2), n)
    for tau in (0.0, 1e-31):
        actual = exact_clr_p_arc(3.5, tau, left, left + right, n)
        assert actual == pytest.approx(expected, abs=4e-6)


@pytest.mark.parametrize("dimension", [1, 3])
@pytest.mark.parametrize("mass,t", [(5e-15, 1e16), (1e-18, 1e20)])
def test_e24_resolvable_interior_candidate_at_both_ends(dimension, mass, t):
    force = (t * mass + 1.8,) + (0.0,) * (dimension - 1)
    acc = (t,) + (0.0,) * (dimension - 1)
    for f, a, m in ((force, acc, mass), (acc, force, 1.0 / mass)):
        readings = [isotropic(f, a, 1.0, 1.0)]
        p = p_value(readings, m)
        assert p >= math.erfc(1.8 / math.sqrt(2.0)) - 2e-14
        if dimension == 1:
            assert p == pytest.approx(math.erfc(1.8 / math.sqrt(2.0)), abs=2e-14)
        assert any(lo <= m <= hi for lo, hi in ours37e(readings)["intervals"])


@pytest.mark.parametrize("magnitude", [1e7, 1e9])
def test_e24_finite_lr_rise_above_large_boundary_minimum(magnitude):
    mass = 3.0 / (magnitude ** 2)
    readings = [isotropic([-magnitude], [magnitude], 1.0, 1.0)]
    gain = 2.0 * (magnitude ** 2) * mass / (1.0 + mass * mass)
    tau = (magnitude ** 2) * ((1.0 - mass) ** 2) / (1.0 + mass * mass)
    left = math.atan(mass)
    expected = _scalar_strip_reference(gain, tau, left, 0.5 * math.pi - left)
    assert p_value(readings, mass) == pytest.approx(expected, abs=1e-13)
    assert expected < 0.008
    assert not any(lo <= mass <= hi for lo, hi in ours37e(readings)["intervals"])


def test_e24_large_common_cost_cannot_turn_informative_curve_flat():
    reading = isotropic([1e7, 0.0, 0.0], [-1e-6, 1e7, 0.0], 1.0, 1.0)
    result = ours37e([reading])
    assert 0.0 < result["p_at"](1.0) < 0.005
    assert not any(lo <= 1.0 <= hi for lo, hi in result["intervals"])


def test_e24_extreme_snr_aligned_and_sub_float_interval_enclosure():
    readings16 = [isotropic((3e16, 3e16, 0.0), (1e16, 1e16, 0.0), 1.0, 1.0)]
    rep16 = ours37e(readings16)
    assert rep16["p_at"](3.0) == prepare_p_value(readings16)(3.0) == 1.0
    assert rep16["intervals"] == [(3.0, 3.0)]
    assert rep16["unresolved_float_edges"]

    a = 1e25
    f = 3.0 * a
    truth = Fraction(f) / Fraction(a)
    rep25 = ours37e([isotropic((f, f, 0.0), (a, a, 0.0), 1.0, 1.0)])
    [(lo, hi)] = rep25["intervals"]
    assert Fraction(lo) < truth < Fraction(hi)
    assert hi - lo <= 3.0 * math.ulp(float(truth))
    assert rep25["unresolved_float_edges"]


def test_e24_sharp_endpoint_atom_formula_n1():
    # At endpoint m = 0 (left = 0, arc = pi/2), P(D >= x | t) = Phi_bar(sqrt(x)) + Phi_bar(sqrt(x + t^2)),
    # approaching 1/2 as x -> 0+ and t -> inf (proving alpha <= 1/2 is sharp at boundary limits).
    for t in (0.5, 2.0, 8.0):
        for x in (1e-6, 0.5, 3.84):
            expected = 0.5 * math.erfc(math.sqrt(x / 2.0)) + 0.5 * math.erfc(math.sqrt((x + t * t) / 2.0))
            assert exact_clr_p_arc(x, t * t, 0.0, 0.5 * math.pi, 1) == pytest.approx(expected, abs=1e-13)
    # As t grows, lim_{x->0+} P(D >= x | t) -> 0.5 (endpoint atom at D = 0 approaches 1/2)
    assert exact_clr_p_arc(1e-12, 100.0, 0.0, 0.5 * math.pi, 1) == pytest.approx(0.5, abs=1e-5)
