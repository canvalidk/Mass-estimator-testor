"""Executable pure-stdlib verification of E25 Phase 1 (one-body ranking uniqueness,
shift-invariant competitors, boundary sublevel-set impossibility, and positive-ray AMS WAP).

Covers every mathematical claim in `explore/e25_ranking_uniqueness.md`.
"""
import math
import random

from explore.e25_methods import (
    HALF_PI,
    ams_wap_n3_stat,
    common_curve_eval,
    common_curve_min,
    phi_w_stat,
    t_ratio_stat,
)
from met.ours34 import isotropic
from met.ours37e import ours37e

# ---------------------------------------------------------------------------
# 1. Theorem E25-1 Part I: Phi_mu satisfies shift-invariance, best-fit zero,
#    exact L25 re-zeroed additivity, and ray-convexity on ONE fixed instrument
# ---------------------------------------------------------------------------

def test_phi_w_exact_l25_and_ray_convexity_on_one_instrument():
    rng = random.Random(202612071)

    def rand_psd():
        u = [rng.gauss(0.0, 2.0) for _ in range(3)]
        v = [rng.gauss(0.0, 2.0) for _ in range(3)]
        return (
            sum(x * x for x in u),
            sum(x * y for x, y in zip(u, v)),
            sum(y * y for y in v),
        )

    lam = 0.7
    grid = [HALF_PI * i / 120 for i in range(121)]
    for _ in range(5):
        A1, B1, C1 = rand_psd()
        A2, B2, C2 = rand_psd()
        A12, B12, C12 = A1 + A2, B1 + B2, C1 + C2

        # Shift-invariance (R-2026-11-24-5): adding c*I_2 shifts K by +c, leaves Phi_w unchanged
        c_shift = 13.7
        for th in (0.0, 0.35, 0.8, 1.2, HALF_PI):
            assert abs(phi_w_stat(A1 + c_shift, B1, C1 + c_shift, th, lam)
                       - phi_w_stat(A1, B1, C1, th, lam)) < 1e-12

        # Exact L25 re-zeroed additivity on one fixed instrument:
        # Phi(S1 + S2, th) == Phi(S1, th) + Phi(S2, th) - min_u (Phi(S1, u) + Phi(S2, u))
        _, u_min_12, _ = common_curve_min(A12, B12, C12)
        min_sum = phi_w_stat(A1, B1, C1, u_min_12, lam) + phi_w_stat(A2, B2, C2, u_min_12, lam)
        max_err = 0.0
        for th in grid:
            lhs = phi_w_stat(A12, B12, C12, th, lam)
            rhs = phi_w_stat(A1, B1, C1, th, lam) + phi_w_stat(A2, B2, C2, th, lam) - min_sum
            max_err = max(max_err, abs(lhs - rhs))
        assert max_err < 1e-12

        # Best-fit zero & nonnegativity & endpoint-tie zero for S with K(0) == K(pi/2)
        assert phi_w_stat(A1, B1, C1, common_curve_min(A1, B1, C1)[1], lam) == 0.0
        assert abs(phi_w_stat(5.0, -3.0, 5.0, 0.0, lam)) < 1e-14
        assert abs(phi_w_stat(5.0, -3.0, 5.0, HALF_PI, lam)) < 1e-14
        assert phi_w_stat(5.0, -3.0, 5.0, 0.25 * math.pi, lam) > 0.0

        # Strict disagreement with D = K - k_min
        k1_min, _, _ = common_curve_min(A1, B1, C1)
        diffs = [abs(phi_w_stat(A1, B1, C1, th, lam) - (common_curve_eval(A1, B1, C1, th) - k1_min))
                 for th in grid]
        assert max(diffs) > 0.1

    # Ray-convexity of Phi_w(u + r*v) in r >= 0 at fixed (u, v)
    tau = 4.0
    t = math.sqrt(tau)
    theta0 = 0.25 * math.pi
    z, w = 1.3, 2.7  # unit direction along V: scale (z, w) -> (r*z, r^2*w)
    vals = []
    for r in (0.0, 0.5, 1.0, 1.5, 2.0):
        zr, wr = r * z, r * r * w
        ss = zr * zr + wr
        st = t * zr
        sn, cs = math.sin(theta0), math.cos(theta0)
        A = cs * cs * ss + 2.0 * cs * sn * st + sn * sn * tau
        C = sn * sn * ss - 2.0 * sn * cs * st + cs * cs * tau
        B = -cs * sn * ss + (cs * cs - sn * sn) * st + sn * cs * tau
        vals.append(phi_w_stat(A, B, C, theta0, lam))
    assert vals[0] == 0.0
    for i in range(1, len(vals) - 1):
        # Convexity: f(r_i) <= 0.5*(f(r_{i-1}) + f(r_{i+1}))
        assert vals[i] <= 0.5 * (vals[i - 1] + vals[i + 1]) + 1e-12


# ---------------------------------------------------------------------------
# 2. Theorem E25-1 Part II: Mixed-instrument L25 + best-fit zero kills Phi_w
#    (Stieltjes kernel identity & explicit 2-scale counterexample)
# ---------------------------------------------------------------------------

def test_phi_w_breaks_mixed_instrument_l25_and_l3_l5():
    # Two scales s1 = 1, s2 = 3: construct K1 (s1) + K2 (s2) with unique global min at m0 = 1.0
    m0 = 1.0
    s1, s2 = 1.0, 3.0
    c = 5.0
    lam = 0.7

    def th(m, s):
        return math.atan(m / s)

    def thp(m, s):
        return s / (s * s + m * m)

    th1_0, th2_0 = th(m0, s1), th(m0, s2)
    thp1_0, thp2_0 = thp(m0, s1), thp(m0, s2)

    def K1(m):
        d = th(m, s1) - th1_0
        return c * math.sin(d) ** 2 + (0.5 / thp1_0) * math.sin(2.0 * d) + 2.0

    def K2(m):
        d = th(m, s2) - th2_0
        return c * math.sin(d) ** 2 - (0.5 / thp2_0) * math.sin(2.0 * d) + 2.0

    # Verify global minimum of K1 + K2 is at m0 = 1.0
    grid = [0.001 + 4.0 * i / 2000 for i in range(2001)]
    m_min = min(grid, key=lambda m: K1(m) + K2(m))
    assert abs(m_min - m0) < 3e-3

    # Yet Phi_w(K1) + Phi_w(K2) has nonzero derivative at m0 = 1.0:
    w1 = 1.0 + lam * math.sin(2.0 * th1_0)  # 1.70
    w2 = 1.0 + lam * math.sin(2.0 * th2_0)  # 1.42
    deriv = w1 * (+1.0) + w2 * (-1.0)
    assert abs(deriv - 0.28) < 1e-12

    # Explicitly check Phi_w(K1, 0.95) + Phi_w(K2, 0.95) < Phi_w(K1, 1.0) + Phi_w(K2, 1.0)
    def dK_du(u, th_0, thp_0, sign):
        d = u - th_0
        return c * math.sin(2.0 * d) + sign * (1.0 / thp_0) * math.cos(2.0 * d)

    def phi_diff(th_0, thp_0, s, sign, m_target, steps=400):
        a, b = th(m0, s), th(m_target, s)
        h = (b - a) / steps
        return sum((1.0 + lam * math.sin(2.0 * (a + (i + 0.5) * h)))
                   * dK_du(a + (i + 0.5) * h, th_0, thp_0, sign) * h for i in range(steps))

    delta_095 = phi_diff(th1_0, thp1_0, s1, +1.0, 0.95) + phi_diff(th2_0, thp2_0, s2, -1.0, 0.95)
    assert delta_095 < -0.005  # strictly negative -> breaks best-fit zero under L25!

    # Also verify the Stieltjes kernel identity for Lebesgue measure dnu = dx across scales s > 0:
    # int_0^inf (s^2 - x^2)/(s^2 + x^2)^2 dx == 0 (exact antiderivative x/(s^2 + x^2))
    # while for non-Lebesgue dnu = x^{alpha-1} dx (alpha != 1), the integral is strictly nonzero!
    for s in (0.5, 1.0, 3.0):
        # Change variable x = s * tan(u) -> (1/s) * int_0^{pi/2} cos(2u) * (s*tan(u))^{alpha-1} du
        def stieltjes_moment(alpha, panels=400):
            h = HALF_PI / panels
            return sum(math.cos(2.0 * (i + 0.5) * h) * ((s * math.tan((i + 0.5) * h)) ** (alpha - 1.0)) * h
                       for i in range(panels)) / s

        assert abs(stieltjes_moment(1.0)) < 1e-12
        assert stieltjes_moment(0.5) > 0.2 / s
        assert stieltjes_moment(1.5) < -0.2 * math.sqrt(s)


# ---------------------------------------------------------------------------
# 3. Family A: T_ratio is shift-invariant & PGL2+-Mobius-invariant, yet fails
#    L25 block additivity and two-body tropical lumping (L5)
# ---------------------------------------------------------------------------

def test_t_ratio_mobius_invariance_and_l25_tropical_failures():
    gam = 2.0
    # Shift-invariance (R-2026-11-24-5)
    A, B, C = 11.0, 4.0, 7.0
    for th in (0.0, 0.4, 1.1, HALF_PI):
        assert abs(t_ratio_stat(A + 9.0, B, C + 9.0, th, gam)
                   - t_ratio_stat(A, B, C, th, gam)) < 1e-12

    # Exact L4 swap symmetry (m -> 1/m sends (A, B, C) -> (C, B, A), theta -> pi/2 - theta)
    for th in (0.1, 0.5, 1.3):
        assert abs(t_ratio_stat(A, B, C, th, gam)
                   - t_ratio_stat(C, B, A, HALF_PI - th, gam)) < 1e-12

    # Fails L25 re-zeroed block additivity on 1 instrument
    A1, B1, C1 = 9.0, 2.0, 4.0
    A2, B2, C2 = 3.0, -1.5, 8.0
    grid = [HALF_PI * i / 200 for i in range(201)]
    min_sum = min(t_ratio_stat(A1, B1, C1, u, gam) + t_ratio_stat(A2, B2, C2, u, gam) for u in grid)
    max_disc = max(
        abs(t_ratio_stat(A1 + A2, B1 + B2, C1 + C2, u, gam)
            - (t_ratio_stat(A1, B1, C1, u, gam) + t_ratio_stat(A2, B2, C2, u, gam) - min_sum))
        for u in grid
    )
    assert max_disc > 0.1

    # Fails two-body tropical lumping (L5) even with equal ranges R1 = R2 = 20
    R = 20.0
    M = 2.5

    def D_body(m):
        return R * (math.sin(math.atan(m) - 0.25 * math.pi) ** 2)

    def T_val(d):
        return d * (1.0 + gam * d / R)

    s_grid = [M * i / 1000 for i in range(1001)]
    D_lump = min(D_body(s) + D_body(M - s) for s in s_grid)
    T_lump = min(T_val(D_body(s)) + T_val(D_body(M - s)) for s in s_grid)
    assert abs(T_lump - T_val(D_lump)) > 0.01  # strict tropical lumping gap!


# ---------------------------------------------------------------------------
# 4. Proposition E25-1b: Boundary sublevel-set impossibility of ours37e
# ---------------------------------------------------------------------------

def test_ours37e_boundary_sublevel_set_violation():
    # Single 3D reading F=(1.8, 0, 0), a=(10, 0, 0), sigma=1:
    # m_low = 1e-4 is strictly CHEAPER (smaller D) than m_high = 0.3801, yet
    # ours37e REJECTS m_low (p < 0.05) and KEEPS m_high (p > 0.05) because the
    # positive-ray boundary at m=0 lowers the conditional 95% cutoff from ~3.84 toward 2.71!
    res = ours37e([isotropic((1.8, 0.0, 0.0), (10.0, 0.0, 0.0), 1.0, 1.0)])
    ev = res["evidence"]
    k_min = res["k_min"]
    p_at = res["p_at"]

    m_low = 1e-4
    m_high = 0.3801
    D_low = ev.eval_k(ev.angle_of(m_low)) - k_min
    D_high = ev.eval_k(ev.angle_of(m_high)) - k_min
    p_low = p_at(m_low)
    p_high = p_at(m_high)

    assert D_low < D_high - 0.2  # m_low is strictly cheaper in K(m) - k_min!
    assert p_low < 0.045         # m_low is REJECTED at 95%
    assert p_high > 0.055        # m_high is KEPT at 95%


# ---------------------------------------------------------------------------
# 5. Fixed-tau conditional power: no UMP similar test exists; D tracks interior
#    AMS WAP closely and trades boundary-local for boundary-distant power
# ---------------------------------------------------------------------------

def test_fixed_tau_power_non_ump_against_ams_wap():
    # Boundary null theta0 = 0, tau = 4.0, n = 3:
    # Verify exact 95% size for both D and WAP(r=3), and verify strict power reversal:
    # WAP(r=3) beats D at psi = 45 deg (r=3), while D beats WAP(r=3) at psi = 90 deg (r=3)!
    rng = random.Random(202612075)
    tau = 4.0
    t = math.sqrt(tau)
    theta0 = 0.0

    def stats(z, w):
        ss = z * z + w
        # At theta0 = 0: A = ss, B = t*z, C = tau
        A, B, C = ss, t * z, tau
        k_min, _, _ = common_curve_min(A, B, C, arc=HALF_PI)
        D = max(0.0, ss - k_min)
        wap3 = ams_wap_n3_stat(tau, z, w, theta0, r_alt=3.0, arc=HALF_PI, panels=16)
        return D, wap3

    n_null = 12000
    d_null, w_null = [], []
    for _ in range(n_null):
        z = rng.gauss(0.0, 1.0)
        w = rng.gauss(0.0, 1.0) ** 2 + rng.gauss(0.0, 1.0) ** 2
        dv, wv = stats(z, w)
        d_null.append(dv)
        w_null.append(wv)
    d_null.sort()
    w_null.sort()
    c_d = d_null[int(0.95 * n_null)]
    c_w = w_null[int(0.95 * n_null)]

    def eval_power(psi_deg, r_alt, n_alt=8000):
        delta = math.radians(psi_deg) - theta0
        kappa = r_alt * t * math.cos(delta)
        s_alt = r_alt * math.sin(delta)
        hd = hw = 0
        for _ in range(n_alt):
            u = rng.random()
            if abs(kappa) < 1e-8:
                x = 2.0 * u - 1.0
            elif kappa > 0:
                x = 1.0 + math.log(u + (1.0 - u) * math.exp(-2.0 * kappa)) / kappa
            else:
                mk = -kappa
                x = -(1.0 + math.log(u + (1.0 - u) * math.exp(-2.0 * mk)) / mk)
            x = max(-1.0, min(1.0, x))
            z = s_alt * x + rng.gauss(0.0, 1.0)
            vp1 = s_alt * math.sqrt(max(0.0, 1.0 - x * x)) + rng.gauss(0.0, 1.0)
            vp2 = rng.gauss(0.0, 1.0)
            dv, wv = stats(z, vp1 * vp1 + vp2 * vp2)
            if dv > c_d:
                hd += 1
            if wv > c_w:
                hw += 1
        return hd / n_alt, hw / n_alt

    p0_d, p0_w = eval_power(0.0, 3.0)
    assert abs(p0_d - 0.05) < 0.012
    assert abs(p0_w - 0.05) < 0.012

    p45_d, p45_w = eval_power(45.0, 3.0)
    p90_d, p90_w = eval_power(90.0, 3.0)
    # Strict crossing (non-existence of UMP similar test even at fixed tau!):
    assert p45_w > p45_d + 0.02   # WAP beats D at psi = 45 deg
    assert p90_d > p90_w + 0.05   # D beats WAP at psi = 90 deg
