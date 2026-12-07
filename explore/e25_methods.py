"""E25 pure-stdlib reference implementations for Phase 1 (ranking competitors & AMS WAP)
and Phase 2 (Theorem E25-2 exact-similar PDE witness & sharpest valid two-body Layer-2 cuts).

Exploration module on `explore/e25-ranking-and-two-body`; does not modify PR #8's `met/ours37e.py`.
"""
import math
import random
from functools import lru_cache

from met.ours34 import chi2_sf, classify_shape
from met.ours37 import Evidence, _invert_mass
from met.ours37e import (
    _analyze_common_geometry,
    _common_body_null,
    _draw_two_body_noise,
    _extract_evidence,
    _inf_conv_mass_with_split,
    _kept_angle_intervals_half,
    _single_body_p_at_phi,
    _theta_of_phi,
    _two_body_noise,
    common_force_evidence,
    lump_evidence,
)
from met.ours37e_clr import chi2_tail

HALF_PI = 0.5 * math.pi


# =============================================================================
# Normal Distribution & Exact Quadrature Helpers (Pure Stdlib)
# =============================================================================

def norm_cdf(x):
    return 0.5 * math.erfc(-x / math.sqrt(2.0))


def norm_sf(x):
    return 0.5 * math.erfc(x / math.sqrt(2.0))


def norm_pdf(x):
    return math.exp(-0.5 * x * x) / math.sqrt(2.0 * math.pi)


# =============================================================================
# Phase 1: One-Body Shift-Invariant Competitor Families & Positive-Ray AMS WAP
# =============================================================================

def common_curve_min(A, B, C, arc=HALF_PI):
    """Global minimum `(k_min, theta_min)` of `K(u) = A cos^2 u + C sin^2 u - 2 B sin u cos u`
    on `[0, arc]`, plus global real-line range `R = lambda_max - lambda_min`."""
    P = 0.5 * (A - C)
    Q = -B
    avg = 0.5 * (A + C)
    R = 2.0 * math.hypot(P, Q)
    cands = [
        (max(0.0, A), 0.0),
        (max(0.0, avg + P * math.cos(2.0 * arc) + Q * math.sin(2.0 * arc)), arc),
    ]
    ang = 0.5 * math.atan2(-Q, -P)
    for sh in (-1, 0, 1):
        u = ang + sh * math.pi
        if 0.0 < u < arc:
            val = avg + P * math.cos(2.0 * u) + Q * math.sin(2.0 * u)
            cands.append((max(0.0, val), u))
    k_min, u_min = min(cands)
    return k_min, u_min, R


def common_curve_eval(A, B, C, u):
    cs, sn = math.cos(u), math.sin(u)
    return max(0.0, A * cs * cs + C * sn * sn - 2.0 * B * sn * cs)


def t_ratio_stat(A, B, C, theta, gamma, arc=HALF_PI):
    """Shift-invariant, PGL2+-Mobius-invariant competitor `T_gamma^ratio = D * (1 + gamma * D / R)`.

    Valid for `gamma > -0.5` (strictly increasing in `D in [0, R]`): satisfies shift-invariance
    (R-2026-11-24-5), best-fit zero, exact PGL2+ Mobius invariance (L3, L4, L5 lump_known,
    L14 common_force_known), atom-free conditional calibration (exact 95%), and exact 1.96 SE
    strong-signal limit, while failing L25 block additivity and two-body tropical lumping.
    """
    if gamma <= -0.5:
        raise ValueError("gamma must be > -0.5 for monotonicity on [0, R]")
    k_min, _, R = common_curve_min(A, B, C, arc=arc)
    D = max(0.0, common_curve_eval(A, B, C, theta) - k_min)
    if D <= 0.0 or R <= 0.0:
        return 0.0
    return D * (1.0 + gamma * (D / R))


def phi_w_stat(A, B, C, theta, lam, arc=HALF_PI):
    """Shift-invariant, exact L25-additive, ray-convex competitor `Phi_mu` on `[0, pi/2]`
    with density `w_lam(u) = 1 + lam * sin(2u)` (`|lam| < 1`).

    For `arc == pi/2`: satisfies `int_0^{pi/2} cos(2u) w_lam(u) du = 0`, exact L25 re-zeroed
    block additivity on one fixed instrument, strict ray-convexity (hence exact 95% coverage),
    and exact 1.96 SE strong-signal limit, while breaking L25 across distinct instrument scales,
    curve-level L3 scaling, and L5 lump_known.
    """
    if abs(lam) >= 1.0:
        raise ValueError("|lam| must be < 1 for strictly positive density")
    if abs(arc - HALF_PI) > 1e-12:
        raise ValueError("phi_w_stat closed form is defined on the isotropic arc [0, pi/2]")
    P = 0.5 * (A - C)
    Q = -B
    _, u_min, _ = common_curve_min(A, B, C, arc=HALF_PI)

    def antideriv(u):
        # Antiderivative of K'(u) * (1 + lam * sin(2u)) where K'(u) = -2 P sin(2u) + 2 Q cos(2u):
        # int K'(u) du = P cos(2u) + Q sin(2u)
        # int (-2 P sin^2(2u) + 2 Q sin(2u) cos(2u)) du = -P*(u - 0.25*sin(4u)) + 0.5*Q*sin^2(2u)
        return (
            P * math.cos(2.0 * u)
            + Q * math.sin(2.0 * u)
            + lam * (-P * (u - 0.25 * math.sin(4.0 * u)) + 0.5 * Q * (math.sin(2.0 * u) ** 2))
        )

    return max(0.0, antideriv(theta) - antideriv(u_min))


def log_0f1_three_halves(x):
    """Exact `log(_0F_1(3/2; x)) = log(sinh(2*sqrt(x)) / (2*sqrt(x)))` for 3D (`n = 3`)."""
    if x <= 0.0:
        return 0.0
    y = 2.0 * math.sqrt(x)
    if y < 1e-4:
        return (y * y) / 6.0 - (y ** 4) / 180.0
    if y > 50.0:
        return y - math.log(2.0 * y)
    return math.log(math.sinh(y) / y)


def ams_wap_n3_stat(tau, z, w, theta0, r_alt=3.0, arc=HALF_PI, panels=24):
    """Exact 3D positive-ray Andrews-Moreira-Stock (2006) log-WAP statistic for uniform weight
    on `psi in [0, arc]` at alternative push norm `r_alt` given along-line energy `tau`."""
    t = math.sqrt(max(0.0, tau))
    ss = z * z + w
    r2 = r_alt * r_alt
    log_terms = []
    for i in range(panels):
        psi = (i + 0.5) * arc / panels
        delta = psi - theta0
        sn = math.sin(delta)
        cs = math.cos(delta)
        G = (ss - tau) * sn * sn + 2.0 * t * z * sn * cs
        num = log_0f1_three_halves(0.25 * r2 * max(0.0, tau + G))
        den = log_0f1_three_halves(0.25 * r2 * tau * cs * cs)
        log_terms.append(-0.5 * r2 * sn * sn + num - den)
    mx = max(log_terms)
    return mx + math.log(sum(math.exp(lt - mx) for lt in log_terms) / panels)


# =============================================================================
# Phase 2 Part 1: Explicit Exact-Similar Randomized Test on M_M (Theorem E25-2)
# =============================================================================

def exact_similar_pde_test(y1, y2, y3, y4, *, M=1.0, a=2.0, eps=0.008, alpha=0.05):
    """Explicit non-constant randomized test `phi(y) in [0, 1]` with EXACT size `alpha`
    on the entire two-body null manifold `M_M` in 1+1 scalar Gaussian readings:

        phi(y) = alpha + eps * a^2 * (y1*y4 + y2*y3 - M*y2*y4) * exp(-0.5*(a - 1)*|y|^2).

    Illustrates Theorem E25-2: non-constant exact-similar randomized tests exist, yet every
    such test has identically `E[phi] == alpha` whenever either body is at rest AND on every
    negative-mass split `(s, M - s)` (`s < 0` or `s > M`).
    """
    r2 = y1 * y1 + y2 * y2 + y3 * y3 + y4 * y4
    qm = y1 * y4 + y2 * y3 - M * y2 * y4
    return alpha + eps * (a * a) * qm * math.exp(-0.5 * (a - 1.0) * r2)


def exact_similar_pde_expectation(mu1, mu2, mu3, mu4, *, M=1.0, a=2.0, eps=0.008, alpha=0.05):
    """Closed-form expectation `E_mu[phi(Y)]` of `exact_similar_pde_test`."""
    m2 = mu1 * mu1 + mu2 * mu2 + mu3 * mu3 + mu4 * mu4
    qm = mu1 * mu4 + mu2 * mu3 - M * mu2 * mu4
    return alpha + eps * (a ** -2) * qm * math.exp(-0.5 * (1.0 - 1.0 / a) * m2)


# =============================================================================
# Phase 2 Part 2: Exact Quadrature on E24's Two Limiting Experiments
# =============================================================================

def e24_boundary1_oracle_tail(c2):
    """Exact oracle tail `P((X*)_+^2 + (Y*)_+^2 >= c2)` in E24 Boundary Limit #1 (`L1 << L2`)."""
    if c2 <= 0.0:
        return 1.0
    return norm_sf(math.sqrt(c2)) + 0.25 * math.exp(-0.5 * c2)


def e24_boundary1_max_tail(c2, y, c0, panels=120):
    """Exact tail `P((X*)_+^2 + max((Y* + y)_+^2, (Y*)^2 - c0) >= c2)` for `y <= 0`, `c2 > 0`.

    Splits `Y*` at all piecewise/square-root breakpoints and uses a cosine substitution on each
    curved segment to remove endpoint square-root singularities to ~1e-8 accuracy.
    """
    if c2 <= 0.0:
        return 1.0
    c = math.sqrt(c2)
    r_hi = math.sqrt(c2 + c0)
    r_lo = math.sqrt(max(0.0, c0))
    pts = {-12.0, 12.0, -r_hi, -r_lo, r_lo, r_hi, -y, c - y}
    if y < -1e-12:
        ys_cross = -(c0 + y * y) / (2.0 * y)
        if abs(ys_cross) < 12.0:
            pts.add(ys_cross)
    pts = sorted(p for p in pts if -12.0 <= p <= 12.0)

    def g_val(ys):
        return max(max(0.0, ys + y) ** 2, ys * ys - c0)

    tot = norm_cdf(-12.0) + norm_sf(12.0)
    for a, b in zip(pts[:-1], pts[1:]):
        if b - a <= 1e-14:
            continue
        mid = 0.5 * (a + b)
        if (g_val(mid) >= c2 - 1e-13
                and g_val(a + 1e-9 * (b - a)) >= c2 - 1e-13
                and g_val(b - 1e-9 * (b - a)) >= c2 - 1e-13):
            tot += norm_cdf(b) - norm_cdf(a)
            continue
        if (g_val(mid) <= 1e-13
                and g_val(a + 1e-9 * (b - a)) <= 1e-13
                and g_val(b - 1e-9 * (b - a)) <= 1e-13):
            tot += (norm_cdf(b) - norm_cdf(a)) * norm_sf(c)
            continue
        half = 0.5 * (b - a)
        h = math.pi / panels
        sub = 0.0
        for i in range(panels):
            t = (i + 0.5) * h
            ys = mid - half * math.cos(t)
            gv = g_val(ys)
            px = 1.0 if gv >= c2 else norm_sf(math.sqrt(max(0.0, c2 - gv)))
            sub += px * norm_pdf(ys) * half * math.sin(t) * h
        tot += sub
    return tot


def e24_boundary2_t0_tail(d, panels=1024):
    """Exact tail `P(D(U, V) >= d)` at `a = 0` in E24 Equal-Precision Limit #2 (`L1 == L2`)."""
    if d <= 0.0:
        return 1.0
    tot = 0.0
    for i in range(panels):
        th = (i + 0.5) * 2.0 * math.pi / panels
        a, b = math.cos(th), math.sin(th)
        am = min(0.0, a)
        abm = min(0.0, a + b)
        f = b * b + am * am - 0.5 * abm * abm
        if f > 1e-12:
            tot += math.exp(-0.5 * d / f)
    return tot / panels


def strong_interior_max_tail(q, c0, panels=400):
    """Exact asymptotic strong-interior tail `P(Z1^2 + (Z2^2 - c0)_+ >= q)` for `Z1, Z2 ~ N(0, 1)`."""
    if q <= 0.0:
        return 1.0
    rq = math.sqrt(q)
    t1 = 2.0 * norm_sf(rq)
    h = rq / panels
    t2 = 0.0
    for i in range(panels):
        z = (i + 0.5) * h
        t2 += 4.0 * norm_sf(math.sqrt(max(0.0, q + c0 - z * z))) * norm_pdf(z) * h
    return t1 + t2


# =============================================================================
# Phase 2 Part 2: Finite-Sample-Valid Screened Profile-Supremum Two-Body Cut
# =============================================================================

def _build_dimensionless_u_grid(u_hat, extra_u=()):
    """Symmetric dimensionless split grid `u = s / M in [0, 1]` (exact L3 & swap-exchange symmetry)."""
    grid = {0.0, 1.0, 0.5}
    if 0.0 <= u_hat <= 1.0:
        grid.add(u_hat)
        grid.add(1.0 - u_hat)
    for j in range(1, 12):
        grid.add(j / 12.0)
    for frac in (1e-5, 1e-3, 1e-2, 0.03):
        grid.add(frac)
        grid.add(1.0 - frac)
    for step in (-0.08, -0.02, 0.02, 0.08):
        uc = u_hat + step
        if 0.0 < uc < 1.0:
            grid.add(uc)
            grid.add(1.0 - uc)
    for u in extra_u:
        if 0.0 <= u <= 1.0:
            grid.add(float(u))
    return sorted(grid)


def _eval_split_screened_p(
    e1, e2, M, u, D_obs, k1_min, k2_min, g1, g2, noise,
    *, c0=16.0, adaptive_c0=False, mode="max",
):
    """Evaluate exact finite-sample-valid conditional p-value at split `(u*M, (1-u)*M)` for
    common-geometry `Evidence` objects `e1, e2`.

    Statistic:
      - `mode == "unr"` (`c0 = inf`): `T_s = D(M)`
      - `mode == "joint"` (`c0 = 0`): `T_s = D_1(s) + D_2(M - s)`
      - `mode == "max"`: `T_s = D(M) + (Delta(s) - c_eff)_+ = max(D(M), D_1(s) + D_2(M - s) - c_eff)`
        where `c_eff = c0` (constant) or `c0 + 2*log(1 + min(tau1, tau2))` (`adaptive_c0=True`).
    """
    m1 = u * M
    m2 = (1.0 - u) * M
    phi1 = e1.angle_of(m1)
    phi2 = e2.angle_of(m2)
    k1_s = e1.eval_k(phi1)
    k2_s = e2.eval_k(phi2)
    d1_obs = max(0.0, k1_s - k1_min)
    d2_obs = max(0.0, k2_s - k2_min)
    djoint_obs = d1_obs + d2_obs
    tau1 = max(0.0, g1["e_tot"] - k1_s)
    tau2 = max(0.0, g2["e_tot"] - k2_s)

    if mode == "joint":
        c_eff = 0.0
        target_obs = djoint_obs
    elif mode == "unr":
        c_eff = math.inf
        target_obs = D_obs
    elif mode == "max":
        c_eff = float(c0) + (2.0 * math.log1p(min(tau1, tau2)) if adaptive_c0 else 0.0)
        target_obs = max(D_obs, djoint_obs - c_eff)
    else:
        raise ValueError(f"Unknown mode: {mode}")

    tol = 1e-9 * max(1.0, target_obs)
    rf1, arc1 = g1["r_f"], g1["theta_arc"]
    rf2, arc2 = g2["r_f"], g2["theta_arc"]
    th1 = _theta_of_phi(phi1, rf1, arc1)
    th2 = _theta_of_phi(phi2, rf2, arc2)
    sn1, cs1 = math.sin(th1), math.cos(th1)
    sn2, cs2 = math.sin(th2), math.cos(th2)

    s1, s2 = e1.scale, e2.scale
    ratio1 = M / s1
    ratio2 = M / s2
    invphi = 0.6180339887498949
    u_cands = {j / 16.0 for j in range(17)}
    if 0.0 < u < 1.0:
        u_cands.add(u)
        u_cands.add(1.0 - u)
    u_cands = sorted(u_cands)

    @lru_cache(maxsize=512)
    def axes(uc):
        t1 = _theta_of_phi(math.atan(uc * ratio1), rf1, arc1)
        t2 = _theta_of_phi(math.atan((1.0 - uc) * ratio2), rf2, arc2)
        return math.sin(t1), math.cos(t1), math.sin(t2), math.cos(t2)

    ge = 0
    draws = len(noise)
    for (z1, w1), (z2, w2) in noise:
        A1, B1, C1, d1_min = _common_body_null(z1, w1, sn1, cs1, arc1, tau1)
        A2, B2, C2, d2_min = _common_body_null(z2, w2, sn2, cs2, arc2, tau2)
        d1_d = max(0.0, (z1 * z1 + w1) - d1_min)
        d2_d = max(0.0, (z2 * z2 + w2) - d2_min)
        djoint_d = d1_d + d2_d

        if mode == "joint":
            if djoint_d >= target_obs - tol:
                ge += 1
            continue

        # Exact upper bound shortcut: D*(M) <= djoint_d and max(D*(M), djoint_d - c_eff) <= djoint_d!
        if djoint_d < target_obs - tol:
            continue

        if mode == "max" and (djoint_d - c_eff) >= target_obs - tol:
            ge += 1
            continue

        if M <= 0.0:
            dk_M = A1 + A2
        else:
            def f_u(uc):
                s1c, c1c, s2c, c2c = axes(uc)
                v1 = max(0.0, A1 * c1c * c1c + B1 * s1c * s1c - 2.0 * C1 * s1c * c1c)
                v2 = max(0.0, A2 * c2c * c2c + B2 * s2c * s2c - 2.0 * C2 * s2c * c2c)
                return v1 + v2

            best_i = 0
            best_v = math.inf
            for idx, uc in enumerate(u_cands):
                val = f_u(uc)
                if val < best_v:
                    best_v = val
                    best_i = idx
            lo = u_cands[max(0, best_i - 1)]
            hi = u_cands[min(len(u_cands) - 1, best_i + 1)]
            c_pt = hi - invphi * (hi - lo)
            d_pt = lo + invphi * (hi - lo)
            fc, fd = f_u(c_pt), f_u(d_pt)
            for _ in range(14):
                if fc < fd:
                    hi, d_pt, fd = d_pt, c_pt, fc
                    c_pt = hi - invphi * (hi - lo)
                    fc = f_u(c_pt)
                else:
                    lo, c_pt, fc = c_pt, d_pt, fd
                    d_pt = lo + invphi * (hi - lo)
                    fd = f_u(d_pt)
            dk_M = min(best_v, fc, fd, f_u(0.5 * (lo + hi)))

        d_prof = max(0.0, dk_M - (d1_min + d2_min))
        stat_d = d_prof if mode == "unr" else max(d_prof, djoint_d - c_eff)
        if stat_d >= target_obs - tol:
            ge += 1

    return (1.0 + ge) / (draws + 1.0)


def _symmetric_two_body_noise(n1, n2, draws, seed):
    """Exchange-symmetric two-body Gaussian noise draws so `lump(e1, e2)` and `lump(e2, e1)`
    agree identically at finite `draws` (while preserving exact i.i.d. exchangeability per body)."""
    if seed is None:
        return _draw_two_body_noise(n1, n2, draws, None)
    if n1 == n2:
        half = (draws + 1) // 2
        base = _two_body_noise(n1, n2, half, bytes(seed) if isinstance(seed, bytearray) else seed)
        paired = []
        for a, b in base:
            paired.append((a, b))
            if len(paired) < draws:
                paired.append((b, a))
        return tuple(paired)
    if n1 < n2:
        return _two_body_noise(n1, n2, draws, bytes(seed) if isinstance(seed, bytearray) else seed)
    base = _two_body_noise(n2, n1, draws, bytes(seed) if isinstance(seed, bytearray) else seed)
    return tuple((b, a) for a, b in base)


def two_body_screened_sup_p(
    e1, e2, M, *, c0=16.0, adaptive_c0=False, mode="max",
    draws=299, seed=2026120701, extra_splits=(), short_circuit_alpha=None,
    split_at_mass=None,
):
    """Finite-sample-valid Layer-2 p-value for two-body total mass `M = m1 + m2`.

    Modes:
      - `"fitted"`: PR #8 plug-in split (not valid everywhere; included for comparison)
      - `"unr"`: unscreened profile supremum `sup_{s in [0, M]} p_s^{prof}` (`c0 = inf`)
      - `"max"`: screened profile supremum `sup_{s in [0, M]} p_s^{(c0)}` (Theorem E25-3)
      - `"joint"`: 2-dof joint supremum `sup_{s in [0, M]} p_s^{joint}` (`c0 = 0`)
    """
    M = float(M)
    g1 = _analyze_common_geometry(e1)
    g2 = _analyze_common_geometry(e2)
    if g1["n"] == 0 or g2["n"] == 0:
        return 1.0

    k1_min = e1.extrema()[1]
    k2_min = e2.extrema()[1]

    if math.isinf(M):
        p1_inf = _single_body_p_at_phi(e1, HALF_PI, k1_min, g1)
        p2_inf = _single_body_p_at_phi(e2, HALF_PI, k2_min, g2)
        return max(p1_inf, p2_inf)

    if split_at_mass is None:
        k_M, m1_hat = _inf_conv_mass_with_split(e1, e2, M, e1.extrema()[4], e2.extrema()[4], False, False)
    else:
        k_M, m1_hat = split_at_mass(M)

    D_obs = max(0.0, k_M - (k1_min + k2_min))
    if D_obs <= 1e-13 * max(1.0, k_M):
        return 1.0

    if not (g1["is_common"] and g2["is_common"]):
        p1 = _single_body_p_at_phi(e1, e1.angle_of(m1_hat), k1_min, g1)
        p2 = _single_body_p_at_phi(e2, e2.angle_of(max(0.0, M - m1_hat)), k2_min, g2)
        return max(chi2_sf(D_obs, 1), min(p1, p2))

    n1, n2 = g1["n"], g2["n"]
    noise = _symmetric_two_body_noise(n1, n2, draws, seed)

    if M <= 0.0:
        return _eval_split_screened_p(
            e1, e2, 0.0, 0.0, D_obs, k1_min, k2_min, g1, g2, noise,
            c0=c0, adaptive_c0=adaptive_c0, mode=("unr" if mode == "fitted" else mode),
        )

    u_hat = max(0.0, min(1.0, m1_hat / M))
    eval_mode = "unr" if mode == "fitted" else mode
    p_best = _eval_split_screened_p(
        e1, e2, M, u_hat, D_obs, k1_min, k2_min, g1, g2, noise,
        c0=c0, adaptive_c0=adaptive_c0, mode=eval_mode,
    )
    if mode == "fitted":
        return p_best
    if short_circuit_alpha is not None and p_best > short_circuit_alpha:
        return p_best

    extra_u = [s / M for s in extra_splits if 0.0 <= s <= M]
    for u in _build_dimensionless_u_grid(u_hat, extra_u=extra_u):
        if abs(u - u_hat) <= 1e-12:
            continue
        p_u = _eval_split_screened_p(
            e1, e2, M, u, D_obs, k1_min, k2_min, g1, g2, noise,
            c0=c0, adaptive_c0=adaptive_c0, mode=eval_mode,
        )
        if p_u > p_best:
            p_best = p_u
            if short_circuit_alpha is not None and p_best > short_circuit_alpha:
                return p_best
    return p_best


def two_body_screened_sup_lump(
    first, second, *, level=0.95, c0=16.0, adaptive_c0=False, mode="max",
    grid=361, draws=299, seed=2026120701,
):
    """Full `ours37e`-compatible two-body lumping (`M = m1 + m2`) using the finite-sample-valid
    screened profile-supremum Layer-2 cut (`Theorem E25-3`)."""
    e1 = _extract_evidence(first, grid=grid)
    e2 = _extract_evidence(second, grid=grid)
    comp = lump_evidence(e1, e2, grid=grid)
    alpha = 1.0 - float(level)
    point, k_min, k_max, is_conv, minimizers = comp.extrema()
    g1 = _analyze_common_geometry(e1)
    g2 = _analyze_common_geometry(e2)
    n_tot = g1["n"] + g2["n"]
    is_flat = (k_max - k_min) <= 1e-12 * max(1.0, k_max)

    if g1["n"] == 0 or g2["n"] == 0 or is_flat or alpha <= 0.0:
        intervals = [(0.0, math.inf)]
        p_fn = lambda m: 1.0
    else:
        k1_min = e1.extrema()[1]
        k2_min = e2.extrema()[1]
        split_fn = getattr(comp, "_split_at_mass", None)

        def p_fn(m):
            return two_body_screened_sup_p(
                e1, e2, float(m), c0=c0, adaptive_c0=adaptive_c0, mode=mode,
                draws=draws, seed=seed, split_at_mass=split_fn,
            )

        def kept_direct(ph):
            k_val = comp.eval_k(ph)
            obs = max(0.0, k_val - (k1_min + k2_min))
            if obs <= 1e-13 * max(1.0, k_val):
                return True
            if chi2_tail(obs, n_tot) <= alpha:
                return False
            return two_body_screened_sup_p(
                e1, e2, comp.mass_at(ph), c0=c0, adaptive_c0=adaptive_c0, mode=mode,
                draws=draws, seed=seed, short_circuit_alpha=alpha, split_at_mass=split_fn,
            ) > alpha

        def kept_swapped(psi):
            k_val = comp_sw.eval_k(psi)
            obs = max(0.0, k_val - (k1_min + k2_min))
            if obs <= 1e-13 * max(1.0, k_val):
                return True
            if chi2_tail(obs, n_tot) <= alpha:
                return False
            return two_body_screened_sup_p(
                e1, e2, comp._mass_above(psi), c0=c0, adaptive_c0=adaptive_c0, mode=mode,
                draws=draws, seed=seed, short_circuit_alpha=alpha, split_at_mass=split_fn,
            ) > alpha

        comp_sw = comp.swapped()
        lower_ang = _kept_angle_intervals_half(comp, kept_direct, alpha, scan_points=45, rel_tol=1e-7)
        upper_ang = _kept_angle_intervals_half(comp_sw, kept_swapped, alpha, scan_points=45, rel_tol=1e-7)
        lower = [(comp.mass_at(lo), comp.mass_at(hi)) for lo, hi in lower_ang]
        upper = sorted((comp._mass_above(hi), comp._mass_above(lo)) for lo, hi in upper_ang)
        s = comp.scale
        if lower and upper and lower[-1][1] >= s * (1.0 - 1e-8) and upper[0][0] <= s * (1.0 + 1e-8):
            lower[-1] = (lower[-1][0], upper[0][1])
            upper = upper[1:]
        intervals = lower + upper

    is_full_ray = len(intervals) == 1 and intervals[0][0] == 0.0 and math.isinf(intervals[0][1])
    return {
        "evidence": comp,
        "state": comp,
        "point": point,
        "point_is_convention": is_conv,
        "minimizers": minimizers,
        "k_min": k_min,
        "k_max": k_max,
        "intervals": intervals,
        "shape": classify_shape(intervals),
        "is_full_ray": is_full_ray,
        "is_empty": len(intervals) == 0,
        "level": float(level),
        "n": n_tot,
        "mode": mode,
        "c0": c0,
        "adaptive_c0": adaptive_c0,
        "p_at": p_fn,
    }


def two_body_screened_sup_common_force(
    first, second, *, level=0.95, c0=16.0, adaptive_c0=False, mode="max",
    grid=361, draws=299, seed=2026120701,
):
    """Exact L4 swap dual of `two_body_screened_sup_lump` for common-force composition (`1/M = 1/m1 + 1/m2`)."""
    e1 = _extract_evidence(first, grid=grid)
    e2 = _extract_evidence(second, grid=grid)
    dual = two_body_screened_sup_lump(
        e1.swapped(), e2.swapped(), level=level, c0=c0, adaptive_c0=adaptive_c0,
        mode=mode, grid=grid, draws=draws, seed=seed,
    )
    ev = common_force_evidence(e1, e2, grid=grid)
    inv_intervals = [(_invert_mass(hi), _invert_mass(lo)) for lo, hi in reversed(dual["intervals"])]
    is_full_ray = len(inv_intervals) == 1 and inv_intervals[0][0] == 0.0 and math.isinf(inv_intervals[0][1])
    return {
        "evidence": ev,
        "state": ev,
        "point": _invert_mass(dual["point"]),
        "point_is_convention": dual["point_is_convention"],
        "minimizers": tuple(_invert_mass(m) for m in reversed(dual["minimizers"])),
        "k_min": dual["k_min"],
        "k_max": dual["k_max"],
        "intervals": inv_intervals,
        "shape": classify_shape(inv_intervals),
        "is_full_ray": is_full_ray,
        "is_empty": len(inv_intervals) == 0,
        "level": dual["level"],
        "n": dual["n"],
        "mode": mode,
        "c0": c0,
        "adaptive_c0": adaptive_c0,
        "p_at": lambda m, pf=dual["p_at"]: pf(_invert_mass(float(m))),
    }
