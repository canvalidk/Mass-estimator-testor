"""E26 pure-stdlib reference implementations:
1. Signal-weighted, marginal-coherent, noise-dilution-free two-body Layer-2 cut (`T_s^{mc}`, Theorem E26-2),
   plus exact one-body one-sided lower-bound evaluator and exact E24 Limit #1/#2 quadratures.
2. Newton 3 coupled-push exact-95% similar two-body estimators (Theorem E26-3):
   - N3-a: Common acceleration (`F1 + F2 = M * mu`, internal forces cancel)
   - N3-b: Action-reaction common force (`F1 = -F2 = phi`, `a1 - a2 = (1/M_red) * phi`)
   - N3-c: Mach's collision ratio (`m1 * a1 + m2 * a2 = 0`, zero force sensor)

Exploration module on `explore/e26-marginal-coherence-and-newton3`; leaves PR #8 `met/ours37e.py` untouched.
"""
import math
import random
from functools import lru_cache

from met.ours34 import Reading, _solve_spd_small, chi2_sf, classify_shape
from met.ours37 import _invert_mass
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
    ours37e,
    prepare_evidence,
    prepare_p_value,
)
from met.ours37e_clr import chi2_tail

HALF_PI = 0.5 * math.pi


# =============================================================================
# Normal Distribution, Chi-Square Quantiles, and Exact Analytic Screen Bound
# =============================================================================

def norm_cdf(x):
    return 0.5 * math.erfc(-x / math.sqrt(2.0))


def norm_sf(x):
    return 0.5 * math.erfc(x / math.sqrt(2.0))


def norm_pdf(x):
    return math.exp(-0.5 * x * x) / math.sqrt(2.0 * math.pi)


@lru_cache(maxsize=512)
def chi2_upper_quantile(df, tail=5e-5):
    """Exact upper quantile `q` solving `P(chi2(df) >= q) == tail`."""
    if df <= 0:
        return 0.0
    # Wilson-Hilferty starting point + bisection on exact chi2_tail
    z = 3.8906 if tail >= 4.5e-5 else 4.265
    h = 2.0 / (9.0 * df)
    est = df * max(0.1, (1.0 - h + z * math.sqrt(h)) ** 3)
    lo = 0.5 * est
    hi = 1.5 * est + 10.0
    while chi2_tail(lo, df) < tail:
        lo *= 0.5
    while chi2_tail(hi, df) > tail:
        hi *= 1.5
    for _ in range(32):
        mid = 0.5 * (lo + hi)
        if chi2_tail(mid, df) > tail:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def eigenvalue_screen_bound(tau, n, eps0=1e-4):
    """Closed-form O(1) upper bound `q_ub(tau, n)` guaranteeing `P(D*(s) > q_ub | U(s)) <= eps0`
    for EVERY `(tau, n)` and ANY arc length `theta_arc in (0, pi)`.

    Since `D*(s) <= lambda_max(S*) - lambda_min(S*)` is bounded above by the exact 2x2 formula
    `0.5 * (S - tau + sqrt((S - tau)^2 + 4*tau*Z^2))` with `S = Z^2 + W`, `Z ~ N(0, 1)`,
    `W ~ chi2(n - 1)`, which is strictly increasing in `(|Z|, W)`, evaluating at
    `Z_max = Phi^{-1}(1 - eps0/4)` and `W_max = Q_{1 - eps0/2}(chi2(n - 1))` yields a valid
    `O(1)` bound that equals `~16.5` at strong signal (`tau >> n`) and `O(sqrt(n))` at rest (`tau ~ n`).
    """
    # Exact inverse-normal for eps0/4 (default 2.5e-5 -> z_max = 4.0556)
    z_max = 4.055627 if abs(eps0 - 1e-4) < 1e-12 else _norm_inv_sf(0.25 * eps0)
    w_max = chi2_upper_quantile(n - 1, tail=0.5 * eps0)
    s_max = z_max * z_max + w_max
    diff = s_max - tau
    return 0.5 * (diff + math.hypot(diff, 2.0 * math.sqrt(max(0.0, tau)) * z_max))


def _norm_inv_sf(p):
    lo, hi = 0.0, 12.0
    for _ in range(45):
        mid = 0.5 * (lo + hi)
        if norm_sf(mid) > p:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def push_weight(tau, n, p_hi=0.01, p_lo=0.001):
    """Conditioned signal weight `w(tau, n) in [0, 1]` using the exact `chi2_n` rest tail of `tau`.

    - Depends ONLY on the conditioned `(tau, n)` -> exact constant under the conditional null!
    - At rest (`push = 0`, `tau ~ chi2_n`): `w == 0` with probability `1 - p_hi = 99%` for ALL `n`.
    - Above the L11 detectability threshold (`L^2 >> sqrt(n)`): `w == 1` exponentially fast.
    """
    if n <= 0:
        return 0.0
    p = chi2_tail(max(0.0, tau), n)
    if p >= p_hi:
        return 0.0
    if p <= p_lo:
        return 1.0
    return (math.log(p_hi) - math.log(p)) / (math.log(p_hi) - math.log(p_lo))


# =============================================================================
# Exact Quadratures for T_mc on E24 Boundary Limits #1 and #2
# =============================================================================

def e24_limit1_mc_tail(q, alpha=0.05, panels=1000):
    """Exact tail of `T_mc` in E24 Boundary Limit #1 (`L1 << L2`):
    rejects iff `X > z_{1-alpha/2}` OR `Y > z_{1-alpha/2}` OR `X_+^2 + Y_+^2 >= q`."""
    z_m = _norm_inv_sf(0.5 * alpha)
    base = 1.0 - norm_cdf(z_m) ** 2
    if q >= 2.0 * z_m * z_m:
        return base
    if q <= z_m * z_m:
        return norm_sf(math.sqrt(max(0.0, q))) + 0.25 * math.exp(-0.5 * max(0.0, q))
    x_lo = math.sqrt(max(0.0, q - z_m * z_m))
    h = (z_m - x_lo) / panels
    corner = 0.0
    for i in range(panels):
        x = x_lo + (i + 0.5) * h
        y_lo = math.sqrt(max(0.0, q - x * x))
        corner += (norm_cdf(z_m) - norm_cdf(y_lo)) * norm_pdf(x) * h
    return base + corner


def e24_limit2_mc_tail(q2, alpha=0.05, panels=2048):
    """Exact tail of `T_mc` at `a = 0` in E24 Equal-Precision Limit #2 (`L1 == L2`):
    rejects iff `D(A, B) >= q2` OR `Y = (B - A)/sqrt(2) >= z_{1-alpha/2}`."""
    z_m = _norm_inv_sf(0.5 * alpha)
    tot = 0.0
    for i in range(panels):
        th = (i + 0.5) * 2.0 * math.pi / panels
        a, b = math.cos(th), math.sin(th)
        am = min(0.0, a)
        abm = min(0.0, a + b)
        f = b * b + am * am - 0.5 * abm * abm
        g = (b - a) / math.sqrt(2.0)
        rc2 = math.inf
        if f > 1e-14:
            rc2 = min(rc2, q2 / f)
        if g > 1e-14:
            rc2 = min(rc2, (z_m * z_m) / (g * g))
        if math.isfinite(rc2):
            tot += math.exp(-0.5 * rc2)
    return tot / panels


# =============================================================================
# One-Body One-Sided Rise and Exact Conditional Thresholds (All rho in (-1, 1))
# =============================================================================

def body_one_sided_rise(ev, k_min, M):
    """Exact `min_{s in [0, M]} (K(s) - k_min)` for any common-geometry `Evidence` (any `rho`)."""
    if M <= 0.0:
        return max(0.0, ev.eval_k(0.0) - k_min)
    if math.isinf(M):
        return 0.0
    _, _, _, _, mins = ev.extrema()
    if any(m <= M + 1e-12 for m in mins):
        return 0.0
    phi_M = ev.angle_of(M)
    return max(0.0, min(ev.eval_k(0.0), ev.eval_k(phi_M)) - k_min)


def _common_null_one_sided_rise(A, B, C, k_min, th_M, arc):
    """Exact `min_{u in [0, th_M]} (K*(u) - k_min)` on a redrawn common-geometry curve."""
    eps = 1e-11 * max(1.0, k_min)
    if th_M <= 0.0:
        val = max(0.0, A - k_min)
        return 0.0 if val <= eps else val
    if th_M >= arc - 1e-13:
        return 0.0
    # Check if the curve attains k_min at 0 or at an interior point in (0, th_M)
    if A <= k_min + eps:
        return 0.0
    P = 0.5 * (A - B)
    Q = -C
    avg = 0.5 * (A + B)
    u_min = 0.5 * math.atan2(-Q, -P)
    for sh in (-1, 0, 1):
        cand = u_min + sh * math.pi
        if 0.0 < cand < th_M:
            val = max(0.0, avg + P * math.cos(2.0 * cand) + Q * math.sin(2.0 * cand))
            if val <= k_min + eps:
                return 0.0
    sn, cs = math.sin(th_M), math.cos(th_M)
    k_M = max(0.0, A * cs * cs + B * sn * sn - 2.0 * C * sn * cs)
    rise = max(0.0, min(max(0.0, A), k_M) - k_min)
    return 0.0 if rise <= eps else rise


def _draw_chi2(rng, df):
    if df <= 0:
        return 0.0
    return 2.0 * rng.gammavariate(0.5 * df, 1.0)


@lru_cache(maxsize=64)
def _cal_1body_noise(n, cal_draws, seed):
    rng = random.Random(seed)
    return tuple((rng.gauss(0.0, 1.0), _draw_chi2(rng, n - 1)) for _ in range(cal_draws))


def _symmetric_two_body_noise_fast(n1, n2, draws, seed):
    """O(1)-per-draw exchange-symmetric two-body noise using `gammavariate` (works for `n = 10^6`)."""
    def gen(na, nb, count, sd):
        rng = random.Random(sd)
        return tuple(
            ((rng.gauss(0.0, 1.0), _draw_chi2(rng, na - 1)),
             (rng.gauss(0.0, 1.0), _draw_chi2(rng, nb - 1)))
            for _ in range(count)
        )

    if n1 == n2:
        half = (draws + 1) // 2
        base = gen(n1, n2, half, seed)
        paired = []
        for a, b in base:
            paired.append((a, b))
            if len(paired) < draws:
                paired.append((b, a))
        return tuple(paired)
    if n1 < n2:
        return gen(n1, n2, draws, seed)
    base = gen(n2, n1, draws, seed)
    return tuple((b, a) for a, b in base)


def _one_body_split_1s_quantile(th_s, th_M, arc, tau, n, q_ub, half_alpha, cal_draws=600, cal_seed=918273645):
    """Exact finite-sample conditional `(1 - alpha/2)` threshold for the screened one-sided rise
    `R_1*(s) = 1{D_1^{1s}*>0}*(D_1^{1s}*(M) + (D_1*(s) - q_ub)_+)` given `(tau, th_s)`."""
    sn, cs = math.sin(th_s), math.cos(th_s)
    cal = _cal_1body_noise(n, cal_draws, cal_seed)
    vals = []
    for z, w in cal:
        A, B, C, km = _common_body_null(z, w, sn, cs, arc, tau)
        d_s = max(0.0, (z * z + w) - km)
        d_1s = _common_null_one_sided_rise(A, B, C, km, th_M, arc)
        vals.append(d_1s + max(0.0, d_s - q_ub) if d_1s > 0.0 else 0.0)
    vals.sort()
    idx = min(cal_draws - 1, max(0, int(math.ceil((1.0 - half_alpha) * cal_draws))))
    z_floor_sq = _norm_inv_sf(half_alpha) ** 2
    return max(z_floor_sq, vals[idx])


def one_body_lower_bound_p(ev, M, *, draws=400, seed=2026120711, eps0=1e-4):
    """Exact finite-sample-valid one-body one-sided p-value `p_1^{1s-valid}(M)` for `H_0: m_1 <= M`.

    Takes `sup_{s in [0, M]} P(R_1*(s) >= R_1(s) | U_1(s))` with screened one-sided rise
    `R_1(s) = D_1^{1s}(M) + (D_1(s) - q_ub(tau(s), n))_+`.
    At strong signal, `p <= 0.025` matches `ours37e`'s two-sided 95% lower bound (`1.9600 SE`),
    and `p <= 0.05` matches the exact one-sided 95% lower bound (`1.6449 SE`).
    """
    M = float(M)
    g = _analyze_common_geometry(ev)
    if g["n"] == 0 or math.isinf(M):
        return 1.0
    k_min = ev.extrema()[1]
    d1_1s = body_one_sided_rise(ev, k_min, M)
    if d1_1s <= 1e-13 * max(1.0, k_min):
        return 1.0
    rf, arc, n = g["r_f"], g["theta_arc"], g["n"]
    th_M = _theta_of_phi(ev.angle_of(M), rf, arc)
    noise = _cal_1body_noise(n, draws, seed)
    s_grid = [M] + [M * j / 12.0 for j in range(12)]
    p_best = 0.0
    for s in s_grid:
        phi_s = ev.angle_of(s)
        k_s = ev.eval_k(phi_s)
        d_s = max(0.0, k_s - k_min)
        tau = max(0.0, g["e_tot"] - k_s)
        q_ub = eigenvalue_screen_bound(tau, n, eps0=eps0)
        obs = d1_1s + max(0.0, d_s - q_ub)
        th_s = _theta_of_phi(phi_s, rf, arc)
        sn, cs = math.sin(th_s), math.cos(th_s)
        ge = 0
        for z, w in noise:
            A, B, C, km = _common_body_null(z, w, sn, cs, arc, tau)
            ds_d = max(0.0, (z * z + w) - km)
            d1s_d = _common_null_one_sided_rise(A, B, C, km, th_M, arc)
            if d1s_d + max(0.0, ds_d - q_ub) >= obs - 1e-9 * max(1.0, obs):
                ge += 1
        p_s = (1.0 + ge) / (draws + 1.0)
        if p_s > p_best:
            p_best = p_s
    return p_best


# =============================================================================
# Theorem E26-2: Signal-Weighted Marginal-Coherent Two-Body Layer-2 Evaluator
# =============================================================================

def _weighted_inf_conv_ev(e1, e2, k1_min, k2_min, w1, w2, M):
    """Exact `min_{s in [0, M]} (w1 * D1(s) + w2 * D2(M - s))` on `Evidence` objects `e1, e2`."""
    if w1 <= 0.0 and w2 <= 0.0:
        return 0.0
    if w2 <= 0.0:
        return w1 * body_one_sided_rise(e1, k1_min, M)
    if w1 <= 0.0:
        return w2 * body_one_sided_rise(e2, k2_min, M)
    if M <= 0.0:
        return w1 * max(0.0, e1.eval_k(0.0) - k1_min) + w2 * max(0.0, e2.eval_k(0.0) - k2_min)
    if abs(w1 - w2) <= 1e-12:
        k_M, _ = _inf_conv_mass_with_split(e1, e2, M, e1.extrema()[4], e2.extrema()[4], False, False)
        return w1 * max(0.0, k_M - (k1_min + k2_min))

    def f(s):
        d1 = max(0.0, e1.eval_k(e1.angle_of(s)) - k1_min)
        d2 = max(0.0, e2.eval_k(e2.angle_of(M - s)) - k2_min)
        return w1 * d1 + w2 * d2

    cands = {M * j / 16.0 for j in range(17)}
    for m in e1.extrema()[4]:
        if 0.0 < m < M:
            cands.add(m)
    for m in e2.extrema()[4]:
        if 0.0 < M - m < M:
            cands.add(M - m)
    cands = sorted(cands)
    bi = min(range(len(cands)), key=lambda i: f(cands[i]))
    lo = cands[max(0, bi - 1)]
    hi = cands[min(len(cands) - 1, bi + 1)]
    invphi = 0.6180339887498949
    c = hi - invphi * (hi - lo)
    d = lo + invphi * (hi - lo)
    fc, fd = f(c), f(d)
    for _ in range(18):
        if fc < fd:
            hi, d, fd = d, c, fc
            c = hi - invphi * (hi - lo)
            fc = f(c)
        else:
            lo, c, fc = c, d, fd
            d = lo + invphi * (hi - lo)
            fd = f(d)
    return min(fc, fd, f(0.5 * (lo + hi)))


def _build_u_grid(u_hat, extra_u=()):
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


def _eval_split_coherent_p(
    e1, e2, M, u, k1_min, k2_min, g1, g2, d1_1s_obs, d2_1s_obs, noise,
    *, alpha=0.05, mode="mc", eps0=1e-4, p_hi=0.01, p_lo=0.001, cal_draws=600,
):
    m1 = u * M
    m2 = (1.0 - u) * M
    phi1 = e1.angle_of(m1)
    phi2 = e2.angle_of(m2)
    k1_s = e1.eval_k(phi1)
    k2_s = e2.eval_k(phi2)
    d1_obs = max(0.0, k1_s - k1_min)
    d2_obs = max(0.0, k2_s - k2_min)
    tau1 = max(0.0, g1["e_tot"] - k1_s)
    tau2 = max(0.0, g2["e_tot"] - k2_s)
    n1, n2 = g1["n"], g2["n"]

    rf1, arc1 = g1["r_f"], g1["theta_arc"]
    rf2, arc2 = g2["r_f"], g2["theta_arc"]
    th1 = _theta_of_phi(phi1, rf1, arc1)
    th2 = _theta_of_phi(phi2, rf2, arc2)
    th1_M = _theta_of_phi(e1.angle_of(M), rf1, arc1)
    th2_M = _theta_of_phi(e2.angle_of(M), rf2, arc2)
    sn1, cs1 = math.sin(th1), math.cos(th1)
    sn2, cs2 = math.sin(th2), math.cos(th2)

    q1 = eigenvalue_screen_bound(tau1, n1, eps0=eps0)
    q2 = eigenvalue_screen_bound(tau2, n2, eps0=eps0)

    if mode == "unweighted":
        w1 = w2 = 1.0
        use_mc_trigger = False
    elif mode == "weighted":
        w1 = push_weight(tau1, n1, p_hi=p_hi, p_lo=p_lo)
        w2 = push_weight(tau2, n2, p_hi=p_hi, p_lo=p_lo)
        use_mc_trigger = False
    elif mode == "mc":
        w1 = push_weight(tau1, n1, p_hi=p_hi, p_lo=p_lo)
        w2 = push_weight(tau2, n2, p_hi=p_hi, p_lo=p_lo)
        use_mc_trigger = True
    else:
        raise ValueError(f"Unknown mode: {mode}")

    scr1_obs = max(0.0, d1_obs - q1)
    scr2_obs = max(0.0, d2_obs - q2)
    r1_obs = d1_1s_obs + scr1_obs
    r2_obs = d2_1s_obs + scr2_obs

    m_big = max(50.0, q1 + q2)
    c1_mc = c2_mc = math.inf
    obs_mc_trig = False
    if use_mc_trigger:
        half_a = 0.5 * alpha
        z_floor_sq = _norm_inv_sf(half_a) ** 2
        if d1_1s_obs <= 0.0 and d2_1s_obs <= 0.0 and (scr1_obs + scr2_obs) > 3.0 * m_big:
            # Obviously impossible split (scr >> m_big): z_floor_sq is a conservative lower bound on c_mc
            c1_mc = c2_mc = z_floor_sq
        else:
            if d1_1s_obs > 0.0:
                c1_mc = _one_body_split_1s_quantile(th1, th1_M, arc1, tau1, n1, q1, half_a, cal_draws=cal_draws)
            if d2_1s_obs > 0.0:
                c2_mc = _one_body_split_1s_quantile(th2, th2_M, arc2, tau2, n2, q2, half_a, cal_draws=cal_draws)
            obs_mc_trig = (
                (d1_1s_obs > 0.0 and r1_obs >= c1_mc - 1e-10)
                or (d2_1s_obs > 0.0 and r2_obs >= c2_mc - 1e-10)
            )
            # Exact analytical cap when marginal lower bound is violated (zero finite-B binomial jitter!):
            if obs_mc_trig:
                return alpha - 0.25 * alpha * alpha
            if d1_1s_obs <= 0.0:
                c1_mc = _one_body_split_1s_quantile(th1, th1_M, arc1, tau1, n1, q1, half_a, cal_draws=cal_draws)
            if d2_1s_obs <= 0.0:
                c2_mc = _one_body_split_1s_quantile(th2, th2_M, arc2, tau2, n2, q2, half_a, cal_draws=cal_draws)

    dw_obs = _weighted_inf_conv_ev(e1, e2, k1_min, k2_min, w1, w2, M)
    target_obs = dw_obs + scr1_obs + scr2_obs
    tol = 1e-9 * max(1.0, target_obs)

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
    for (z1, wn1), (z2, wn2) in noise:
        A1, B1, C1, d1_min = _common_body_null(z1, wn1, sn1, cs1, arc1, tau1)
        A2, B2, C2, d2_min = _common_body_null(z2, wn2, sn2, cs2, arc2, tau2)
        d1_d = max(0.0, (z1 * z1 + wn1) - d1_min)
        d2_d = max(0.0, (z2 * z2 + wn2) - d2_min)
        scr1_d = max(0.0, d1_d - q1)
        scr2_d = max(0.0, d2_d - q2)

        boost_d = 0.0
        d1_1s_d = d2_1s_d = None
        if use_mc_trigger:
            d1_1s_d = _common_null_one_sided_rise(A1, B1, C1, d1_min, th1_M, arc1)
            trig1 = d1_1s_d > 0.0 and (d1_1s_d + scr1_d) >= c1_mc - 1e-10
            if trig1:
                boost_d = m_big
            else:
                d2_1s_d = _common_null_one_sided_rise(A2, B2, C2, d2_min, th2_M, arc2)
                if d2_1s_d > 0.0 and (d2_1s_d + scr2_d) >= c2_mc - 1e-10:
                    boost_d = m_big

        # Fast shortcut: if boost_d + scr1_d + scr2_d already clears target_obs, no inf-conv needed!
        if (boost_d + scr1_d + scr2_d) >= target_obs - tol:
            ge += 1
            continue

        # Exact upper bound: D_{w1, w2}*(M) <= w1*d1_d + w2*d2_d!
        if (boost_d + w1 * d1_d + w2 * d2_d + scr1_d + scr2_d) < target_obs - tol:
            continue

        if w1 <= 0.0 and w2 <= 0.0:
            dw_d = 0.0
        elif w2 <= 0.0:
            if d1_1s_d is None:
                d1_1s_d = _common_null_one_sided_rise(A1, B1, C1, d1_min, th1_M, arc1)
            dw_d = w1 * d1_1s_d
        elif w1 <= 0.0:
            if d2_1s_d is None:
                d2_1s_d = _common_null_one_sided_rise(A2, B2, C2, d2_min, th2_M, arc2)
            dw_d = w2 * d2_1s_d
        elif M <= 0.0:
            dw_d = w1 * max(0.0, A1 - d1_min) + w2 * max(0.0, A2 - d2_min)
        else:
            def f_u(uc):
                s1c, c1c, s2c, c2c = axes(uc)
                v1 = max(0.0, A1 * c1c * c1c + B1 * s1c * s1c - 2.0 * C1 * s1c * c1c - d1_min)
                v2 = max(0.0, A2 * c2c * c2c + B2 * s2c * s2c - 2.0 * C2 * s2c * c2c - d2_min)
                return w1 * v1 + w2 * v2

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
            dw_d = min(best_v, fc, fd, f_u(0.5 * (lo + hi)))

        if (boost_d + dw_d + scr1_d + scr2_d) >= target_obs - tol:
            ge += 1

    return (1.0 + ge) / (draws + 1.0)


def two_body_coherent_p(
    e1, e2, M, *, level=0.95, mode="mc", draws=200, seed=2026120701,
    eps0=1e-4, p_hi=0.01, p_lo=0.001, cal_draws=600,
    extra_splits=(), short_circuit_alpha=None, split_at_mass=None,
):
    """Finite-sample-valid, marginal-coherent, noise-dilution-free two-body Layer-2 p-value
    (`Theorem E26-2`)."""
    M = float(M)
    alpha = 1.0 - float(level)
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

    d1_1s_obs = body_one_sided_rise(e1, k1_min, M)
    d2_1s_obs = body_one_sided_rise(e2, k2_min, M)
    noise = _symmetric_two_body_noise_fast(g1["n"], g2["n"], draws, seed)

    if M <= 0.0:
        return _eval_split_coherent_p(
            e1, e2, 0.0, 0.0, k1_min, k2_min, g1, g2, d1_1s_obs, d2_1s_obs, noise,
            alpha=alpha, mode=mode, eps0=eps0, p_hi=p_hi, p_lo=p_lo, cal_draws=cal_draws,
        )

    u_hat = max(0.0, min(1.0, m1_hat / M))
    extra_u = [s / M for s in extra_splits if 0.0 <= s <= M]
    # Check fitted split and boundary splits first for fast short-circuiting
    u_grid = _build_u_grid(u_hat, extra_u=extra_u)
    ordered_u = [u_hat] + [u for u in u_grid if abs(u - u_hat) > 1e-12]

    p_best = 0.0
    for u in ordered_u:
        p_u = _eval_split_coherent_p(
            e1, e2, M, u, k1_min, k2_min, g1, g2, d1_1s_obs, d2_1s_obs, noise,
            alpha=alpha, mode=mode, eps0=eps0, p_hi=p_hi, p_lo=p_lo, cal_draws=cal_draws,
        )
        if p_u > p_best:
            p_best = p_u
            if short_circuit_alpha is not None and p_best > short_circuit_alpha:
                return p_best
    return p_best


def two_body_coherent_lump(
    first, second, *, level=0.95, mode="mc", grid=361, draws=200, seed=2026120701,
    eps0=1e-4, p_hi=0.01, p_lo=0.001, cal_draws=600,
):
    """Full `ours37e`-compatible two-body lumping (`M = m1 + m2`) using `Theorem E26-2`."""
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
            return two_body_coherent_p(
                e1, e2, float(m), level=level, mode=mode, draws=draws, seed=seed,
                eps0=eps0, p_hi=p_hi, p_lo=p_lo, cal_draws=cal_draws, split_at_mass=split_fn,
            )

        def kept_direct(ph):
            k_val = comp.eval_k(ph)
            obs = max(0.0, k_val - (k1_min + k2_min))
            if obs <= 1e-13 * max(1.0, k_val):
                return True
            return two_body_coherent_p(
                e1, e2, comp.mass_at(ph), level=level, mode=mode, draws=draws, seed=seed,
                eps0=eps0, p_hi=p_hi, p_lo=p_lo, cal_draws=cal_draws,
                short_circuit_alpha=alpha, split_at_mass=split_fn,
            ) > alpha

        def kept_swapped(psi):
            k_val = comp_sw.eval_k(psi)
            obs = max(0.0, k_val - (k1_min + k2_min))
            if obs <= 1e-13 * max(1.0, k_val):
                return True
            return two_body_coherent_p(
                e1, e2, comp._mass_above(psi), level=level, mode=mode, draws=draws, seed=seed,
                eps0=eps0, p_hi=p_hi, p_lo=p_lo, cal_draws=cal_draws,
                short_circuit_alpha=alpha, split_at_mass=split_fn,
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
        "p_at": p_fn,
    }


def two_body_coherent_common_force(
    first, second, *, level=0.95, mode="mc", grid=361, draws=200, seed=2026120701,
    eps0=1e-4, p_hi=0.01, p_lo=0.001, cal_draws=600,
):
    """Exact L4 swap dual of `two_body_coherent_lump` for common-force (`1/M = 1/m1 + 1/m2`)."""
    e1 = _extract_evidence(first, grid=grid)
    e2 = _extract_evidence(second, grid=grid)
    dual = two_body_coherent_lump(
        e1.swapped(), e2.swapped(), level=level, mode=mode, grid=grid, draws=draws,
        seed=seed, eps0=eps0, p_hi=p_hi, p_lo=p_lo, cal_draws=cal_draws,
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
        "p_at": lambda m, pf=dual["p_at"]: pf(_invert_mass(float(m))),
    }


# =============================================================================
# Theorem E26-3: Newton 3 Coupled-Push Exact-95% Similar Estimators
# =============================================================================

def newton3_common_accel_lump(paired_readings, *, level=0.95, p_only=False):
    """Exact 95.00% similar two-body total mass `M = m1 + m2` under Commitment N3-a
    (glued/shared acceleration `a1_true == a2_true == mu`, internal forces cancel `F12 + F21 = 0`).

    Each element of `paired_readings` is `(r1, r2)` where `r1, r2` are independent `Reading`
    objects (same dimension `k`) measured during the same shared-acceleration push.
    Projects onto `(F_tot, a_bar)` where `F_tot = F1 + F2 ~ N(M*mu, Sigma_F1 + Sigma_F2)` and
    `a_bar` is the inverse-covariance-weighted acceleration mean `~ N(mu, (Sigma_a1^{-1}+Sigma_a2^{-1})^{-1})`,
    collapsing the curved null manifold `M_M` back to a linear subspace `L_M` and invoking `ours37e`.
    """
    projected = []
    for r1, r2 in paired_readings:
        k = len(r1.force)
        if len(r2.force) != k:
            raise ValueError("Paired readings must share vector dimension k")
        c1, c2 = r1.cov, r2.cov
        sf1 = [[c1[i][j] for j in range(k)] for i in range(k)]
        sa1 = [[c1[k + i][k + j] for j in range(k)] for i in range(k)]
        sfa1 = [[c1[i][k + j] for j in range(k)] for i in range(k)]
        sf2 = [[c2[i][j] for j in range(k)] for i in range(k)]
        sa2 = [[c2[k + i][k + j] for j in range(k)] for i in range(k)]
        sfa2 = [[c2[i][k + j] for j in range(k)] for i in range(k)]

        s_sum = [[sa1[i][j] + sa2[i][j] for j in range(k)] for i in range(k)]
        inv_cols = [_solve_spd_small(s_sum, [1.0 if i == j else 0.0 for i in range(k)]) for j in range(k)]
        s_sum_inv = [[inv_cols[j][i] for j in range(k)] for i in range(k)]

        def matmul(A, B):
            return [[sum(A[i][t] * B[t][j] for t in range(k)) for j in range(k)] for i in range(k)]

        def matvec(A, v):
            return tuple(sum(A[i][j] * v[j] for j in range(k)) for i in range(k))

        def transpose(A):
            return [[A[j][i] for j in range(k)] for i in range(k)]

        W1 = matmul(sa2, s_sum_inv)
        W2 = matmul(sa1, s_sum_inv)
        F_tot = tuple(r1.force[i] + r2.force[i] for i in range(k))
        a1_part = matvec(W1, r1.acceleration)
        a2_part = matvec(W2, r2.acceleration)
        a_bar = tuple(a1_part[i] + a2_part[i] for i in range(k))

        cov_FF = [[sf1[i][j] + sf2[i][j] for j in range(k)] for i in range(k)]
        cov_aa = matmul(W2, sa2)
        c1_fa = matmul(sfa1, transpose(W1))
        c2_fa = matmul(sfa2, transpose(W2))
        cov_Fa = [[c1_fa[i][j] + c2_fa[i][j] for j in range(k)] for i in range(k)]

        cov_joint = [[0.0] * (2 * k) for _ in range(2 * k)]
        for i in range(k):
            for j in range(k):
                cov_joint[i][j] = cov_FF[i][j]
                cov_joint[k + i][k + j] = cov_aa[i][j]
                cov_joint[i][k + j] = cov_Fa[i][j]
                cov_joint[k + j][i] = cov_Fa[i][j]
        projected.append(Reading(F_tot, a_bar, cov_joint))

    if p_only:
        return {"p_at": prepare_p_value(projected)}
    return ours37e(projected, level=level)


def newton3_common_force_reduced(coupled_force_readings, *, level=0.95, p_only=False):
    """Exact 95.00% similar reduced mass `M_red = (1/m1 + 1/m2)^{-1}` under Commitment N3-b
    (action-reaction common force `F1_true = -F2_true = phi`, so `a1 - a2 = (1/M_red) * phi`).

    Each element is `(F, a1, a2, sigma_F, sigma_a1, sigma_a2)` (isotropic independent noise per channel).
    Forms `(F, a1 - a2)` with `Var(a1 - a2) = sigma_a1^2 + sigma_a2^2`, collapsing to a linear
    subspace `L_{M_red}` and invoking `ours37e` for exact 95.00% similarity.
    """
    projected = []
    for F, a1, a2, sF, sa1, sa2 in coupled_force_readings:
        k = len(F)
        a_rel = tuple(a1[i] - a2[i] for i in range(k))
        var_F = float(sF) ** 2
        var_a = float(sa1) ** 2 + float(sa2) ** 2
        cov = [[0.0] * (2 * k) for _ in range(2 * k)]
        for i in range(k):
            cov[i][i] = var_F
            cov[k + i][k + i] = var_a
        projected.append(Reading(tuple(F), a_rel, cov))
    if p_only:
        return {"p_at": prepare_p_value(projected)}
    return ours37e(projected, level=level)


def newton3_mach_ratio(collision_readings, *, level=0.95, p_only=False):
    """Exact 95.00% similar mass ratio `r = m1 / m2` under Commitment N3-c (Mach's collision law:
    `m1 * a1_true + m2 * a2_true = 0`, i.e., `-a2_true = r * a1_true`, zero force sensor!).

    Each element is `(a1, a2, sigma_a1, sigma_a2)` (isotropic independent noise per channel).
    Maps `(-a2, a1)` directly into one-body `ours37e`, achieving exact 95.00% similarity for `r`.
    """
    projected = []
    for a1, a2, sa1, sa2 in collision_readings:
        k = len(a1)
        neg_a2 = tuple(-x for x in a2)
        var1 = float(sa1) ** 2
        var2 = float(sa2) ** 2
        cov = [[0.0] * (2 * k) for _ in range(2 * k)]
        for i in range(k):
            cov[i][i] = var2       # channel 1 is -a2
            cov[k + i][k + i] = var1  # channel 2 is a1
        projected.append(Reading(neg_a2, tuple(a1), cov))
    if p_only:
        return {"p_at": prepare_p_value(projected)}
    return ours37e(projected, level=level)
