"""E19: Door B2 — Shared-Fluke (Jointly Spherical) Class, Walls 1-4, and Participation-Ratio df.

Exploration branch `explore/e19-door-b-shared-fluke` (from `main` `62e0390`).
Nothing in `definition/`, `problems/`, `rulings.md`, or `met/` is modified.

Pure Python 3 standard library (reusing `met.ours34` primitives without modifying them).

Implements the exact numerical checks and theorems for:
  - E19-1: Jointly spherical / shared-fluke class W_{joint-sph} (Kariya 1981;
           Anderson-Fang-Hsu 1986), rescue of F2 uniqueness vs E18-2, exact 95%
           coverage of t_joint under multivariate Cauchy / uniform-on-ball, and
           Herschel-Maxwell independence boundary (Wall 4).
  - E19-2: Wall 2 — Sharp assumption-free Scene A width lower bound B_low(w0; M, alpha)
           under sup_{v >= 1} P_v(|X| > B(W)) <= alpha, exact restricted-scale
           LR_{v >= 1} statistic and exact quadrature calibration across M.
  - E19-3: Wall 1 — Hilltop + Weak-Signal + Disagreement-Widening Trilemma:
           fixed-cut F-ratio weak-signal collapse, eta_share*(K - K_min) pure-noise
           undercoverage, jointly spherical conditional LR_line / LR_pos given (U, ||V||),
           and composite v >= 1 CLR given U alone.
  - E19-4: Wall 3 — Participation-ratio effective df M_PR = (sum E_i)^2 / (sum E_i^2 / k_i):
           deterministic M_PR <= M_nz set inclusion, exact Z, 0/0-continuity,
           noise-dilution resistance, L25(b) additive state (K, C, S1, S2), and the
           L19 mixed-strength agreeing-pair break.
"""
from dataclasses import dataclass
import math
import random

from met.ours34 import (
    Reading,
    _SpanPre,
    adapt_reading,
    chi2_sf,
    inv_norm_cdf,
    norm_cdf,
    ours34,
    reg_inc_beta,
    scalar,
    t_sf_two_sided,
)


# =============================================================================
# Special functions & deterministic 1D quadrature helpers
# =============================================================================

def chi2_cdf(x, df):
    if x <= 0.0:
        return 0.0
    return max(0.0, min(1.0, 1.0 - chi2_sf(x, df)))


def t_crit_two_sided(df, alpha=0.05):
    """Exact two-sided critical value t_{df, 1 - alpha/2} via bisection on t_sf_two_sided."""
    if df <= 0.0:
        return math.inf
    if df == 1:
        return math.tan(0.5 * math.pi * (1.0 - alpha))
    lo, hi = 0.0, max(2.0, inv_norm_cdf(1.0 - 0.5 * alpha) * 2.0)
    while t_sf_two_sided(hi, df) > alpha and hi < 1e12:
        hi *= 2.0
    for _ in range(90):
        mid = 0.5 * (lo + hi)
        if t_sf_two_sided(mid, df) > alpha:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def f_sf(x, df1, df2):
    """Upper tail P(F_{df1, df2} >= x) via regularized incomplete beta."""
    if x <= 0.0:
        return 1.0
    if math.isinf(x):
        return 0.0
    if df1 <= 0.0 or df2 <= 0.0:
        return 1.0
    z = df2 / (df2 + df1 * x)
    return reg_inc_beta(0.5 * df2, 0.5 * df1, z)


def beta_cosine_sf(cos2, df):
    """Exact P(Beta(1/2, df/2) >= cos2) for any real df > 0.
    Equals t_sf_two_sided(sqrt(df * cos2 / (1 - cos2)), df), with no 0/0 issue at cos2 = 1.
    """
    if cos2 <= 0.0:
        return 1.0
    if df <= 0.0:
        return 1.0
    if cos2 >= 1.0:
        return 0.0
    return reg_inc_beta(0.5 * df, 0.5, max(0.0, 1.0 - cos2))


def _gauss_legendre_nodes_weights(n=64):
    """Gauss-Legendre nodes and weights on [0, 1]."""
    nodes, weights = [], []
    for i in range(1, n + 1):
        x = math.cos(math.pi * (i - 0.25) / (n + 0.5))
        for _ in range(30):
            p0, p1 = 1.0, x
            for k in range(2, n + 1):
                p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
            dp = n * (x * p1 - p0) / (x * x - 1.0)
            dx = -p1 / dp
            x += dx
            if abs(dx) < 1e-15:
                break
        w = 2.0 / ((1.0 - x * x) * dp * dp)
        nodes.append(0.5 * (x + 1.0))
        weights.append(0.5 * w)
    return nodes, weights


_GL64_X, _GL64_W = _gauss_legendre_nodes_weights(64)


# =============================================================================
# Core whitened-space geometry (exact orthonormal bases for L_i(phi), L_i^perp(phi))
# =============================================================================

def _dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def _norm2(a):
    return sum(x * x for x in a)


def _mat_vec(M, v):
    return [sum(row[j] * v[j] for j in range(len(v))) for row in M]


def _mat_T_vec(M, v):
    ncols = len(M[0])
    return [sum(M[i][j] * v[i] for i in range(len(v))) for j in range(ncols)]


def _gram_schmidt_columns(cols):
    """Orthonormalize a list of column vectors in R^n."""
    basis = []
    for col in cols:
        v = list(col)
        for q in basis:
            proj = _dot(q, v)
            for idx in range(len(v)):
                v[idx] -= proj * q[idx]
        nrm = math.sqrt(_norm2(v))
        if nrm > 1e-14:
            basis.append([x / nrm for x in v])
    return basis


def _orthonormal_complement(basis, n):
    """Return an orthonormal basis for the orthogonal complement of `basis` in R^n."""
    comp = []
    for e_idx in range(n):
        v = [1.0 if j == e_idx else 0.0 for j in range(n)]
        for q in basis:
            proj = _dot(q, v)
            for j in range(n):
                v[j] -= proj * q[j]
        for q in comp:
            proj = _dot(q, v)
            for j in range(n):
                v[j] -= proj * q[j]
        nrm = math.sqrt(_norm2(v))
        if nrm > 1e-12:
            comp.append([x / nrm for x in v])
        if len(basis) + len(comp) == n:
            break
    return comp


class WhitenedReading:
    """Thin wrapper around `met.ours34._SpanPre` exposing `.k`, `.E`, `.zW`, `.bf`, `.ba`,
    and `.eval_phi(phi)` for exact cancellation-free (K_i, S_i, C_i) evaluation.
    """
    __slots__ = ("pre", "k", "is_exact_zero", "E", "zW", "bf", "ba")

    def __init__(self, reading):
        r = adapt_reading(reading)
        pre = _SpanPre(r)
        self.pre = pre
        self.k = pre.k
        self.is_exact_zero = pre.is_exact_zero
        if pre.is_exact_zero:
            self.zW = (0.0,) * (2 * pre.k)
            self.bf = ()
            self.ba = ()
            self.E = 0.0
        else:
            self.zW = pre.zW
            self.bf = pre.bf
            self.ba = pre.ba
            self.E = _norm2(pre.zW)

    def eval_phi(self, phi):
        return self.pre.eval_phi_pq(math.sin(phi), math.cos(phi))


def whitened_reading(reading):
    if isinstance(reading, WhitenedReading):
        return reading
    return WhitenedReading(reading)


def whitened_frames(wr, phi):
    """For a WhitenedReading `wr` at angle `phi`, return orthonormal column bases
    (Q_U, Q_V) of L_i(phi) and L_i^perp(phi) in R^{2 k_i}, plus coordinate vectors
    (u_coords, v_coords) in R^{k_i} so that:
        zW = sum_j u_coords[j] Q_U[j] + sum_j v_coords[j] Q_V[j],
        ||u_coords||^2 = ||U_i||^2,   ||v_coords||^2 = ||V_i||^2 = K_i(phi).
    """
    k = wr.k
    n = 2 * k
    if wr.is_exact_zero:
        return [], [], [0.0] * k, [0.0] * k
    c, s = math.cos(phi), math.sin(phi)
    raw_cols = [
        [s * wr.bf[j][t] + c * wr.ba[j][t] for t in range(n)]
        for j in range(k)
    ]
    Q_U = _gram_schmidt_columns(raw_cols)
    Q_V = _orthonormal_complement(Q_U, n)
    u_coords = [_dot(q, wr.zW) for q in Q_U]
    v_coords = [_dot(q, wr.zW) for q in Q_V]
    return Q_U, Q_V, u_coords, v_coords


def reading_K_S_C(wr, phi):
    """Evaluate (K_i(phi), S_i(phi), C_i(phi)) for a single WhitenedReading."""
    K_i, S_i, C_i = wr.eval_phi(phi)
    return K_i, S_i, C_i


def series_K_S_C_M(wrs, phi):
    """Aggregate (K, S, C, M_nz, S1, S2) across whitened readings."""
    K = S = C = S1 = S2 = 0.0
    M_nz = 0
    for wr in wrs:
        k_i, s_i, c_i = wr.eval_phi(phi)
        K += k_i
        S += s_i
        C += c_i
        E_i = wr.E
        if E_i > 0.0:
            M_nz += wr.k
            S1 += E_i
            S2 += (E_i * E_i) / wr.k
    return K, S, C, M_nz, S1, S2


def _min_K_over_domain(wrs, domain="positive", n_grid=180):
    """Find (K_min, phi_min) over [0, pi/2] ('positive') or [0, pi) ('line')
    using dense grid + golden-section polish around the best grid point.
    """
    hi_end = 0.5 * math.pi if domain == "positive" else math.pi
    step = hi_end / n_grid
    best_K = math.inf
    best_phi = 0.0
    for idx in range(n_grid + 1):
        phi = min(hi_end, idx * step)
        val = sum(wr.eval_phi(phi)[0] for wr in wrs)
        if val < best_K:
            best_K = val
            best_phi = phi
    # Golden-section polish on [max(0, best_phi - step), min(hi_end, best_phi + step)]
    a = max(0.0, best_phi - step)
    b = min(hi_end, best_phi + step)
    gr = (math.sqrt(5.0) - 1.0) * 0.5
    c_pt = b - gr * (b - a)
    d_pt = a + gr * (b - a)
    fc = sum(wr.eval_phi(c_pt)[0] for wr in wrs)
    fd = sum(wr.eval_phi(d_pt)[0] for wr in wrs)
    for _ in range(35):
        if fc < fd:
            b, d_pt, fd = d_pt, c_pt, fc
            c_pt = b - gr * (b - a)
            fc = sum(wr.eval_phi(c_pt)[0] for wr in wrs)
        else:
            a, c_pt, fc = c_pt, d_pt, fd
            d_pt = a + gr * (b - a)
            fd = sum(wr.eval_phi(d_pt)[0] for wr in wrs)
    phi_opt = 0.5 * (a + b)
    K_opt = sum(wr.eval_phi(phi_opt)[0] for wr in wrs)
    if K_opt < best_K:
        best_K, best_phi = K_opt, phi_opt
    return best_K, best_phi


# =============================================================================
# E19-1: Jointly Spherical / Shared-Fluke Samplers & Exact t_joint
# =============================================================================

def _chi2_draw(df, rng):
    return sum(rng.gauss(0.0, 1.0) ** 2 for _ in range(df))


def sample_joint_spherical_readings(true_m, specs, law, rng):
    """Generate a list of Readings from a true mass `true_m` and instrument/signal specs.

    Each element of `specs` is a tuple (a_true_vec, sigma_f, sigma_a) where a_true_vec
    is a list/tuple of length d (so k = d, F_true = true_m * a_true).
    `law` in:
      - 'gaussian': i.i.d. N(0, 1) whitened noise
      - 'multivariate_cauchy': shared v = 1 / chi2_1 across all 2M coordinates
      - 'multivariate_t3': shared v = 3 / chi2_3 across all 2M coordinates
      - 'uniform_ball': e uniform on unit ball in R^{2M} (rescaled by sqrt(2M+2) to unit var)
      - 'per_reading_cauchy': independent v_i = 1 / chi2_1 per reading (Wall 4 control)
    """
    M = sum(len(a_vec) for a_vec, _, _ in specs)
    dim = 2 * M
    if law == "gaussian":
        e = [rng.gauss(0.0, 1.0) for _ in range(dim)]
    elif law == "multivariate_cauchy":
        scale = 1.0 / math.sqrt(max(1e-30, _chi2_draw(1, rng)))
        e = [scale * rng.gauss(0.0, 1.0) for _ in range(dim)]
    elif law == "multivariate_t3":
        scale = math.sqrt(3.0 / max(1e-30, _chi2_draw(3, rng)))
        e = [scale * rng.gauss(0.0, 1.0) for _ in range(dim)]
    elif law == "uniform_ball":
        g = [rng.gauss(0.0, 1.0) for _ in range(dim)]
        nrm = math.sqrt(max(1e-30, _norm2(g)))
        rad = (rng.random() ** (1.0 / dim)) * math.sqrt(dim + 2.0)
        e = [rad * x / nrm for x in g]
    elif law == "per_reading_cauchy":
        e = []
        for a_vec, _, _ in specs:
            d = len(a_vec)
            scale = 1.0 / math.sqrt(max(1e-30, _chi2_draw(1, rng)))
            e.extend(scale * rng.gauss(0.0, 1.0) for _ in range(2 * d))
    else:
        raise ValueError(f"Unknown law: {law}")

    readings = []
    pos = 0
    for a_vec, sf, sa in specs:
        d = len(a_vec)
        ef = e[pos:pos + d]
        ea = e[pos + d:pos + 2 * d]
        pos += 2 * d
        F = [true_m * a_vec[j] + sf * ef[j] for j in range(d)]
        A = [a_vec[j] + sa * ea[j] for j in range(d)]
        cov = [[0.0] * (2 * d) for _ in range(2 * d)]
        for j in range(d):
            cov[j][j] = sf * sf
            cov[d + j][d + j] = sa * sa
        readings.append(Reading(F, A, cov))
    return readings


def t_joint_p_value(wrs, phi):
    """Exact jointly-spherical Student-t p-value at angle `phi` (requires M_nz >= 2)."""
    K, S, C, M_nz, _, _ = series_K_S_C_M(wrs, phi)
    if M_nz < 2 or C <= 0.0 or K <= 0.0:
        return 1.0
    Z2 = (S * S) / C
    cos2 = min(1.0, max(0.0, Z2 / K))
    return beta_cosine_sf(cos2, M_nz - 1)


def t45_p_value(wrs, phi):
    """Exact Gaussian conditional score (T45) p-value at angle `phi`."""
    _, S, C, _, _, _ = series_K_S_C_M(wrs, phi)
    if C <= 0.0:
        return 1.0
    z = abs(S) / math.sqrt(C)
    return 2.0 * (1.0 - norm_cdf(z))


# =============================================================================
# E19-2: Wall 2 — Scene A Lower Bound under v >= 1 & Exact Restricted-Scale LR_{v>=1}
# =============================================================================

def scene_a_lower_bound(w0, M, alpha=0.05):
    """Compute the sharp assumption-free lower bound on sup_{0 <= w <= w0} B(w) for ANY
    measurable test |X| <= B(W) satisfying sup_{v >= 1} P_v(|X| > B(W)) <= alpha:

        B_low(w0; M, alpha) = sup_{v >= 1: F_{chi2_{M-1}}(w0^2 / v) > alpha}
                                  sqrt(v) * Phi^{-1}(1 - alpha / (2 * F_{chi2_{M-1}}(w0^2 / v))).

    Returns (B_low, v_star).
    """
    df = M - 1
    if df < 1:
        return math.inf, math.inf

    def obj(v):
        p_w = chi2_cdf((w0 * w0) / v, df)
        if p_w <= alpha:
            return -1.0
        q = 1.0 - alpha / (2.0 * p_w)
        if q <= 0.5:
            return 0.0
        return math.sqrt(v) * inv_norm_cdf(q)

    # Scan log-spaced v >= 1 up to where F_{chi2}(w0^2/v) drops below alpha
    best_val = 0.0
    best_v = 1.0
    # Upper v where F_{chi2}(w0^2/v) ~ alpha
    v_max = 1.0
    while chi2_cdf((w0 * w0) / v_max, df) > alpha and v_max < 1e12:
        v_max *= 2.0
    n_scan = 400
    log_max = math.log(max(v_max, 1.0001))
    for i in range(n_scan + 1):
        v = math.exp(log_max * i / n_scan)
        val = obj(v)
        if val > best_val:
            best_val, best_v = val, v
    # Golden-section refinement around best_v
    a = max(1.0, best_v / 1.5)
    b = min(v_max, best_v * 1.5)
    gr = (math.sqrt(5.0) - 1.0) * 0.5
    c_pt = b - gr * (b - a)
    d_pt = a + gr * (b - a)
    fc, fd = obj(c_pt), obj(d_pt)
    for _ in range(45):
        if fc > fd:
            b, d_pt, fd = d_pt, c_pt, fc
            c_pt = b - gr * (b - a)
            fc = obj(c_pt)
        else:
            a, c_pt, fc = c_pt, d_pt, fd
            d_pt = a + gr * (b - a)
            fd = obj(d_pt)
    v_opt = 0.5 * (a + b)
    val_opt = obj(v_opt)
    if val_opt > best_val:
        best_val, best_v = val_opt, v_opt
    return best_val, best_v


def ours34_boundary(w0, M, alpha=0.05):
    """Exact acceptance boundary B_{ours34}(w0) = max(z_{1-alpha/2}, t_{M-1, 1-alpha/2} * w0 / sqrt(M-1))."""
    z_crit = inv_norm_cdf(1.0 - 0.5 * alpha)
    if M < 2:
        return z_crit
    t_crit = t_crit_two_sided(M - 1, alpha)
    return max(z_crit, t_crit * w0 / math.sqrt(M - 1))


def lr_v_ge_1_stat(X, W2, M):
    """Exact restricted-scale 2 log LR_{v >= 1} for X ~ N(0, v), W^2 ~ v chi2_{M-1}, v >= 1."""
    K = X * X + W2
    v0 = max(1.0, K / M)
    v1 = max(1.0, W2 / M)
    return M * math.log(v0 / v1) + K / v0 - W2 / v1


def lr_v_ge_1_boundary(w0, M, c_crit):
    """Exact acceptance boundary |X| <= B_LR(w0; M, c_crit) inverting lr_v_ge_1_stat(X, w0^2, M) <= c_crit."""
    W2 = w0 * w0
    if W2 >= M:
        return math.sqrt(max(0.0, W2 * math.expm1(c_crit / M)))
    if c_crit <= M - W2:
        return math.sqrt(max(0.0, c_crit))
    K_crit = M * math.exp((c_crit - M + W2) / M)
    return math.sqrt(max(0.0, K_crit - W2))


def lr_v_ge_1_tail_prob(c_crit, M, v):
    """Exact P_v(2 log LR_{v >= 1} > c_crit) via deterministic Gauss-Legendre quadrature
    over S = W^2 / v ~ chi2_{M-1}, mapped via S = (u / (1 - u))^2 on u in (0, 1).
    """
    df = M - 1
    half_df = 0.5 * df
    log_norm = -half_df * math.log(2.0) - math.lgamma(half_df)
    total = 0.0
    sqrt_v = math.sqrt(v)
    for u, w_gl in zip(_GL64_X, _GL64_W):
        if u <= 1e-15 or u >= 1.0 - 1e-15:
            continue
        t = u / (1.0 - u)
        s = t * t
        ds_du = 2.0 * t / ((1.0 - u) * (1.0 - u))
        log_pdf = log_norm + (half_df - 1.0) * math.log(s) - 0.5 * s
        if log_pdf < -700.0:
            continue
        pdf = math.exp(log_pdf)
        W = math.sqrt(v * s)
        x_crit = lr_v_ge_1_boundary(W, M, c_crit)
        tail_x = 2.0 * (1.0 - norm_cdf(x_crit / sqrt_v))
        total += w_gl * pdf * ds_du * tail_x
    return total


def lr_v_ge_1_sup_size(c_crit, M):
    """Compute (sup_{v >= 1} P_v(2 log LR_{v >= 1} > c_crit), v_star)."""
    # Exact v -> inf limit is P(M log(1 + t_{M-1}^2 / (M-1)) > c_crit)
    t_lim = math.sqrt((M - 1) * math.expm1(c_crit / M))
    p_inf = t_sf_two_sided(t_lim, M - 1)
    best_p, best_v = p_inf, math.inf
    # Scan v in [1, 1000] on log grid
    for i in range(61):
        v = 10.0 ** (3.0 * i / 60.0)
        p = lr_v_ge_1_tail_prob(c_crit, M, v)
        if p > best_p:
            best_p, best_v = p, v
    return best_p, best_v


def calibrate_lr_v_ge_1(M, alpha=0.05):
    """Exact type-safe critical value c_exact(M, alpha) for 2 log LR_{v >= 1} such that
    sup_{v >= 1} P_v(2 log LR_{v >= 1} > c_exact) = alpha.
    """
    t_crit = t_crit_two_sided(M - 1, alpha)
    c_inf = M * math.log(1.0 + (t_crit * t_crit) / (M - 1))
    c_1 = inv_norm_cdf(1.0 - 0.5 * alpha) ** 2
    lo = max(c_1, c_inf)
    # Check if lo already achieves sup <= alpha
    p_lo, _ = lr_v_ge_1_sup_size(lo, M)
    if p_lo <= alpha + 1e-9:
        return lo
    hi = lo * 1.5
    while lr_v_ge_1_sup_size(hi, M)[0] > alpha:
        hi *= 1.5
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        if lr_v_ge_1_sup_size(mid, M)[0] > alpha:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def interval_for_boundary_rule(readings, boundary_fn, m_grid=None):
    """Evaluate compatible mass interval [lo, hi] for any rule |Z_T45(phi)| <= boundary_fn(W(phi), M)."""
    wrs = [whitened_reading(r) for r in readings]
    if m_grid is None:
        m_grid = [0.005 * i for i in range(1, 2400)]
    kept = []
    for m in m_grid:
        phi = math.atan(m)
        K, S, C, M_nz, _, _ = series_K_S_C_M(wrs, phi)
        if C <= 0.0:
            kept.append(m)
            continue
        Z = abs(S) / math.sqrt(C)
        W = math.sqrt(max(0.0, K - Z * Z))
        if Z <= boundary_fn(W, M_nz):
            kept.append(m)
    if not kept:
        return None
    return (kept[0], kept[-1])


# =============================================================================
# E19-3: Wall 1 — Hilltop + Weak-Signal + Disagreement-Widening Trilemma
# =============================================================================

def fixed_cut_f_ratio(wrs, phi, domain="positive"):
    """F(phi) = (K(phi) - K_min) / (K_min / (M - 1)) and naive F_{1, M-1} p-value."""
    K_phi, _, _, M_nz, _, _ = series_K_S_C_M(wrs, phi)
    K_min, _ = _min_K_over_domain(wrs, domain=domain)
    if M_nz < 2:
        return 0.0, 1.0
    if K_min <= 1e-15:
        return math.inf if K_phi > 1e-15 else 0.0, 0.0 if K_phi > 1e-15 else 1.0
    F_val = max(0.0, K_phi - K_min) / (K_min / (M_nz - 1))
    return F_val, f_sf(F_val, 1, M_nz - 1)


def eta_share_weighted_stat(wrs, phi):
    """Single scalar reliability weight eta_share = (lam_max - lam_min) / lam_max
    multiplied into (K(phi) - K_min_line), where K_min_line = min_{phi in [0, pi)} K(phi)
    and K_max_line = max_{phi in [0, pi)} K(phi).
    """
    K_phi = sum(wr.eval_phi(phi)[0] for wr in wrs)
    K_min, _ = _min_K_over_domain(wrs, domain="line")
    # K_max_line = sum(E_i) - K_min_line on 1-instrument; compute generally via grid
    best_max = -1.0
    for idx in range(180):
        val = sum(wr.eval_phi(math.pi * idx / 180.0)[0] for wr in wrs)
        if val > best_max:
            best_max = val
    if best_max <= 1e-15:
        return 0.0, 0.0
    eta_share = max(0.0, best_max - K_min) / best_max
    stat = eta_share * max(0.0, K_phi - K_min)
    return stat, eta_share


def _rebuild_whitened_readings_from_UV(wrs, frames, v_new_flat):
    """Rebuild lightweight WhitenedReading-compatible objects from fixed U_i and new V_i
    in R^{k_i} coordinates, keeping each reading's whitened basis (bf, ba) exact.
    """
    out = []
    pos = 0
    for wr, (Q_U, Q_V, u_coords, _) in zip(wrs, frames):
        k = wr.k
        v_c = v_new_flat[pos:pos + k]
        pos += k
        if wr.is_exact_zero:
            out.append(_ShallowWhitened(wr.bf, wr.ba, (0.0,) * (2 * k), k, True))
            continue
        n = 2 * k
        z_new = [0.0] * n
        for j in range(k):
            uj = u_coords[j]
            vj = v_c[j]
            qU = Q_U[j]
            qV = Q_V[j]
            for r in range(n):
                z_new[r] += uj * qU[r] + vj * qV[r]
        out.append(_ShallowWhitened(wr.bf, wr.ba, tuple(z_new), k, False))
    return out


class _ShallowWhitened:
    """Fast minimal WhitenedReading clone for conditional MC draws (same bf, ba, new zW)."""
    __slots__ = ("bf", "ba", "zW", "k", "is_exact_zero", "E")

    def __init__(self, bf, ba, zW, k, is_exact_zero=False):
        self.bf = bf
        self.ba = ba
        self.zW = zW
        self.k = k
        self.is_exact_zero = is_exact_zero
        self.E = 0.0 if is_exact_zero else _norm2(zW)

    def eval_phi(self, phi):
        if self.is_exact_zero:
            return 0.0, 0.0, 0.0
        k = self.k
        n = 2 * k
        c, s = math.cos(phi), math.sin(phi)
        if k == 1:
            b0 = s * self.bf[0][0] + c * self.ba[0][0]
            b1 = s * self.bf[0][1] + c * self.ba[0][1]
            nb2 = b0 * b0 + b1 * b1
            if nb2 <= 0.0:
                return self.E, 0.0, 0.0
            dot_bz = b0 * self.zW[0] + b1 * self.zW[1]
            return max(0.0, self.E - (dot_bz * dot_bz) / nb2), 0.0, 0.0
        cols = [
            [s * self.bf[j][t] + c * self.ba[j][t] for t in range(n)]
            for j in range(k)
        ]
        Q = _gram_schmidt_columns(cols)
        proj2 = sum(_dot(q, self.zW) ** 2 for q in Q)
        return max(0.0, self.E - proj2), 0.0, 0.0


def joint_spherical_clr_p(wrs, phi, domain="line", n_mc=1500, seed=0):
    """Exact conditional LR test given (U, ||V||) under W_{joint-sph} (Neyman structure).
    Under H_0: phi, hat{V} ~ Unif(S^{M-1}) independent of (U, ||V||).
    Test statistic: T = K(phi) - min_{psi in domain} K(psi).
    Returns (p_value, T_obs).
    """
    frames = [whitened_frames(wr, phi) for wr in wrs]
    v_obs = []
    for _, _, _, vc in frames:
        v_obs.extend(vc)
    M = len(v_obs)
    r_V = math.sqrt(_norm2(v_obs))
    if M == 0 or r_V <= 1e-15:
        return 1.0, 0.0

    K_phi = r_V * r_V
    K_min_obs, _ = _min_K_over_domain(wrs, domain=domain, n_grid=90)
    T_obs = max(0.0, K_phi - K_min_obs)

    rng = random.Random(seed)
    ge_count = 0
    for _ in range(n_mc):
        g = [rng.gauss(0.0, 1.0) for _ in range(M)]
        gn = math.sqrt(max(1e-30, _norm2(g)))
        v_draw = [r_V * x / gn for x in g]
        wrs_b = _rebuild_whitened_readings_from_UV(wrs, frames, v_draw)
        K_min_b, _ = _min_K_over_domain(wrs_b, domain=domain, n_grid=90)
        T_b = max(0.0, K_phi - K_min_b)
        if T_b >= T_obs - 1e-11:
            ge_count += 1
    return (1 + ge_count) / (n_mc + 1), T_obs


def composite_v_clr_p(wrs, phi, v_values=(1.0, 4.0, 16.0, 100.0, 1000.0),
                      domain="line", n_mc=600, seed=0):
    """Composite v >= 1 conditional LR test given U alone:
    For each v in v_values, draws V ~ N(0, v I_M) holding U fixed, computes
    2 log LR_{v >= 1}(phi) = M log(v0 / v_alt) + K(phi)/v0 - K_min/v_alt,
    and returns (sup_p, {v: p_v}, stat_obs).
    """
    frames = [whitened_frames(wr, phi) for wr in wrs]
    v_obs = []
    for _, _, _, vc in frames:
        v_obs.extend(vc)
    M = len(v_obs)
    if M == 0:
        return 1.0, {v: 1.0 for v in v_values}, 0.0

    def lr_profile(K_val, K_min_val):
        v0 = max(1.0, K_val / M)
        v1 = max(1.0, K_min_val / M)
        return M * math.log(v0 / v1) + K_val / v0 - K_min_val / v1

    K_obs = _norm2(v_obs)
    K_min_obs, _ = _min_K_over_domain(wrs, domain=domain, n_grid=90)
    stat_obs = lr_profile(K_obs, K_min_obs)

    rng = random.Random(seed)
    # Use common standard-normal draws across v for clean monotonicity
    z_draws = [[rng.gauss(0.0, 1.0) for _ in range(M)] for _ in range(n_mc)]
    p_by_v = {}
    for v in v_values:
        sv = math.sqrt(v)
        ge = 0
        for z in z_draws:
            v_draw = [sv * x for x in z]
            K_b = _norm2(v_draw)
            wrs_b = _rebuild_whitened_readings_from_UV(wrs, frames, v_draw)
            K_min_b, _ = _min_K_over_domain(wrs_b, domain=domain, n_grid=90)
            if lr_profile(K_b, K_min_b) >= stat_obs - 1e-11:
                ge += 1
        p_by_v[v] = (1 + ge) / (n_mc + 1)
    return max(p_by_v.values()), p_by_v, stat_obs


# =============================================================================
# E19-4: Wall 3 — Participation-Ratio Effective df M_PR & L25(b) Additive State
# =============================================================================

@dataclass
class ParticipationState:
    """Fixed-size additive monoid (K(phi), C(phi), S1, S2) for L25(b) block combination.
    Exact 0/0 readings contribute (0, 0, 0, 0) (exact Z identity).
    """
    phi_grid: tuple
    K: tuple
    C: tuple
    S1: float
    S2: float

    @classmethod
    def from_readings(cls, readings, phi_grid):
        wrs = [whitened_reading(r) for r in readings]
        K_vals = []
        C_vals = []
        S1 = sum(wr.E for wr in wrs)
        S2 = sum((wr.E * wr.E) / wr.k for wr in wrs)
        for phi in phi_grid:
            k_sum = 0.0
            c_sum = 0.0
            for wr in wrs:
                ki, _, ci = wr.eval_phi(phi)
                k_sum += ki
                c_sum += ci
            K_vals.append(k_sum)
            C_vals.append(c_sum)
        return cls(tuple(phi_grid), tuple(K_vals), tuple(C_vals), S1, S2)

    def combine(self, other):
        if self.phi_grid != other.phi_grid:
            raise ValueError("phi_grid mismatch")
        return ParticipationState(
            self.phi_grid,
            tuple(a + b for a, b in zip(self.K, other.K)),
            tuple(a + b for a, b in zip(self.C, other.C)),
            self.S1 + other.S1,
            self.S2 + other.S2,
        )

    @property
    def m_pr(self):
        if self.S2 <= 0.0:
            return 0.0
        return (self.S1 * self.S1) / self.S2


def m_pr_from_wrs(wrs):
    """Scale-invariant, zero-parameter participation ratio M_PR = (sum E_i)^2 / (sum E_i^2 / k_i)."""
    S1 = sum(wr.E for wr in wrs)
    S2 = sum((wr.E * wr.E) / wr.k for wr in wrs)
    if S2 <= 0.0:
        return 0.0
    return (S1 * S1) / S2


def t_pr_p_value(wrs, phi):
    """Continuous participation-ratio Student-t p-value using df = M_PR - 1.
    Guarantees p_PR(phi) >= p_{t_joint}(phi) pointwise because M_PR <= M_nz deterministically.
    """
    K, S, C, _, S1, S2 = series_K_S_C_M(wrs, phi)
    m_pr = (S1 * S1) / S2 if S2 > 0.0 else 0.0
    if m_pr <= 1.0 or C <= 0.0 or K <= 0.0:
        return 1.0
    Z2 = (S * S) / C
    cos2 = min(1.0, max(0.0, Z2 / K))
    return beta_cosine_sf(cos2, m_pr - 1.0)


def floor_pr_p_value(wrs, phi):
    """Floor union of T45 and t_PR: max(p_T45, p_PR)."""
    return max(t45_p_value(wrs, phi), t_pr_p_value(wrs, phi))


# =============================================================================
# E19-6: Zero-Hitting Fixed-Cut Family eta_share^p * (K - K_min) & eta_share^p * F
# =============================================================================

def eval_zero_hitting_eta_power_1instr(M, deltas, p_list=(1, 2, 3, 4, 6), n_rep=2500, seed=42):
    """Exact 1-instrument Monte Carlo evaluation of worst-case rejection rates
    sup_{Delta in deltas} P_Delta(T > cut) for the two zero-hitting fixed-cut families:
      - Fixed v=1:        eta_share^p * (K(m0) - K_min) > chi2_{1, 0.95} (3.8415)
      - Scale-invariant:  eta_share^p * F(m0)           > F_{1, M-1, 0.95}
    where eta_share = (lam_max - lam_min) / lam_max and F = (K(m0) - K_min) / (K_min / (M - 1)).

    Uses the exact orthogonal-invariance 3-normal + 2-chi2 representation of (||U||^2, ||V||^2, U^T V).
    Returns (max_rej_v1, max_rej_sph), each a dict {p: (max_rate, argmax_Delta)}.
    """
    rng = random.Random(seed)
    c_chi2 = 3.841458820694124
    c_F = t_crit_two_sided(M - 1, 0.05) ** 2
    max_rej_v1 = {p: (0.0, 0.0) for p in p_list}
    max_rej_sph = {p: (0.0, 0.0) for p in p_list}
    for D in deltas:
        sd = math.sqrt(D)
        rej_v1 = {p: 0 for p in p_list}
        rej_sph = {p: 0 for p in p_list}
        for _ in range(n_rep):
            u1 = sd + rng.gauss(0.0, 1.0)
            u_perp = math.sqrt(sum(rng.gauss(0.0, 1.0) ** 2 for _ in range(M - 1)))
            v1 = rng.gauss(0.0, 1.0)
            v2 = rng.gauss(0.0, 1.0)
            v_rem2 = sum(rng.gauss(0.0, 1.0) ** 2 for _ in range(M - 2)) if M > 2 else 0.0
            uu = u1 * u1 + u_perp * u_perp
            vv = v1 * v1 + v2 * v2 + v_rem2
            uv = u1 * v1 + u_perp * v2
            tr = uu + vv
            disc = math.sqrt((uu - vv) ** 2 + 4.0 * uv * uv)
            lmax = 0.5 * (tr + disc)
            lmin = max(1e-30, 0.5 * (tr - disc))
            eta = (lmax - lmin) / lmax if lmax > 0.0 else 0.0
            dK = max(0.0, vv - lmin)
            F = dK / (lmin / (M - 1))
            for p in p_list:
                ep = eta ** p
                if ep * dK > c_chi2:
                    rej_v1[p] += 1
                if ep * F > c_F:
                    rej_sph[p] += 1
        for p in p_list:
            r1 = rej_v1[p] / n_rep
            rs = rej_sph[p] / n_rep
            if r1 > max_rej_v1[p][0]:
                max_rej_v1[p] = (r1, D)
            if rs > max_rej_sph[p][0]:
                max_rej_sph[p] = (rs, D)
    return max_rej_v1, max_rej_sph


# =============================================================================
# E19-7: Unconditional Shared-Fluke Hilltop Killer R_hill = ||V||^2 / ||U||^2
# =============================================================================

def hill_p_value(wrs, phi):
    """Exact unconditional shared-fluke hilltop p-value: P(F_{M, M} >= ||V(phi)||^2 / ||U(phi)||^2).
    Exact F_{M, M} at Delta = 0 across all of W_{joint-sph} on the full type;
    stochastically <= F_{M, M} for every Delta > 0; exactly independent of t_joint(phi).
    Uses only additive state (K(phi), E = sum E_i, M_nz).
    """
    K, _, _, M_nz, S1, _ = series_K_S_C_M(wrs, phi)
    if M_nz < 1 or S1 <= 0.0:
        return 1.0
    U2 = max(0.0, S1 - K)
    if U2 <= 1e-15:
        return 0.0 if K > 1e-15 else 1.0
    return f_sf(K / U2, M_nz, M_nz)


def t_joint_boundary_safe_p_value(wrs, phi):
    """t_joint p-value with exact one-sided boundary handling at phi = 0 (m = 0) and
    phi = pi/2 (m = inf) so boundary minima on [0, inf] are never rejected (R-2026-11-24-4).
    Recall S(phi) = -(1/2) K'(phi):
      - At phi = 0:    S <= 0 means K increases into (0, pi/2] (m = 0 is a local min) -> p = 1.0.
      - At phi = pi/2: S >= 0 means K increases into [0, pi/2) (m = inf is a local min) -> p = 1.0.
    """
    K, S, C, M_nz, _, _ = series_K_S_C_M(wrs, phi)
    if M_nz < 2 or C <= 0.0 or K <= 0.0:
        return 1.0
    Z2 = (S * S) / C
    cos2 = min(1.0, max(0.0, Z2 / K))
    p2 = beta_cosine_sf(cos2, M_nz - 1)
    if phi <= 1e-12:
        return 1.0 if S <= 0.0 else 0.5 * p2
    if phi >= 0.5 * math.pi - 1e-12:
        return 1.0 if S >= 0.0 else 0.5 * p2
    return p2


def combined_unconditional_hilltop_p(wrs, phi, alpha_hill=0.005, alpha_total=0.05, boundary_safe=True):
    """Exact type-safe combined p-value from independent (t_joint, R_hill = ||V||^2 / ||U||^2)
    under W_{joint-sph} via Sidak split: (1 - alpha_t)(1 - alpha_hill) = 1 - alpha_total.
    Returns (p_eff, p_tjoint, p_hill) where p_eff <= alpha_total iff rejected.
    """
    p_tj = t_joint_boundary_safe_p_value(wrs, phi) if boundary_safe else t_joint_p_value(wrs, phi)
    p_hl = hill_p_value(wrs, phi)
    alpha_t = 1.0 - (1.0 - alpha_total) / (1.0 - alpha_hill)
    p_eff = min(1.0, p_tj * (alpha_total / alpha_t), p_hl * (alpha_total / alpha_hill))
    return p_eff, p_tj, p_hl


# =============================================================================
# E19-8: Pareto Frontier of (p_t, p_hill) & Unconditional Lambda_line Blow-up
# =============================================================================

def exact_lambda_line_q95(M, n_rep=8000, seed=42):
    """Exact 95th percentile of unconditional Lambda_line = K(m0) / K_min_line at Delta = 0
    using exact independent (T1 ~ Beta(1/2, (M-1)/2), T2 ~ Beta(M/2, M/2)).
    Returns (c95, t_eff, t_nom, width_ratio).
    """
    rng = random.Random(seed)
    vals = []
    for _ in range(n_rep):
        z1 = rng.gauss(0.0, 1.0) ** 2
        s_rem = sum(rng.gauss(0.0, 1.0) ** 2 for _ in range(M - 1))
        T1 = z1 / (z1 + s_rem)
        s_v = sum(rng.gauss(0.0, 1.0) ** 2 for _ in range(M))
        s_u = sum(rng.gauss(0.0, 1.0) ** 2 for _ in range(M))
        T2 = s_v / (s_u + s_v)
        disc = math.sqrt(max(0.0, 1.0 - 4.0 * T2 * (1.0 - T2) * (1.0 - T1)))
        lam = (1.0 + disc) / max(1e-30, 2.0 * (1.0 - T2) * (1.0 - T1))
        vals.append(lam)
    vals.sort()
    c95 = vals[int(0.95 * n_rep)]
    t_eff = math.sqrt((M - 1) * max(0.0, c95 - 1.0))
    t_nom = t_crit_two_sided(M - 1, 0.05)
    return c95, t_eff, t_nom, t_eff / t_nom
