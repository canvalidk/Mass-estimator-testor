"""ours37e: ours37's Layer-1 curve with the exact Gaussian conditional likelihood-ratio cut.
A probe; NOT the definition.

Written on 2 Dec 2026 at Can's request, following the 2 Dec success condition
(R-2026-12-02-3, R-2026-12-02-4, R-2026-12-02-5; T75 (1); T88 (2); Moreira 2003).

What stays from ours37c (`met/ours37.py`):
  - Full 3D (and general full-type) reading-space geometry, covariance whitening, noise-unit chart
    `m = declared_scale * tan(phi)`, L3 unit invariance, L4 swap duality, L16 rotation invariance.
  - Layer-1 lossless additive evidence curve `K(phi) = sum_i K_i(phi)` and exact L5/L14 two-body
    infimal-convolution composition `K_1 □ K_2` (with the `M_eff <= 1` drop bug in `ours37.py` fixed
    here so 1D scalar parts are never discarded during Layer-1 composition).
  - In the equal-length, unit-noise example of tools/physics_benchmark.py, widening (0° -> 90° widens continuously to `[0, inf]`),
    and splitting on anti-aligned vectors (90° -> 180° rejects the hilltop and keeps
    `[0, m_lo] U [m_hi, inf]`), and retention of minimizers. A tie convention can fall outside that set (O18).

What changes in Layer 2 (the quoted cut):
  - ours37c:  keep m when K(m) - k <= max( q / w,  u k + b k^2 / (l - k) )   [switch + leftover inflation; over 95%]
  - ours37d:  keep m when K(m) - k <=              u k + b k^2 / (l - k)     [no switch; still over 95% at weak push]
  - ours37e:  keep m when p_CLR(m) > 1 - level                               [exact Gaussian CLR; no switch, no inflation]

At each candidate mass `m`, the observed likelihood-ratio rise `K(m) - k_min` is compared against its
exact null distribution under the declared Gaussian errors conditional on each reading's along-line
sufficient statistic `T_i(m)` (Moreira 2003; T75 (1); T88 (2)).

Numerical evaluation:
  - Whenever all non-zero readings share a common 2x2 `(F, a)` noise geometry (including all isotropic
    3D/1D series, spatially anisotropic common-ratio covariances, and correlated `(F, a)` noise with
    any correlation `rho in (-1, 1)`), `K(m) - k_min` given `(T, z)` reduces to an exact piecewise-
    quadratic threshold `w*(z)` on `chi2_{n-1}` integrated deterministically in 1D (closed-form
    `norm_cdf` for `n = 1`; active boundary-layer Gauss-Legendre quadrature for `n >= 2`). Zero Monte
    Carlo draws. NumPy/SciPy can integrate the quadrature nodes together.
  - On genuinely heterogeneous mixed-instrument covariances, estimates the tail by seeded simulation using the
    per-reading orthogonal conditional split `(U_i(m), V_i(m))` (`V_i ~ N(0, I_{k_i})`), matching
    `met/conditional_lr.py` (`null="gaussian"`, `domain="positive"`).

What follows from the rule as written (honest trade-offs; see T88 and `definition/bounds.md`):
  - For one body the ideal conditional test covers the true mass with probability 0.95
    at every fixed push, including zero, for any fixed nonempty Gaussian design.
    T88 reports empirical comparisons by fifths of the leftover and by retained arc.
    See definition/theorems/T89.md for the theorem and the scope of numerical approximations.
  - For two bodies with only the total specified, calibrating at the fitted split can
    undercover even when both masses are positive. See E24 at 67f3510, explore/e24_total_boundary.md.
  - Never collapses to a single point `{m*}` on exact agreement (`k = 0`), and works down to a single
    1D scalar reading (`n = 1`).
  - Disagreement widening was dropped as a requirement in the exploration request.
  - At `push = 0`, exact `0.95` leaves each mass out of 1 in 20 series (`T88 (5)`; open against
    R-2026-09-29-4), while remaining never empty (`m*` always has `p = 1`).
  - Exact `(0, 0)` readings are excluded from `n` so exact `L20` (`0/0`) neutrality holds; a tiny
    non-zero reading `(1e-9, 1e-9)` increments `n` (`T83 (2)` discontinuity at exact zero).

NumPy and SciPy accelerate the numerical work when installed. Single-case calls also run with the standard library.
"""
import math
import random
from functools import lru_cache

from met.ours34 import (
    Reading,
    _SpanPre,
    _dot,
    _orthonormal_basis,
    _solve_spd_small,
    adapt_reading,
    chi2_sf,
    classify_shape,
    isotropic,
    scalar,
)
from met.ours37 import (
    Evidence,
    _invert_mass,
    chi2_1_ppf,
    declared_scale,
)

from met.ours37e_evidence import accelerate_evidence, prepare_evidence
from met.ours37e_clr import chi2_tail, clr_keeps_arc, exact_clr_p_arc, exact_clr_p_arc_many

_HALF_PI = 0.5 * math.pi
_QUARTER_PI = 0.25 * math.pi


# =============================================================================
# Geometry Inspection & General Full-Type Fallback
# =============================================================================

def _term_blocks(pre, sw):
    """Return (gff, gaa, gfa, k) for a term `(pre, sw)` respecting swap flag."""
    if not sw:
        return pre.gff, pre.gaa, pre.gfa, pre.k
    k = pre.k
    gfa_t = tuple(tuple(pre.gfa[j][i] for j in range(k)) for i in range(k))
    return pre.gaa, pre.gff, gfa_t, k


def _analyze_common_geometry(ev):
    """Detect whether an `Evidence` object has a common 2x2 `(F, a)` noise geometry.

    Returns dict with:
      - `is_common`: bool
      - `n`: exact non-zero component count
      - `e_tot`: total whitened reading energy `sum |zW|^2`
      - `r_f`, `theta_arc`: whitened arc parameters (only if `is_common`)
    """
    if hasattr(ev, "clr_geometry"):
        return ev.clr_geometry()
    if getattr(ev, "_composite_parts", None) is not None:
        p1, p2 = ev._composite_parts
        return {
            "is_common": False,
            "is_composite": True,
            "parts": (p1, p2),
            "n": _component_count(p1) + _component_count(p2),
        }

    if ev._exact_terms:
        terms = ev._exact_terms
        n = sum(pre.k for pre, _ in terms)
        e_tot = math.fsum(x * x for pre, _ in terms for x in pre.zW)
        if n == 0:
            return {"is_common": True, "is_composite": False, "n": 0, "e_tot": 0.0, "r_f": 1.0, "theta_arc": _HALF_PI}

        gff0, gaa0, gfa0, k0 = _term_blocks(*terms[0])
        tr_aa = math.fsum(gaa0[i][i] for i in range(k0))
        tr_ff = math.fsum(gff0[i][i] for i in range(k0))
        tr_fa = math.fsum(gfa0[i][i] for i in range(k0))
        if tr_aa <= 0.0 or tr_ff <= 0.0:
            return {"is_common": False, "is_composite": False, "n": n, "e_tot": e_tot}

        lam_f = tr_ff / tr_aa
        lam_fa = tr_fa / tr_aa
        is_common = True
        for pre, sw in terms:
            gff, gaa, gfa, k = _term_blocks(pre, sw)
            for i in range(k):
                for j in range(k):
                    ref_f = max(abs(gff[i][j]), abs(lam_f * gaa[i][j]), 1e-30)
                    if abs(gff[i][j] - lam_f * gaa[i][j]) > 1e-8 * ref_f:
                        is_common = False
                        break
                    ref_fa = max(abs(gfa[i][j]), abs(lam_fa * gaa[i][j]), 1e-30)
                    if abs(gfa[i][j] - lam_fa * gaa[i][j]) > 1e-8 * ref_fa:
                        is_common = False
                        break
                if not is_common:
                    break
            if not is_common:
                break

        if is_common:
            r_f = math.sqrt(lam_f)
            cos_arc = max(-1.0 + 1e-15, min(1.0 - 1e-15, lam_fa / r_f))
            theta_arc = math.acos(cos_arc)
            return {
                "is_common": True,
                "is_composite": False,
                "n": n,
                "e_tot": e_tot,
                "r_f": r_f,
                "theta_arc": theta_arc,
            }
        return {"is_common": False, "is_composite": False, "n": n, "e_tot": e_tot}

    # Bare Evidence without _exact_terms (e.g., passed from external construction)
    if all(x == 0.0 for x in ev.K):
        return {"is_common": True, "is_composite": False, "n": 0, "e_tot": 0.0, "r_f": 1.0, "theta_arc": _HALF_PI}
    n = max(1, int(round(ev.M_eff))) if ev.M_eff > 0.0 else 0
    e_tot = ev.eval_k(0.0) + ev.eval_k(_HALF_PI)
    return {"is_common": True, "is_composite": False, "n": n, "e_tot": e_tot, "r_f": 1.0, "theta_arc": _HALF_PI}


def _component_count(ev):
    if hasattr(ev, "clr_geometry"):
        return ev.n
    if getattr(ev, "_composite_parts", None) is not None:
        p1, p2 = ev._composite_parts
        return _component_count(p1) + _component_count(p2)
    if ev._exact_terms:
        return sum(pre.k for pre, _ in ev._exact_terms)
    if all(x == 0.0 for x in ev.K):
        return 0
    return max(1, int(round(ev.M_eff))) if ev.M_eff > 0.0 else 0


def _theta_of_phi(phi, r_f, theta_arc):
    """Map chart angle `phi in [0, pi/2]` to whitened arc angle `theta in [0, theta_arc]`."""
    if phi <= 0.0:
        return 0.0
    if phi >= _HALF_PI:
        return theta_arc
    if abs(r_f - 1.0) <= 1e-14 and abs(theta_arc - _HALF_PI) <= 1e-14:
        return phi
    p_s = math.sin(phi)
    q_c = math.cos(phi)
    return math.atan2(p_s * r_f * math.sin(theta_arc), q_c + p_s * r_f * math.cos(theta_arc))


def _ensure_het_cache(ev, geom, scan_grid=37):
    """Precompute orthonormal bases of L_i(phi) on `scan_grid` angles once per `Evidence`."""
    cache = geom.get("_het_cache")
    if cache is not None and cache["scan_grid"] == scan_grid:
        return cache
    grid_phis = tuple(_HALF_PI * i / (scan_grid - 1) for i in range(scan_grid))
    grid_pq = tuple((math.sin(ph), math.cos(ph)) for ph in grid_phis)
    terms_info = []
    bases = {}
    for pre, sw in ev._exact_terms:
        k = pre.k
        m2k = 2 * k
        bf = pre.ba if sw else pre.bf
        ba = pre.bf if sw else pre.ba
        gff, gaa, gfa, _ = _term_blocks(pre, sw)
        gsym = tuple(tuple(gfa[i][j] + gfa[j][i] for j in range(k)) for i in range(k))
        design = (bf, ba)
        if design not in bases:
            q_grid = []
            for ps, qc in grid_pq:
                cols = [tuple(ps * bf[j][t] + qc * ba[j][t] for t in range(m2k)) for j in range(k)]
                q_grid.append(tuple(_orthonormal_basis(cols)))
            bases[design] = tuple(q_grid)
        terms_info.append((pre, k, m2k, bf, ba, gff, gaa, gsym, bases[design]))
    cache = {"scan_grid": scan_grid, "grid_phis": grid_phis, "terms": tuple(terms_info)}
    geom["_het_cache"] = cache
    return cache


def _heterogeneous_clr_p(ev, phi0, k_min, geom=None, *, draws=399, seed=2026120237, scan_grid=37):
    """Seeded finite-draw evaluation of the Gaussian conditional LR tail for mixed instruments.

    Matches `met/conditional_lr.py` (`null="gaussian"`, `domain="positive"`): at candidate angle
    `phi0`, splits each non-zero reading's whitened vector `zW` into its along-line projection
    `base_i` and orthogonal complement basis `Q_perp_i`, draws `V_i ~ N(0, I_{k_i})`, and compares
    the null LR drop `K_draw(phi0) - inf_phi K_draw(phi)` with `K(phi0) - k_min`.
    """
    k0 = ev.eval_k(phi0)
    obs = max(0.0, k0 - k_min)
    if obs <= 1e-13 * max(1.0, k0):
        return 1.0

    if geom is None:
        geom = {}
    cache = _ensure_het_cache(ev, geom, scan_grid=scan_grid)
    grid_phis = cache["grid_phis"]
    p0, q0 = math.sin(phi0), math.cos(phi0)
    curvature = sum(pre.eval_phi_pq(q0, p0)[2] if sw else pre.eval_phi_pq(p0, q0)[2]
                    for pre, sw in ev._exact_terms)

    term_prep = []
    for pre, k, m2k, bf, ba, gff, gaa, gsym, q_grid in cache["terms"]:
        L_cols = [tuple(p0 * bf[j][t] + q0 * ba[j][t] for t in range(m2k)) for j in range(k)]
        Q_par = _orthonormal_basis(L_cols)
        Q_perp = []
        for idx in range(m2k):
            w = [1.0 if t == idx else 0.0 for t in range(m2k)]
            for u in list(Q_par) + Q_perp:
                d = _dot(u, w)
                for t in range(m2k):
                    w[t] -= d * u[t]
            nrm = math.sqrt(_dot(w, w))
            if nrm > 1e-10:
                Q_perp.append(tuple(x / nrm for x in w))
            if len(Q_perp) == k:
                break

        base = [0.0] * m2k
        for u in Q_par:
            c_u = _dot(u, pre.zW)
            for t in range(m2k):
                base[t] += c_u * u[t]

        term_prep.append((k, m2k, tuple(base), tuple(Q_perp), bf, ba, gff, gaa, gsym, q_grid))

    # Both paths use the same conditional draws and local/coarse fit searches.
    if draws > 0:
        try:
            from met.ours37e_mixed import batched_tail
        except ImportError:
            pass
        else:
            return batched_tail(cache, term_prep, obs, draws, seed, phi0, curvature)

    def eval_draw_exact(z_draws, ph):
        ps, qc = math.sin(ph), math.cos(ph)
        pp, pq, qq = ps * ps, ps * qc, qc * qc
        tot = 0.0
        for (k, m2k, _, _, bf, ba, gff, gaa, gsym, _), (zd, en) in zip(term_prep, z_draws):
            G = [[pp * gff[i][j] + pq * gsym[i][j] + qq * gaa[i][j] for j in range(k)] for i in range(k)]
            bvec = [math.fsum((ps * bf[j][t] + qc * ba[j][t]) * zd[t] for t in range(m2k)) for j in range(k)]
            alpha = _solve_spd_small(G, bvec)
            # Direct residual remains resolved at a strong push.
            tot += math.fsum((zd[t] - math.fsum((ps * bf[j][t] + qc * ba[j][t]) * alpha[j]
                                                 for j in range(k))) ** 2 for t in range(m2k))
        return tot

    def polish(z_draws, lo, hi):
        c_pt = hi - invphi * (hi - lo)
        d_pt = lo + invphi * (hi - lo)
        fc = eval_draw_exact(z_draws, c_pt)
        fd = eval_draw_exact(z_draws, d_pt)
        for _ in range(14):
            if fc < fd:
                hi, d_pt, fd = d_pt, c_pt, fc
                c_pt = hi - invphi * (hi - lo)
                fc = eval_draw_exact(z_draws, c_pt)
            else:
                lo, c_pt, fc = c_pt, d_pt, fd
                d_pt = lo + invphi * (hi - lo)
                fd = eval_draw_exact(z_draws, d_pt)
        return min(fc, fd, eval_draw_exact(z_draws, 0.5 * (lo + hi)))

    rng = random.Random(seed)
    step = grid_phis[1] - grid_phis[0]
    invphi = 0.5 * (math.sqrt(5.0) - 1.0)
    tol = 1e-9 * max(1.0, obs)
    threshold = obs - tol
    ge = 0

    for _ in range(draws):
        z_draws = []
        k0_draw = 0.0
        for k, m2k, base, Q_perp, *_ in term_prep:
            v = [rng.gauss(0.0, 1.0) for _ in range(k)]
            k0_draw += math.fsum(x * x for x in v)
            zd = tuple(base[t] + math.fsum(v[j] * Q_perp[j][t] for j in range(k)) for t in range(m2k))
            z_draws.append((zd, math.fsum(x * x for x in zd)))

        # Since k_least >= 0, k0_draw - k_least <= k0_draw; cannot reach threshold if k0_draw < threshold
        if k0_draw < threshold:
            continue

        # Fast grid scan using orthonormal bases Q_grid (k dot products per reading per grid point)
        best_i = 0
        best_k = math.inf
        for gi in range(scan_grid):
            ktot = 0.0
            for (*_, q_grid), (zd, en) in zip(term_prep, z_draws):
                quad = 0.0
                for qvec in q_grid[gi]:
                    proj = _dot(qvec, zd)
                    quad += proj * proj
                residual = max(0.0, en - quad)
                if en > 1e8 and residual < 1e-6 * en:
                    basis = q_grid[gi]
                    projs = [_dot(qvec, zd) for qvec in basis]
                    residual = math.fsum((z - math.fsum(c * q[t] for c, q in zip(projs, basis))) ** 2
                                         for t, z in enumerate(zd))
                ktot += residual
            if ktot < best_k:
                best_k = ktot
                best_i = gi

        # If grid minimum already guarantees k0_draw - best_k >= threshold, no polish needed
        if (k0_draw - best_k) >= threshold:
            ge += 1
            continue

        # Local golden-section polish around best grid bracket
        lo = max(0.0, grid_phis[best_i] - step)
        hi = min(_HALF_PI, grid_phis[best_i] + step)
        # The conditional generating angle is a feasible fit even when the
        # entire coarse grid misses its basin. Search both sides of it on the
        # local angular scale, which shrinks with the fitted signal.
        radius = min(step, 2 * math.sqrt(k0_draw / curvature)) if curvature > 0 else step
        k_least = min(best_k, polish(z_draws, max(0., phi0 - radius),
                                     min(_HALF_PI, phi0 + radius)))
        if k0_draw - k_least < threshold:
            k_least = min(k_least, polish(z_draws, lo, hi))
        if (k0_draw - k_least) >= threshold:
            ge += 1

    return (1.0 + ge) / (draws + 1.0)


# =============================================================================
# Two-Body Layer-1 Composition & Joint Conditional LR (T74 (6))
# =============================================================================

def _extract_evidence(obj, *, grid=361):
    if isinstance(obj, Evidence):
        return accelerate_evidence(obj)
    if isinstance(obj, dict) and "state" in obj and isinstance(obj["state"], Evidence):
        return accelerate_evidence(obj["state"])
    if isinstance(obj, dict) and "evidence" in obj and isinstance(obj["evidence"], Evidence):
        return accelerate_evidence(obj["evidence"])
    return prepare_evidence(obj, grid=grid)


def _inf_conv_mass_with_split(e1, e2, M, m1_cands, m2_cands, empty1, empty2):
    """Exact infimal convolution inf_{m1 + m2 = M} (K1(m1) + K2(m2)) on [0, inf],
    returning `(k_val, m1_opt)`."""
    if empty1 and empty2:
        return 0.0, 0.5 * M if math.isfinite(M) else 0.0
    if empty1 or empty2:
        # T74(4): the missing mass is nonnegative, so the observed part
        # can use only [0, M]. Include its feasible stationary minima.
        part, candidates = (e2, m2_cands) if empty1 else (e1, m1_cands)
        k, m = min((part.k_at_mass(x), x) for x in (0., M, *candidates) if x <= M)
        if empty1:
            return k, 0. if m == M else M-m
        return k, m
    if M <= 0.0:
        return e1.eval_k(0.0) + e2.eval_k(0.0), 0.0
    if math.isinf(M):
        k1_min = e1.extrema()[1]
        k2_min = e2.extrema()[1]
        k1_inf = e1.eval_k(_HALF_PI)
        k2_inf = e2.eval_k(_HALF_PI)
        if k1_inf + k2_min <= k1_min + k2_inf:
            return k1_inf + k2_min, math.inf
        return k1_min + k2_inf, e1.extrema()[0]

    def f(m1):
        return e1.k_at_mass(m1) + e2.k_at_mass(M - m1)

    cands = [M * j / 40.0 for j in range(41)]
    for c in m1_cands:
        if math.isfinite(c) and 0.0 <= c <= M:
            cands.append(c)
    for c in m2_cands:
        if math.isfinite(c) and 0.0 <= M - c <= M:
            cands.append(M - c)
    cands.sort()
    best_i = min(range(len(cands)), key=lambda i: f(cands[i]))
    lo = cands[max(0, best_i - 1)]
    hi = cands[min(len(cands) - 1, best_i + 1)]
    invphi = 0.5 * (math.sqrt(5.0) - 1.0)
    invphi2 = 1.0 - invphi
    a, b = lo, hi
    c = a + invphi2 * (b - a)
    d = a + invphi * (b - a)
    fc, fd = f(c), f(d)
    for _ in range(32):
        if b - a <= 1e-11 * M:
            break
        if fc < fd:
            b, d, fd = d, c, fc
            c = a + invphi2 * (b - a)
            fc = f(c)
        else:
            a, c, fc = c, d, fd
            d = a + invphi * (b - a)
            fd = f(d)
    mid = 0.5 * (a + b)
    fmid = f(mid)
    if fc <= fd and fc <= fmid:
        return fc, c
    if fd <= fmid:
        return fd, d
    return fmid, mid


def lump_evidence(first, second, *, grid=361):
    """Layer-1 exact two-body lumping (L5: M = m1 + m2) -> Evidence(K1 □ K2, n1 + n2).

    Unlike `met/ours37.py`'s `lump_evidence`, this never drops a part with `n <= 1`
    (a single 1D scalar reading carries real information in Layer 1); only genuinely
    empty / all-zero parts (`n == 0`) act as flat curves. With one such part
    the total cost is the other curve's running minimum. The separate quote
    still keeps the full ray pending a choice of one-sided calibration.
    """
    e1 = _extract_evidence(first, grid=grid)
    e2 = _extract_evidence(second, grid=grid)
    n1 = _component_count(e1)
    n2 = _component_count(e2)
    empty1 = n1 == 0
    empty2 = n2 == 0
    phi_grid = tuple(_HALF_PI * i / (grid - 1) for i in range(grid))

    def _chart_mass(e, empty):
        if empty:
            return e.scale
        pt = e.extrema()[0]
        return pt if 0.0 < pt < math.inf else e.scale

    chart = _chart_mass(e1, empty1) + _chart_mass(e2, empty2)

    def candidates(part, empty, other_empty):
        if empty:
            return ()
        mins = part.extrema()[4]
        if not other_empty:
            return mins
        # A mixed design can have a local minimum below M while the global
        # minimizer is still inaccessible. Search both halves in their own chart.
        mirror = part.swapped()
        middle = 0.25 * math.pi
        lower = (part.mass_at(p) for p in part._local_minima_phis() if p <= middle)
        upper = (part._mass_above(p) for p in mirror._local_minima_phis() if p <= middle)
        return tuple(sorted(set((*mins, *lower, *upper))))

    m1_mins = candidates(e1, empty1, empty2)
    m2_mins = candidates(e2, empty2, empty1)

    @lru_cache(maxsize=1024)
    def split_at_mass(mass):
        return _inf_conv_mass_with_split(e1, e2, mass, m1_mins, m2_mins, empty1, empty2)

    def exact_k(phi):
        if phi <= 0.0:
            M = 0.0
        elif phi >= _HALF_PI - 1e-15:
            M = math.inf
        else:
            M = chart * math.tan(phi)
        return split_at_mass(M)[0]

    K_comp = tuple(exact_k(phi) for phi in phi_grid)
    ev = Evidence(phi_grid, K_comp, float(n1 + n2), (), exact_k, scale=chart)
    ev._composite_parts = (e1, e2)
    ev._split_at_mass = split_at_mass
    if empty1 or empty2:
        # The running minimum falls to a plateau. Store the ends of that
        # plateau, avoiding a fresh local search at every grid node on it.
        start = 0. if empty1 and empty2 else min((e2 if empty1 else e1).extrema()[4])
        plateau = (start,) if math.isinf(start) else (start, math.inf)
        ev._extrema_cache = (max(start, chart), K_comp[-1], K_comp[0],
                             len(plateau) > 1, plateau)
    return ev


def common_force_evidence(first, second, *, grid=361):
    """Layer-1 exact two-body common-force (L14: 1/M = 1/m1 + 1/m2): exact L4 swap dual."""
    e1 = _extract_evidence(first, grid=grid)
    e2 = _extract_evidence(second, grid=grid)
    comp_sw = lump_evidence(e1.swapped(), e2.swapped(), grid=grid)
    ev = comp_sw.swapped()
    ev._composite_parts = None  # Use explicit L4 dual path via `common_force`
    ev._common_force_parts = (e1, e2)
    ev._common_force_dual = comp_sw
    return ev


def _force_dual(evidence):
    """Return the total-mass evidence in reciprocal units, including for older states."""
    dual = getattr(evidence, "_common_force_dual", None)
    if dual is None:
        left, right = evidence._common_force_parts
        dual = lump_evidence(left.swapped(), right.swapped(), grid=len(evidence.phi_grid))
        evidence._common_force_dual = dual
    return dual


def _draw_two_body_noise(n1, n2, draws, seed):
    """Reuse the original interleaved Gaussian draw stream at every candidate mass."""
    rng = random.Random(seed)

    def draw(n):
        z = rng.gauss(0.0, 1.0)
        w = math.fsum(rng.gauss(0.0, 1.0) ** 2 for _ in range(n - 1))
        return z, w

    return tuple((draw(n1), draw(n2)) for _ in range(draws))


_two_body_noise = lru_cache(maxsize=8)(_draw_two_body_noise)


def _common_body_null(z, w, sn, cs, theta_arc, tau):
    """Transform a standard normal and residual energy into the drawn body's curve."""
    SS = z * z + w
    ST = z * math.sqrt(max(0.0, tau))
    A = cs * cs * SS + 2.0 * cs * sn * ST + sn * sn * tau
    B = sn * sn * SS - 2.0 * sn * cs * ST + cs * cs * tau
    C = -cs * sn * SS + (cs * cs - sn * sn) * ST + sn * cs * tau
    # Minimum of A*cos^2(t) + B*sin^2(t) - 2*C*sin(t)*cos(t) over t in [0, theta_arc]
    # = 0.5*(A + B) + min_{u in [0, 2*theta_arc]} (0.5*(A - B)*cos(u) - C*sin(u))
    P = 0.5 * (A - B)
    Q = -C
    u_hi = 2.0 * theta_arc
    best = min(P, P * math.cos(u_hi) + Q * math.sin(u_hi))
    u_min = math.atan2(-Q, -P)
    for k_shift in (-1, 0, 1, 2):
        cand = u_min + 2.0 * math.pi * k_shift
        if 0.0 <= cand <= u_hi:
            val = P * math.cos(cand) + Q * math.sin(cand)
            if val < best:
                best = val
    k_min = max(0.0, 0.5 * (A + B) + best)
    return A, B, C, k_min


def _two_body_lump_p(e1, e2, M, k1_min, k2_min, g1, g2, *, draws=299, seed=2026120299,
                     split_at_mass=None):
    """Two-body conditional LR p-value for total mass `M = m1 + m2` (T74 (6) plug-in optimal split).

    At candidate total `M`, finds the optimal split `(m1*, M - m1*)` achieving `(K1 □ K2)(M)`.
    Draws independent Gaussian conditional nulls for each body given `T_1(m1*)` and `T_2(m2*)`,
    and compares `(K1_draw □ K2_draw)(M) - k1_draw_min - k2_draw_min` against the observed rise
    `(K1 □ K2)(M) - k1_min - k2_min`.
    """
    if split_at_mass is None:
        k_M, m1s = _inf_conv_mass_with_split(e1, e2, M, e1.extrema()[4], e2.extrema()[4], False, False)
    else:
        k_M, m1s = split_at_mass(M)
    obs = max(0.0, k_M - (k1_min + k2_min))
    if obs <= 1e-13 * max(1.0, k_M):
        return 1.0

    # At M = 0 or M = inf, the split is fixed at an endpoint and the two bodies decouple cleanly
    if M <= 0.0:
        # Both m1 = 0 and m2 = 0
        m1s, m2s = 0.0, 0.0
    elif math.isinf(M):
        # Either m1 = inf or m2 = inf: take the better of the two single-body endpoint p-values
        p1_inf = _single_body_p_at_phi(e1, _HALF_PI, k1_min, g1)
        p2_inf = _single_body_p_at_phi(e2, _HALF_PI, k2_min, g2)
        return max(p1_inf, p2_inf)
    else:
        m2s = M - m1s

    # Fast exact check when both parts are common-geometry
    if g1["is_common"] and g2["is_common"]:
        phi1 = e1.angle_of(m1s)
        phi2 = e2.angle_of(m2s)
        th1 = _theta_of_phi(phi1, g1["r_f"], g1["theta_arc"])
        th2 = _theta_of_phi(phi2, g2["r_f"], g2["theta_arc"])
        tau1 = max(0.0, g1["e_tot"] - e1.eval_k(phi1))
        tau2 = max(0.0, g2["e_tot"] - e2.eval_k(phi2))
        n1, n2 = g1["n"], g2["n"]
        s1, s2 = e1.scale, e2.scale
        rf1, arc1 = g1["r_f"], g1["theta_arc"]
        rf2, arc2 = g2["r_f"], g2["theta_arc"]

        # Exact asymptotic chi2_1 check when both signals are strong and >10 sigma from both endpoints
        k1_0 = e1.eval_k(0.0) - k1_min
        k1_inf = e1.eval_k(_HALF_PI) - k1_min
        k2_0 = e2.eval_k(0.0) - k2_min
        k2_inf = e2.eval_k(_HALF_PI) - k2_min
        if (tau1 > 1e4 and tau2 > 1e4
                and k1_0 > 100.0 and k1_inf > 100.0
                and k2_0 > 100.0 and k2_inf > 100.0):
            return chi2_sf(obs, 1)

        tol = 1e-9 * max(1.0, obs)
        invphi = 0.5 * (math.sqrt(5.0) - 1.0)
        ge = 0
        # Work in dimensionless split variable u = m1 / M in [0, 1] for exact L3 unit invariance
        ratio1 = M / s1
        ratio2 = M / s2

        noise = (_draw_two_body_noise(n1, n2, draws, seed) if seed is None else
                 _two_body_noise(n1, n2, draws, bytes(seed) if isinstance(seed, bytearray) else seed))
        sn1, cs1, sn2, cs2 = math.sin(th1), math.cos(th1), math.sin(th2), math.cos(th2)
        first = [_common_body_null(z, w, sn1, cs1, arc1, tau1) for (z, w), _ in noise]
        second = [_common_body_null(z, w, sn2, cs2, arc2, tau2) for _, (z, w) in noise]
        u_cands = [j / 24.0 for j in range(25)]
        if M > 0.0 and 0.0 < m1s / M < 1.0:
            u_cands.append(m1s / M)
            u_cands.sort()

        if M > 0.0 and draws >= 32 and math.isfinite(ratio1) and math.isfinite(ratio2):
            try:
                import numpy as np
            except ImportError:
                pass
            else:
                from met._ours37e_lump import count_exceedances
                ge = count_exceedances(np, first, second, ratio1, ratio2, rf1, rf2,
                                       arc1, arc2, u_cands, obs - tol)
                return (1.0 + ge) / (draws + 1.0)

        @lru_cache(maxsize=1024)
        def axes(u):
            theta1 = _theta_of_phi(math.atan(u * ratio1), rf1, arc1)
            theta2 = _theta_of_phi(math.atan((1.0 - u) * ratio2), rf2, arc2)
            return math.sin(theta1), math.cos(theta1), math.sin(theta2), math.cos(theta2)

        for (A1, B1, C1, d1_min), (A2, B2, C2, d2_min) in zip(first, second):
            if M <= 0.0:
                dk_M = A1 + A2
            else:
                def f_u(u):
                    sn1, cs1, sn2, cs2 = axes(u)
                    v1 = max(0.0, A1 * cs1 * cs1 + B1 * sn1 * sn1 - 2.0 * C1 * sn1 * cs1)
                    v2 = max(0.0, A2 * cs2 * cs2 + B2 * sn2 * sn2 - 2.0 * C2 * sn2 * cs2)
                    return v1 + v2

                # Coarse 24-pt scan + candidate best points + golden section
                best_i = 0
                best_v = math.inf
                for i, uc in enumerate(u_cands):
                    val = f_u(uc)
                    if val < best_v:
                        best_v = val
                        best_i = i
                lo = u_cands[max(0, best_i - 1)]
                hi = u_cands[min(len(u_cands) - 1, best_i + 1)]
                c_pt = hi - invphi * (hi - lo)
                d_pt = lo + invphi * (hi - lo)
                fc, fd = f_u(c_pt), f_u(d_pt)
                for _ in range(16):
                    if fc < fd:
                        hi, d_pt, fd = d_pt, c_pt, fc
                        c_pt = hi - invphi * (hi - lo)
                        fc = f_u(c_pt)
                    else:
                        lo, c_pt, fc = c_pt, d_pt, fd
                        d_pt = lo + invphi * (hi - lo)
                        fd = f_u(d_pt)
                dk_M = min(best_v, fc, fd, f_u(0.5 * (lo + hi)))
            if (dk_M - (d1_min + d2_min)) >= obs - tol:
                ge += 1
        return (1.0 + ge) / (draws + 1.0)

    # Fallback if either body has heterogeneous mixed covariances: conservative chi2_1 / min-part bound
    p1 = _single_body_p_at_phi(e1, e1.angle_of(m1s), k1_min, g1)
    p2 = _single_body_p_at_phi(e2, e2.angle_of(m2s), k2_min, g2)
    return max(chi2_sf(obs, 1), min(p1, p2))


# =============================================================================
# Core p-value Evaluator & Adaptive Unit-Free Interval Extractor
# =============================================================================

def _along_energy(ev, phi, geom, k_val):
    if hasattr(ev, "along_energy"):
        return ev.along_energy(phi)
    return max(0.0, geom["e_tot"] - k_val)


def _short_arc_distance(phi, r_f, theta_arc):
    """Distance to the nearer physical arc endpoint, for the reflection-symmetric null."""
    if phi <= 0.0 or phi >= _HALF_PI:
        return 0.0
    a, b = sorted((r_f * math.sin(phi), math.cos(phi)))
    return math.atan2(a * math.sin(theta_arc), b + a * math.cos(theta_arc))


def _single_body_p_at_phi(ev, phi, k_min, geom, *, draws=799, seed=2026120237, k_val=None, short_angle=None, mass=None):
    """Exact Gaussian CLR p-value at chart angle `phi in [0, pi/2]` for a single body."""
    n = geom["n"]
    if n <= 0:
        return 1.0
    if k_val is None:
        k_val = ev.eval_k(phi)
    if geom["is_common"]:
        if hasattr(ev, "rise_at_mass"):
            obs = (ev.rise_at_angle(phi, k_val, k_min) if mass is None
                   else ev.rise_at_mass(mass, k_val, k_min))
        else:
            obs = max(0.0, k_val - k_min)
        tau = _along_energy(ev, phi, geom, k_val)
        th0 = (_short_arc_distance(phi, geom["r_f"], geom["theta_arc"])
               if short_angle is None else short_angle)
        return exact_clr_p_arc(obs, tau, th0, geom["theta_arc"], n)
    return _heterogeneous_clr_p(ev, phi, k_min, geom=geom, draws=draws, seed=seed)


def _common_p_at_mass(ev, mass, least, geom):
    # An atan/sin/cos round trip can move a candidate by more than the entire
    # interval at very high signal. Evaluate its residual in physical mass.
    short = None
    if mass > ev.scale:
        # Above the chart midpoint, atan(mass/scale) can round to pi/2.
        short = _short_arc_distance(math.atan(ev.scale/mass), 1.0 / geom["r_f"], geom["theta_arc"])
    return _single_body_p_at_phi(ev, ev.angle_of(mass), least, geom,
                                 k_val=ev.k_at_mass(mass), short_angle=short, mass=mass)


def _narrow_mass_interval(ev, point, least, geom, alpha, evaluate):
    """Resolve a narrow interior fit directly on the binary64 mass grid.

    The common curve has at most one interior minimum. Once both physical
    endpoints and both sides of the fitted basin exceed the residual-energy
    bound, every surviving mass must lie within that basin.
    """
    if not 0 < point < math.inf or not hasattr(ev, "clr_geometry"):
        return None
    lo = point - 64 * math.ulp(point)
    hi = point + 64 * math.ulp(point)
    if lo <= 0 or not math.isfinite(hi):
        return None

    def outside(m):
        rise = ev.rise_at_mass(m, ev.k_at_mass(m), least)
        return chi2_tail(rise, geom["n"]) <= alpha

    if not all(outside(m) for m in (lo, hi, 0.0, math.inf)):
        return None
    # All representable masses in this small bracket can be tested directly.
    runs, costs = [], []
    first = None
    previous = lo
    m = lo
    while m <= hi:
        cost = ev.k_at_mass(m)
        costs.append((cost, m))
        if evaluate(m) > alpha:
            if first is None:
                first = m
        elif first is not None:
            runs.append((first, previous))
            first = None
        previous, m = m, math.nextafter(m, math.inf)
    if runs:
        return runs, any(lo == hi for lo, hi in runs)
    # With no representable hit, enclose the continuous set using the upper
    # bound. If the bound also excludes every float, the minimum must lie
    # beside the least-cost sample on the locally unimodal curve.
    allowed = [m for cost, m in costs if chi2_tail(ev.rise_at_mass(m, cost, least), geom["n"]) > alpha]
    if not allowed:
        allowed = [min(costs)[1]]
    return [(math.nextafter(allowed[0], 0.), math.nextafter(allowed[-1], math.inf))], True


def _curv_at_phi(ev, phi):
    """Estimate local curvature `C(phi) = K''(phi)/2` around a local minimum for adaptive bracketing."""
    if hasattr(ev, "curvature"):
        return max(1e-30, ev.curvature(phi))
    if ev._exact_terms:
        p_s, q_c = math.sin(phi), math.cos(phi)
        c_sum = 0.0
        for pre, sw in ev._exact_terms:
            _, _, ci = pre.eval_phi_pq(q_c, p_s) if sw else pre.eval_phi_pq(p_s, q_c)
            c_sum += ci
        return max(1e-30, c_sum)
    eps = min(1e-4, max(1e-8, 0.05 * max(phi, 1e-6)))
    lo = max(0.0, phi - eps)
    hi = min(_HALF_PI, phi + eps)
    h = hi - lo
    if h <= 1e-14:
        return 1.0
    k0 = ev.eval_k(phi)
    kl = ev.eval_k(lo)
    kr = ev.eval_k(hi)
    return max(1e-30, 0.5 * (kl + kr - 2.0 * k0) / (0.25 * h * h))


def _bisect_kept_edge(is_kept, lo, hi, lo_kept, *, rel_tol=1e-13):
    """Bisect a kept/rejected transition on `[lo, hi]` to relative tolerance `rel_tol`."""
    for _ in range(90):
        mid = 0.5 * (lo + hi)
        if not (lo < mid < hi):
            break
        if hi - lo <= rel_tol * max(1e-300, hi):
            break
        if is_kept(mid) == lo_kept:
            lo = mid
        else:
            hi = mid
    return lo if lo_kept else hi


def _kept_angle_intervals_half(ev, is_kept, alpha, *, scan_points=91, rel_tol=1e-13):
    """Extract kept angle intervals on `[0, pi/4]` (masses `<= scale`) using adaptive refinement
    around every local minimum and local maximum of `K` on `[0, pi/4]`."""
    # Coarse grid on [0, pi/4]
    phi_set = {_QUARTER_PI * i / (scan_points - 1) for i in range(scan_points)}
    # Log-spaced anchor points near 0 so ultra-small masses in noise units are always seen
    for dec in range(1, 14):
        ang = math.atan(10.0 ** (-dec))
        if 0.0 < ang < _QUARTER_PI:
            phi_set.add(ang)

    q_chi = chi2_1_ppf(1.0 - alpha)
    coarse_step = _QUARTER_PI / (scan_points - 1)

    # Adaptive geometric ladder around every local minimum on [0, pi/4]
    min_phis = [ph for ph in ev._local_minima_phis() if ph <= _QUARTER_PI + 1e-9]
    for phi_star in min_phis:
        ph = min(_QUARTER_PI, max(0.0, phi_star))
        phi_set.add(ph)
        curv = _curv_at_phi(ev, ph)
        delta0 = math.sqrt(q_chi / curv)
        for mult in (0.1, 0.25, 0.5, 0.9, 1.0, 1.1, 1.5, 2.0, 4.0, 8.0, 16.0, 32.0):
            step = mult * delta0
            if step > _QUARTER_PI:
                break
            if ph - step > 0.0:
                phi_set.add(ph - step)
            if ph + step < _QUARTER_PI:
                phi_set.add(ph + step)

    # Also include local maxima of K on [0, pi/4] so narrow rejected notches cannot be stepped over
    n_g = len(ev.phi_grid)
    for i in range(1, n_g - 1):
        if ev.phi_grid[i] > _QUARTER_PI + coarse_step:
            break
        if ev.K[i] >= ev.K[i - 1] and ev.K[i] >= ev.K[i + 1]:
            phi_max, _ = ev._polish_extremum(ev.phi_grid[i - 1], ev.phi_grid[i + 1], find_min=False)
            if 0.0 <= phi_max <= _QUARTER_PI:
                phi_set.add(phi_max)

    phis = sorted(phi_set)
    kept = [is_kept(ph) for ph in phis]

    raw = []
    n = len(phis)
    i = 0
    while i < n:
        if not kept[i]:
            i += 1
            continue
        start = i
        while i + 1 < n and kept[i + 1]:
            i += 1
        end = i
        lo_phi = phis[start] if start == 0 else _bisect_kept_edge(
            is_kept, phis[start - 1], phis[start], False, rel_tol=rel_tol
        )
        hi_phi = phis[end] if end == n - 1 else _bisect_kept_edge(
            is_kept, phis[end], phis[end + 1], True, rel_tol=rel_tol
        )
        raw.append((lo_phi, hi_phi))
        i += 1

    merged = []
    for lo_phi, hi_phi in raw:
        if merged and lo_phi <= merged[-1][1] + 1e-12 * max(1.0, hi_phi):
            merged[-1] = (merged[-1][0], max(merged[-1][1], hi_phi))
        else:
            merged.append((lo_phi, hi_phi))
    return merged


# =============================================================================
# Public Layer-2 Reporting API
# =============================================================================

def prepare_p_value(readings, *, scale=None, grid=361, draws=799, seed=2026120237):
    """Prepare a candidate-mass evaluator without the cost of finding interval edges.

    Reuse the returned function for an entire mass sweep on the same evidence.
    The mixed-instrument calculation reuses the conditional-refit geometry.
    """
    if isinstance(readings, Evidence):
        ev = accelerate_evidence(readings)
    else:
        ev = prepare_evidence(readings, scale=scale, grid=grid, point_only=True)
    dual_parts = getattr(ev, "_common_force_parts", None)
    if dual_parts is not None:
        total = _force_dual(ev)
        evaluate = prepare_p_value(total, draws=draws, seed=seed)
        return lambda mass: evaluate(_invert_mass(float(mass)))
    geom = _analyze_common_geometry(ev)
    if geom.get("is_composite"):
        left, right = geom["parts"]
        gl, gr = _analyze_common_geometry(left), _analyze_common_geometry(right)
        if gl["n"] == 0 or gr["n"] == 0:
            return lambda mass: 1.0
        kl, kr = left.extrema()[1], right.extrema()[1]
        split = getattr(ev, "_split_at_mass", None)
        return lambda mass: _two_body_lump_p(left, right, float(mass), kl, kr, gl, gr,
                                             draws=min(draws, 299), seed=seed, split_at_mass=split)
    least = ev.extrema(scale=scale)[1]
    if hasattr(ev, "clr_geometry"):
        return lambda mass: _common_p_at_mass(ev, float(mass), least, geom)
    mirror = None

    def evaluate(mass):
        nonlocal mirror
        mass = float(mass)
        if mass <= ev.scale:
            return _single_body_p_at_phi(ev, ev.angle_of(mass), least, geom, draws=draws, seed=seed)
        if mirror is None:
            swapped = ev.swapped()
            mirror = swapped, swapped.extrema()[1], _analyze_common_geometry(swapped)
        swapped, least_swapped, geometry = mirror
        return _single_body_p_at_phi(swapped, math.atan(ev.scale / mass), least_swapped, geometry,
                                     draws=draws, seed=seed)

    return evaluate


def p_value(readings, mass, *, scale=None, grid=361, draws=799, seed=2026120237):
    """Conditional p-value at one mass; use prepare_p_value for repeated queries."""
    return prepare_p_value(readings, scale=scale, grid=grid, draws=draws, seed=seed)(mass)


def quote(evidence, *, level=0.95, scale=None, draws=799, seed=2026120237):
    """Invert the one-body conditional test or the fitted-split test for a composite curve."""
    evidence = accelerate_evidence(evidence)
    if getattr(evidence, "_common_force_parts", None) is not None:
        dual = quote(_force_dual(evidence), level=level, draws=draws, seed=seed)
        return _reciprocal_report(evidence, dual)
    alpha = 1.0 - float(level)
    point, k_min, k_max, is_conv, minimizers = evidence.extrema(scale=scale)
    geom = _analyze_common_geometry(evidence)
    n = geom["n"]
    is_flat = (evidence.flat_curve() if hasattr(evidence, "flat_curve")
               else (k_max - k_min) <= 1e-12 * max(1.0, k_max))

    if geom.get("is_composite"):
        e1, e2 = geom["parts"]
        g1 = _analyze_common_geometry(e1)
        g2 = _analyze_common_geometry(e2)
        if g1["n"] == 0 or g2["n"] == 0 or is_flat or alpha <= 0.0:
            intervals = [(0.0, math.inf)]
            p_fn = lambda m: 1.0
        else:
            k1_min = e1.extrema()[1]
            k2_min = e2.extrema()[1]
            c_draws = min(draws, 299)
            n_tot = g1["n"] + g2["n"]

            def p_fn(m):
                return _two_body_lump_p(e1, e2, float(m), k1_min, k2_min, g1, g2, draws=c_draws, seed=seed,
                                        split_at_mass=getattr(evidence, "_split_at_mass", None))

            def kept_direct_comp(ph):
                k_val = evidence.eval_k(ph)
                obs = max(0.0, k_val - (k1_min + k2_min))
                if obs <= 1e-13 * max(1.0, k_val):
                    return True
                # Exact mathematical upper bound: D_null <= K1_null + K2_null ~ chi2_{n1+n2}
                if chi2_tail(obs, n_tot) <= alpha:
                    return False
                return p_fn(evidence.mass_at(ph)) > alpha

            def kept_swapped_comp(psi):
                k_val = ev_sw.eval_k(psi)
                obs = max(0.0, k_val - (k1_min + k2_min))
                if obs <= 1e-13 * max(1.0, k_val):
                    return True
                if chi2_tail(obs, n_tot) <= alpha:
                    return False
                return p_fn(evidence._mass_above(psi)) > alpha

            ev_sw = evidence.swapped()
            lower_ang = _kept_angle_intervals_half(evidence, kept_direct_comp, alpha, scan_points=61, rel_tol=1e-9)
            upper_ang = _kept_angle_intervals_half(ev_sw, kept_swapped_comp, alpha, scan_points=61, rel_tol=1e-9)
            lower = [(evidence.mass_at(lo), evidence.mass_at(hi)) for lo, hi in lower_ang]
            upper = sorted((evidence._mass_above(hi), evidence._mass_above(lo)) for lo, hi in upper_ang)
            s = evidence.scale
            if lower and upper and lower[-1][1] >= s * (1.0 - 1e-9) and upper[0][0] <= s * (1.0 + 1e-9):
                lower[-1] = (lower[-1][0], upper[0][1])
                upper = upper[1:]
            intervals = lower + upper

        is_full_ray = len(intervals) == 1 and intervals[0][0] == 0.0 and math.isinf(intervals[0][1])
        return {
            "evidence": evidence,
            "state": evidence,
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
            "n": n,
            "m_eff": float(n),
            "df_res": max(0.0, float(n) - 1.0),
            "exact_geometry": bool(g1["is_common"] and g2["is_common"]),
            "p_at": p_fn,
        }

    # Single body
    unresolved_edges = False
    if n <= 0 or is_flat or alpha <= 0.0:
        intervals = [(0.0, math.inf)]
        p_fn = lambda m: 1.0
    else:
        ev_sw = evidence.swapped()
        geom_sw = _analyze_common_geometry(ev_sw)
        k_min_sw = ev_sw.extrema()[1]

        def p_direct(ph):
            return _single_body_p_at_phi(evidence, ph, k_min, geom, draws=draws, seed=seed)

        def p_swapped(psi):
            return _single_body_p_at_phi(ev_sw, psi, k_min_sw, geom_sw, draws=draws, seed=seed)

        def kept(ev, ph, least, geometry):
            k_val = ev.eval_k(ph)
            obs = (ev.rise_at_angle(ph, k_val, least) if hasattr(ev, "rise_at_angle")
                   else max(0.0, k_val - least))
            if obs == 0.0:
                return True
            # The LR rise cannot exceed the candidate residual energy.
            if chi2_tail(obs, n) <= alpha:
                return False
            if geometry["is_common"]:
                theta = _short_arc_distance(ph, geometry["r_f"], geometry["theta_arc"])
                tau = _along_energy(ev, ph, geometry, k_val)
                return clr_keeps_arc(obs, tau, theta, geometry["theta_arc"], n, alpha)
            return _heterogeneous_clr_p(ev, ph, least, geom=geometry, draws=draws, seed=seed) > alpha

        def kept_direct(ph):
            return kept(evidence, ph, k_min, geom)

        def kept_swapped(ph):
            return kept(ev_sw, ph, k_min_sw, geom_sw)

        def p_fn(m):
            m = float(m)
            if hasattr(evidence, "clr_geometry"):
                return _common_p_at_mass(evidence, m, k_min, geom)
            if m <= evidence.scale:
                return p_direct(evidence.angle_of(m))
            psi = 0.0 if math.isinf(m) else math.atan(evidence.scale / m)
            return p_swapped(psi)

        narrow = _narrow_mass_interval(evidence, point, k_min, geom, alpha, p_fn) if not is_conv else None
        if narrow is not None:
            intervals, unresolved_edges = narrow
        else:
            scan_pts = 91 if geom["is_common"] else 45
            rtol = 1e-13 if geom["is_common"] else 1e-6
            lower_ang = _kept_angle_intervals_half(evidence, kept_direct, alpha, scan_points=scan_pts, rel_tol=rtol)
            upper_ang = _kept_angle_intervals_half(ev_sw, kept_swapped, alpha, scan_points=scan_pts, rel_tol=rtol)

            lower = [(evidence.mass_at(lo), evidence.mass_at(hi)) for lo, hi in lower_ang]
            upper = sorted((evidence._mass_above(hi), evidence._mass_above(lo)) for lo, hi in upper_ang)
            s = evidence.scale
            if lower and upper and lower[-1][1] >= s * (1.0 - 1e-9) and upper[0][0] <= s * (1.0 + 1e-9):
                lower[-1] = (lower[-1][0], upper[0][1])
                upper = upper[1:]
            intervals = lower + upper

    is_full_ray = len(intervals) == 1 and intervals[0][0] == 0.0 and math.isinf(intervals[0][1])
    return {
        "evidence": evidence,
        "state": evidence,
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
        "n": n,
        "m_eff": float(n),
        "df_res": max(0.0, float(n) - 1.0),
        "unresolved_float_edges": unresolved_edges,
        "exact_geometry": bool(geom["is_common"]),
        "p_at": p_fn,
    }


def ours37e(readings, *, level=0.95, scale=None, grid=361, draws=799, seed=2026120237):
    """Evaluate the `ours37e` probe (Layer-1 curve + exact Gaussian CLR cut) on readings or `Evidence`."""
    ev = accelerate_evidence(readings) if isinstance(readings, Evidence) else prepare_evidence(
        readings, grid=grid, scale=scale
    )
    return quote(ev, level=level, scale=scale, draws=draws, seed=seed)


def lump(first, second, *, level=0.95, grid=361, draws=299, seed=2026120299):
    """Two bodies moved together (L5: M = m1 + m2): Layer-1 `lump_evidence` + joint CLR cut."""
    e1 = _extract_evidence(first, grid=grid)
    e2 = _extract_evidence(second, grid=grid)
    comp = lump_evidence(e1, e2, grid=grid)
    return quote(comp, level=level, draws=draws, seed=seed)


def common_force(first, second, *, level=0.95, grid=361, draws=299, seed=2026120299):
    """Two bodies under one force (L14: 1/M = 1/m1 + 1/m2): exact L4 swap dual of `lump`."""
    ev = common_force_evidence(first, second, grid=grid)
    return quote(ev, level=level, draws=draws, seed=seed)


def _reciprocal_report(ev, dual):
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
        "m_eff": dual["m_eff"],
        "df_res": dual["df_res"],
        "exact_geometry": dual["exact_geometry"],
        "p_at": lambda m, pf=dual["p_at"]: pf(_invert_mass(float(m))),
    }


def lump_known(body, m_known, *, level=0.95, grid=361, draws=799, seed=2026120237):
    """Lump a measured body with a known positive mass `m_known` (L5: M = m + m_known)."""
    if m_known < 0.0 or not math.isfinite(m_known):
        raise ValueError("m_known must be finite and >= 0")
    res = ours37e(body, level=level, grid=grid, draws=draws, seed=seed)
    shifted = [(lo + m_known, hi + m_known) for lo, hi in res["intervals"]]
    return {
        "point": res["point"] + m_known,
        "point_is_convention": res["point_is_convention"],
        "minimizers": tuple(m + m_known for m in res["minimizers"]),
        "intervals": shifted,
        "shape": classify_shape(shifted),
        "is_full_ray": False,
        "is_empty": len(shifted) == 0,
        "level": float(level),
    }


def common_force_known(body, m_known, *, level=0.95, grid=361, draws=799, seed=2026120237):
    """Common-force composition with a known positive mass `m_known` (L14: 1/M = 1/m + 1/m_known)."""
    if m_known <= 0.0 or not math.isfinite(m_known):
        raise ValueError("m_known must be finite and > 0")
    ev = _extract_evidence(body, grid=grid)
    dual = lump_known(ev.swapped(), 1.0 / m_known, level=level, grid=grid, draws=draws, seed=seed)
    inv_intervals = [(_invert_mass(hi), _invert_mass(lo)) for lo, hi in reversed(dual["intervals"])]
    return {
        "point": _invert_mass(dual["point"]),
        "point_is_convention": dual["point_is_convention"],
        "minimizers": tuple(_invert_mass(m) for m in reversed(dual["minimizers"])),
        "intervals": inv_intervals,
        "shape": classify_shape(inv_intervals),
        "is_full_ray": False,
        "is_empty": len(inv_intervals) == 0,
        "level": float(level),
    }
