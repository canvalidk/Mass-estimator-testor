"""Reproducible computational-physics benchmark for positive-ray 3D CLR (`met/ours37e.py`).

Compares `ours37e` against the standard uncertainty methods used in physics and metrology:
  1. `TLS_Wald`     : Total-least-squares / Deming MLE with GUM first-order Fisher SE (`m_hat +/- 1.96 SE`,
                      intersected with (0, inf)). A first-order approximation at strong signal.
  2. `Profile_chi2` : Fixed profile likelihood-ratio cut `K(m) - k_min <= chi2_{1, 0.95} = 3.841`
                      (standard MINUIT / unconstrained profile-chi2 interval).
  3. `PDG_Birge`    : CODATA / PDG Birge-ratio inflation `K(m) - k_min <= 3.841 * max(1, k_min / (n - 1))`.
  4. `ours37c`      : `met/ours37.py` (Student/Birge allowance + floor switch).
  5. `ours37e`      : `met/ours37e.py` (ideal one-body rule in T89, evaluated numerically).

Five physical regimes (deterministic seed, use -S for the standard library path):
  Regime 1: Resting body (a = 0) through strong push in 3D (N = 1, 2, 10; coverage & mean arc kept).
  Regime 2: Single 3D reading misalignment sweep (0 deg -> 90 deg -> 180 deg).
  Regime 3: Correlated (F, a) noise (rho in {-0.8, -0.5, 0.0, +0.5, +0.8}; truncated arc arccos(-rho)).
  Regime 4: Heterogeneous mixed-instrument 3D covariances (conditional QLR fallback).
  Regime 5: Two-body composition (L5 lumping M = m1 + m2 and L14 common force 1/M = 1/m1 + 1/m2),
            a separate diagnostic outside the one-body theorem.

Usage:
    python -S tools/physics_benchmark.py            # full benchmark
    python -S tools/physics_benchmark.py --quick    # smoke run
"""
import argparse
import math
import random
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from met.ours34 import Reading, isotropic, scalar
from met.ours37 import Evidence, chi2_1_ppf, ours37 as ours37c_run
from met.ours37e import (
    common_force,
    exact_clr_p_arc,
    lump,
    lump_evidence,
    ours37e,
    prepare_evidence,
    prepare_p_value,
)
from met.ours37e_clr import clr_keeps_arc

ALPHA = 0.05
LEVEL = 1.0 - ALPHA
Z_95 = 1.959963984540054
CHI2_95 = chi2_1_ppf(LEVEL)
HALF_PI = 0.5 * math.pi


# =============================================================================
# Fast exact common-geometry helpers (unit-scaled whitened scatter A, B, C)
# =============================================================================

def _draw_correlated_3d(rng, N, m_true, push, rho=0.0, sf=1.0, sa=1.0, dirs=None):
    """Draw N 3D readings with F_true = m_true * a_true and correlated (F, a) covariance."""
    if dirs is None:
        dirs = []
        for _ in range(N):
            v = [rng.gauss(0.0, 1.0) for _ in range(3)]
            nrm = math.sqrt(sum(x * x for x in v)) or 1.0
            dirs.append(tuple(x / nrm for x in v))
    # Total whitened signal energy along L(m_true) equals push^2.
    # For one component with variance matrix [[sf^2, rho*sf*sa], [rho*sf*sa, sa^2]],
    # whitened energy of (m*a, a) is a^2 * (m^2/sf^2 - 2*rho*m/(sf*sa) + 1/sa^2) / (1 - rho^2).
    # Keep the standard isotropic convention (push^2 = sum |F_true/sf|^2 + |a_true/sa|^2 at rho=0)
    # generalized cleanly via exact whitened norm.
    r_f = m_true * sa / sf
    denom = (r_f * r_f - 2.0 * rho * r_f + 1.0) / (1.0 - rho * rho)
    # Along-line whitened energy for (m_true * a_vec, a_vec) is ||a_vec / sa||^2 * denom
    a_mag = (push / math.sqrt(N * denom)) * sa if push > 0.0 else 0.0
    sqrt_1mrho2 = math.sqrt(1.0 - rho * rho)

    A = B = C = 0.0
    readings = []
    for i in range(N):
        d = dirs[i]
        F_vec = []
        a_vec = []
        for j in range(3):
            z1 = rng.gauss(0.0, 1.0)
            z2 = rng.gauss(0.0, 1.0)
            ea = sa * z1
            ef = sf * (rho * z1 + sqrt_1mrho2 * z2)
            a_t = a_mag * d[j]
            f_t = m_true * a_t
            a_obs = a_t + ea
            f_obs = f_t + ef
            a_vec.append(a_obs)
            F_vec.append(f_obs)
            u = f_obs / sf
            v = a_obs / sa
            A += u * u
            B += u * v
            C += v * v
        readings.append((tuple(F_vec), tuple(a_vec)))
    return A, B, C, readings


def _common_k_and_extrema(A, B, C, rho):
    """Cost and extrema in the noise-unit chart.
    For pair (u, v) = (F/sf, a/sa) with Cov(u, v) = [[1, rho], [rho, 1]],
    u - t*v ~ N(0, 1 - 2*rho*t + t^2), so K(t) = sum (u_i - t*v_i)^2 / (1 - 2*rho*t + t^2)
    = (A - 2*B*t + C*t^2) / (1 - 2*rho*t + t^2).
    Total whitened energy e_tot = (A - 2*rho*B + C) / (1 - rho^2).
    """
    e_tot = (A - 2.0 * rho * B + C) / (1.0 - rho * rho)

    def k_of_t(t):
        if math.isinf(t):
            return C
        if t == 0.0:
            return A
        den = 1.0 - 2.0 * rho * t + t * t
        return max(0.0, (A - 2.0 * B * t + C * t * t) / den)

    # Stationary points of (A - 2Bt + Ct^2) / (1 - 2*rho*t + t^2):
    # (B - rho*C) t^2 + (C - A) t + (rho*A - B) = 0
    qa = B - rho * C
    qb = C - A
    qc = rho * A - B
    roots = []
    if abs(qa) <= 1e-15 * max(abs(qb), abs(qc), 1.0):
        if abs(qb) > 1e-15:
            roots.append(-qc / qb)
    else:
        disc = qb * qb - 4.0 * qa * qc
        if disc >= 0.0:
            sd = math.sqrt(disc)
            roots.append((-qb + sd) / (2.0 * qa))
            roots.append((-qb - sd) / (2.0 * qa))

    # Positive-domain minimum & maximum
    pos_cands = [(0.0, A), (math.inf, C)]
    for r in roots:
        if r > 0.0 and math.isfinite(r):
            pos_cands.append((r, k_of_t(r)))
    t_min_pos, k_min_pos = min(pos_cands, key=lambda x: x[1])
    k_max_pos = max(v for _, v in pos_cands)

    # Unconstrained global minimum on R (for TLS_Wald)
    all_cands = [(0.0, A), (math.inf, C)] + [(r, k_of_t(r)) for r in roots if math.isfinite(r)]
    t_uncon, k_uncon = min(all_cands, key=lambda x: x[1])
    return e_tot, k_of_t, t_min_pos, k_min_pos, k_max_pos, t_uncon, k_uncon


def _tls_wald_interval_t(A, B, C, rho, t_uncon):
    """Exact GUM / Deming Wald 95% interval [lo, hi] in dimensionless t = m * sa / sf."""
    if not math.isfinite(t_uncon):
        return None
    # K(t) = N(t) / D(t) with N'(t_u) D(t_u) - N(t_u) D'(t_u) = 0 => K''(t_u) = (N''(t_u) - K(t_u) D''(t_u)) / D(t_u)
    D = 1.0 - 2.0 * rho * t_uncon + t_uncon * t_uncon
    k_u = max(0.0, (A - 2.0 * B * t_uncon + C * t_uncon * t_uncon) / D)
    # N''(t) = 2C, D''(t) = 2 => K''(t_u) = 2 * (C - k_u) / D
    k_dd = 2.0 * (C - k_u) / D
    if k_dd <= 1e-15:
        return None
    se = math.sqrt(2.0 / k_dd)
    lo = t_uncon - Z_95 * se
    hi = t_uncon + Z_95 * se
    if hi <= 0.0:
        return None
    return (max(0.0, lo), hi)


def _theta_arc_and_pos(t, rho):
    """Map dimensionless t in [0, inf] to truncated arc angle theta in [0, arccos(-rho)]."""
    theta_arc = math.acos(max(-1.0 + 1e-15, min(1.0 - 1e-15, -rho)))
    if t <= 0.0:
        return 0.0, theta_arc
    if math.isinf(t):
        return theta_arc, theta_arc
    # Whitened subspace angle matches met/ours37e._theta_of_phi with r_f = 1, cos(arc) = -rho
    sin_arc = math.sqrt(max(0.0, 1.0 - rho * rho))
    theta = math.atan2(t * sin_arc, 1.0 - rho * t)
    return max(0.0, min(theta_arc, theta)), theta_arc


def _ours37c_cut_common(readings, rho, sf, sa, k_min, k_max):
    """Compute `met/ours37.py` (ours37c) sublevel cut once per series."""
    from met.ours34 import chi2_sf
    from met.ours37 import closed_form_u_b_w

    inv_det = 1.0 / (1.0 - rho * rho)
    m_eff = 0.0
    for F_vec, a_vec in readings:
        ei = 0.0
        for f, a in zip(F_vec, a_vec):
            u = f / sf
            v = a / sa
            ei += (u * u - 2.0 * rho * u * v + v * v) * inv_det
        if ei > 0.0:
            m_eff += 3.0 * (1.0 - chi2_sf(ei, 6))

    flat = (k_max - k_min) <= 1e-12 * max(1.0, k_max)
    if flat or m_eff - 1.0 <= 1e-9:
        return math.inf
    u_c, b_c, w_c = closed_form_u_b_w(m_eff, ALPHA)
    if not math.isfinite(u_c) or not math.isfinite(b_c) or w_c <= 0.0:
        return math.inf
    d_gauss = CHI2_95 / w_c
    d_sf = u_c * k_min + b_c * (k_min * k_min) / max(1e-30, k_max - k_min)
    cut = min(k_max, k_min + max(d_gauss, d_sf))
    if cut >= k_max - 1e-12 * max(1.0, k_max):
        return math.inf
    return cut


def _make_correlated_reading(F_vec, a_vec, sf, sa, rho):
    """Build a 3D `Reading` with covariance [[sf^2 I, rho*sf*sa I], [rho*sf*sa I, sa^2 I]]."""
    cov = [[0.0] * 6 for _ in range(6)]
    c_fa = rho * sf * sa
    for j in range(3):
        cov[j][j] = sf * sf
        cov[3 + j][3 + j] = sa * sa
        cov[j][3 + j] = c_fa
        cov[3 + j][j] = c_fa
    return Reading(F_vec, a_vec, cov)


# =============================================================================
# Regime 1: Resting body (a = 0) through strong push in 3D
# =============================================================================

def run_regime_1(nsim, arc_nsim, seed):
    print("=" * 92, flush=True)
    print("REGIME 1: 3D Body at Rest (a = 0) -> Strong Push  (m_true = 1.0, isotropic sigma = 1)")
    print(f"          {nsim} series/cell for coverage; {arc_nsim} series/cell for mean arc kept (phi in [0, pi/2]).")
    print("=" * 92, flush=True)
    rng = random.Random(seed)
    methods = ("TLS_Wald", "Profile_chi2", "PDG_Birge", "ours37c", "ours37e")
    pushes = (0.0, 0.5, 2.0, 5.0, 10.0, 30.0, 100.0)
    counts_N = (1, 2, 10)
    phi_grid = [HALF_PI * i / 60.0 for i in range(61)]
    t_grid = [math.inf if i == 60 else math.tan(phi_grid[i]) for i in range(61)]
    weights = [0.5 if i in (0, 60) else 1.0 for i in range(61)]
    w_sum = sum(weights)

    slack = 3.0 * math.sqrt(LEVEL * ALPHA / nsim)
    print(f"Target coverage: 0.9500  (3-sigma sampling band: +/- {slack:.4f})\n", flush=True)

    for N in counts_N:
        n = 3 * N
        print(f"--- N = {N} 3D reading(s) (n = {n} components) ---")
        print("  push   " + "".join(f"{m:>13}" for m in methods) + "   |  arc_kept(ours37e)  arc_kept(ours37c)", flush=True)
        for push in pushes:
            # Fix push directions once per cell (same protocol as tools/success_test.py)
            dirs = []
            for _ in range(N):
                v = [rng.gauss(0.0, 1.0) for _ in range(3)]
                nrm = math.sqrt(sum(x * x for x in v)) or 1.0
                dirs.append(tuple(x / nrm for x in v))

            kept = {m: 0 for m in methods}
            arc_e = 0.0
            arc_c = 0.0
            for s_idx in range(nsim):
                A, B, C, raw = _draw_correlated_3d(rng, N, 1.0, push, rho=0.0, dirs=dirs)
                e_tot, k_of_t, _, k_min, k_max, t_u, _ = _common_k_and_extrema(A, B, C, 0.0)
                k1 = k_of_t(1.0)
                rise = max(0.0, k1 - k_min)

                iv = _tls_wald_interval_t(A, B, C, 0.0, t_u)
                if iv is not None and iv[0] <= 1.0 <= iv[1]:
                    kept["TLS_Wald"] += 1
                if rise <= CHI2_95:
                    kept["Profile_chi2"] += 1
                birge2 = max(1.0, k_min / (n - 1)) if n > 1 else 1.0
                if rise <= CHI2_95 * birge2:
                    kept["PDG_Birge"] += 1
                cut_37c = _ours37c_cut_common(raw, 0.0, 1.0, 1.0, k_min, k_max)
                if k1 <= cut_37c:
                    kept["ours37c"] += 1
                tau = max(0.0, e_tot - k1)
                if rise == 0.0 or clr_keeps_arc(rise, tau, 0.25 * math.pi, HALF_PI, n, ALPHA):
                    kept["ours37e"] += 1

                if s_idx < arc_nsim:
                    ae = ac = 0.0
                    for phi, tv, w in zip(phi_grid, t_grid, weights):
                        kt = k_of_t(tv)
                        rt = max(0.0, kt - k_min)
                        if rt == 0.0 or clr_keeps_arc(rt, max(0.0, e_tot - kt), phi, HALF_PI, n, ALPHA):
                            ae += w
                        if kt <= cut_37c:
                            ac += w
                    arc_e += ae / w_sum
                    arc_c += ac / w_sum

            row = f"  {push:5g}  " + "".join(f"{kept[m] / nsim:13.4f}" for m in methods)
            row += f"   |  {arc_e / arc_nsim:17.4f}  {arc_c / arc_nsim:17.4f}"
            print(row, flush=True)
        print(flush=True)


# =============================================================================
# Regime 2: Single 3D reading misalignment sweep (0 deg -> 180 deg)
# =============================================================================

def _fmt_intervals(intervals):
    if not intervals:
        return "EMPTY"
    parts = []
    for lo, hi in intervals:
        s_lo = "0" if lo == 0.0 else f"{lo:.3f}"
        s_hi = "inf" if math.isinf(hi) else f"{hi:.3f}"
        parts.append(f"[{s_lo}, {s_hi}]")
    return " U ".join(parts)


def run_regime_2():
    print("=" * 92)
    print("REGIME 2: Single 3D Reading Misalignment Sweep  (|F| = |a| = 10, sigma_F = sigma_a = 1)")
    print("          Shows smooth widening 0 -> 90 deg and clean split past 90 deg rejecting hilltop m=1.")
    print("=" * 92)
    print(f"  {'angle':>5}  {'TLS_Wald (GUM)':>20}  {'Profile_chi2':>20}  {'PDG_Birge':>22}  {'ours37e (CLR)':>24}  {'p(m=1)':>9}")
    for deg in (0, 30, 45, 60, 70, 85, 90, 120, 150, 180):
        rad = math.radians(deg)
        # Exact cardinal vectors prevent sin(pi) roundoff from breaking ties.
        F = (0. if deg == 90 else 10.0 * math.cos(rad),
             0. if deg == 180 else 10.0 * math.sin(rad), 0.0)
        a = (10.0, 0.0, 0.0)
        r = isotropic(F, a, 1.0, 1.0)
        A = sum(x * x for x in F)
        B = sum(x * y for x, y in zip(F, a))
        C = sum(x * x for x in a)
        _, k_of_t, _, k_min, _, t_u, _ = _common_k_and_extrema(A, B, C, 0.0)

        # TLS_Wald
        iv_w = _tls_wald_interval_t(A, B, C, 0.0, t_u)
        s_w = _fmt_intervals([iv_w]) if iv_w is not None else "NONE"

        # Profile_chi2 & PDG_Birge by scanning fine angle grid
        def scan_cut(thr):
            phis = [HALF_PI * i / 1800.0 for i in range(1801)]
            keep = [k_of_t(math.inf if i == 1800 else math.tan(phis[i])) - k_min <= thr for i in range(1801)]
            ivs = []
            start = None
            for i, kp in enumerate(keep):
                if kp and start is None:
                    start = i
                elif not kp and start is not None:
                    lo = 0.0 if start == 0 else math.tan(phis[start])
                    hi = math.inf if i - 1 == 1800 else math.tan(phis[i - 1])
                    ivs.append((lo, hi))
                    start = None
            if start is not None:
                lo = 0.0 if start == 0 else math.tan(phis[start])
                ivs.append((lo, math.inf))
            return _fmt_intervals(ivs)

        s_p = scan_cut(CHI2_95)
        birge2 = max(1.0, k_min / 2.0)  # n = 3 -> df = 2
        s_b = scan_cut(CHI2_95 * birge2)
        res = ours37e([r])
        s_e = _fmt_intervals(res["intervals"])
        p1 = res["p_at"](1.0)
        # Quadrature targets absolute precision around the decision level.
        label = "<1e-12" if p1 < 1e-12 else f"{p1:.2e}"
        print(f"  {deg:4d}°  {s_w:>20}  {s_p:>20}  {s_b:>22}  {s_e:>24}  {label:>9}")
    print()


# =============================================================================
# Regime 3: Correlated (F, a) noise (truncated physical arc arccos(-rho))
# =============================================================================

def run_regime_3(nsim, seed):
    print("=" * 92)
    print("REGIME 3: Correlated (F, a) Noise  (N = 2 3D readings, m_true = 1.0, truncated arc arccos(-rho))")
    print(f"          {nsim} series/cell; deterministic 1D quadrature for the conditional tail.")
    print("=" * 92)
    rng = random.Random(seed)
    methods = ("TLS_Wald", "Profile_chi2", "PDG_Birge", "ours37e")
    rhos = (-0.8, -0.5, 0.0, 0.5, 0.8)
    pushes = (0.0, 2.0, 10.0)
    N = 2
    n = 6

    print("   rho    arc/pi   push   " + "".join(f"{m:>13}" for m in methods))
    for rho in rhos:
        th1, arc = _theta_arc_and_pos(1.0, rho)
        for push in pushes:
            dirs = []
            for _ in range(N):
                v = [rng.gauss(0.0, 1.0) for _ in range(3)]
                nrm = math.sqrt(sum(x * x for x in v)) or 1.0
                dirs.append(tuple(x / nrm for x in v))
            kept = {m: 0 for m in methods}
            for _ in range(nsim):
                A, B, C, _ = _draw_correlated_3d(rng, N, 1.0, push, rho=rho, dirs=dirs)
                e_tot, k_of_t, _, k_min, _, t_u, _ = _common_k_and_extrema(A, B, C, rho)
                k1 = k_of_t(1.0)
                rise = max(0.0, k1 - k_min)

                iv = _tls_wald_interval_t(A, B, C, rho, t_u)
                if iv is not None and iv[0] <= 1.0 <= iv[1]:
                    kept["TLS_Wald"] += 1
                if rise <= CHI2_95:
                    kept["Profile_chi2"] += 1
                if rise <= CHI2_95 * max(1.0, k_min / (n - 1)):
                    kept["PDG_Birge"] += 1
                if rise == 0.0 or clr_keeps_arc(rise, max(0.0, e_tot - k1), th1, arc, n, ALPHA):
                    kept["ours37e"] += 1

            print(f"  {rho:+4.1f}  {arc / math.pi:8.3f}  {push:5g}  " +
                  "".join(f"{kept[m] / nsim:13.4f}" for m in methods))
    print()


# =============================================================================
# Regime 4: Heterogeneous mixed-instrument 3D covariances
# =============================================================================

def run_regime_4(het_nsim, seed):
    print("=" * 92, flush=True)
    print("REGIME 4: Heterogeneous Mixed-Instrument 3D Covariances  (two sensors with opposite noise ratios)")
    print(f"          Sensor 1: (sf=0.5, sa=0.1, rho=0.3); Sensor 2: (sf=0.1, sa=0.5, rho=-0.4); {het_nsim} series/cell.")
    print("=" * 92, flush=True)
    rng = random.Random(seed)
    m_true = 1.0
    sensors = ((0.5, 0.1, 0.3), (0.1, 0.5, -0.4))
    pushes = (0.0, 2.0, 10.0)
    print(f"  {'push':>5}  {'Profile_chi2':>13}  {'PDG_Birge':>13}  {'ours37e (het CLR)':>18}", flush=True)
    for push in pushes:
        dirs = ((1.0, 0.0, 0.0), (0.0, 1.0, 0.0))
        kept_p = kept_b = kept_e = 0
        for idx in range(het_nsim):
            readings = []
            for (sf, sa, rho), d in zip(sensors, dirs):
                _, _, _, rpairs = _draw_correlated_3d(
                    rng, 1, m_true, push / math.sqrt(2.0), rho=rho, sf=sf, sa=sa, dirs=[d]
                )
                F_vec, a_vec = rpairs[0]
                readings.append(_make_correlated_reading(F_vec, a_vec, sf, sa, rho))
            ev = Evidence.from_readings(readings, grid=45, count_mode="exact")
            k_min = ev.extrema()[1]
            k_true = ev.k_at_mass(m_true)
            rise = max(0.0, k_true - k_min)
            if rise <= CHI2_95:
                kept_p += 1
            if rise <= CHI2_95 * max(1.0, k_min / 5.0):
                kept_b += 1
            # Single-candidate conditional QLR p-value at m_true
            from met.ours37e import _heterogeneous_clr_p
            if _heterogeneous_clr_p(ev, ev.angle_of(m_true), k_min, draws=99, seed=seed + 10000 * int(push * 10) + idx) > ALPHA:
                kept_e += 1
        print(f"  {push:5g}  {kept_p / het_nsim:13.4f}  {kept_b / het_nsim:13.4f}  {kept_e / het_nsim:18.4f}", flush=True)
    print(flush=True)


# =============================================================================
# Regime 5: Two-body composition (L5 lumping & L14 common force + E24 boundary)
# =============================================================================

def run_regime_5(two_body_nsim, seed):
    from met.ours37e import _analyze_common_geometry, _two_body_lump_p

    print("=" * 92, flush=True)
    print("REGIME 5: Two-Body Series/Parallel Composition (L5: M = m1 + m2, L14: 1/M = 1/m1 + 1/m2)")
    print("=" * 92, flush=True)

    # Part A: Strong-signal exactness & L4 duality check
    b1 = [scalar(5.0, 1.0, 0.1, 1e-6), scalar(5.0, 1.0, 0.1, 1e-6)]
    b2 = [scalar(3.0, 1.0, 0.2, 1e-6), scalar(3.0, 1.0, 0.2, 1e-6)]
    lp = lump(b1, b2)
    cf = common_force(b1, b2)
    exact_half = Z_95 * math.sqrt(0.1**2 / 2.0 + 0.2**2 / 2.0)
    lo, hi = lp["intervals"][0]
    print("  (A) Strong-signal Layer-1 infimal convolution (b1 = 5 +/- 0.1/sqrt(2), b2 = 3 +/- 0.2/sqrt(2)):")
    print(f"      Lump M = m1 + m2 : point = {lp['point']:.5f}, 95% set = [{lo:.5f}, {hi:.5f}]"
          f"  (half-width {(hi - lo) / 2:.5f} vs exact 1.96*SE = {exact_half:.5f})")
    c_lo, c_hi = cf["intervals"][0]
    m_cf = 1.0 / (1.0 / 5.0 + 1.0 / 3.0)
    print(f"      Common force 1/M : point = {cf['point']:.5f} (exact {m_cf:.5f}), 95% set = [{c_lo:.5f}, {c_hi:.5f}]", flush=True)

    # Part B: Weak-signal & E24 boundary two-body coverage comparison
    rng = random.Random(seed)
    alpha_box = 1.0 - math.sqrt(LEVEL)

    # B1: Body 1 at rest (a1 = 0, m1 = 1), Body 2 moderately pushed (push2 = 5, m2 = 1), N = 4 3D readings/body
    n_weak = two_body_nsim
    kept_prof_w = kept_fit_w = kept_sup_w = 0
    M_w = 2.0
    splits_w = [M_w * j / 24.0 for j in range(25)]
    dirs4 = [(1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0), (1.0 / math.sqrt(3.0),) * 3]
    for idx in range(n_weak):
        _, _, _, r1_raw = _draw_correlated_3d(rng, 4, 1.0, 0.0, dirs=dirs4)
        _, _, _, r2_raw = _draw_correlated_3d(rng, 4, 1.0, 5.0, dirs=dirs4)
        r1 = [isotropic(F, a, 1.0, 1.0) for F, a in r1_raw]
        r2 = [isotropic(F, a, 1.0, 1.0) for F, a in r2_raw]
        e1 = prepare_evidence(r1, point_only=True)
        e2 = prepare_evidence(r2, point_only=True)
        g1 = _analyze_common_geometry(e1)
        g2 = _analyze_common_geometry(e2)
        k1_min = e1.extrema()[1]
        k2_min = e2.extrema()[1]
        # Exact infimal convolution at M_w
        from met.ours37e import _inf_conv_mass_with_split
        k_M, _ = _inf_conv_mass_with_split(e1, e2, M_w, e1.extrema()[4], e2.extrema()[4], False, False)
        if max(0.0, k_M - (k1_min + k2_min)) <= CHI2_95:
            kept_prof_w += 1
        p_fit = _two_body_lump_p(e1, e2, M_w, k1_min, k2_min, g1, g2, draws=199, seed=seed + 5000 + idx)
        if p_fit > ALPHA:
            kept_fit_w += 1
        p1_fn = prepare_p_value(r1)
        p2_fn = prepare_p_value(r2)
        if any(p1_fn(s) > alpha_box and p2_fn(M_w - s) > alpha_box for s in splits_w):
            kept_sup_w += 1

    print(f"\n  (B) Two-body weak-signal coverage (3D, N=4/body; Body 1 at rest push=0, Body 2 push=5; {n_weak} series):")
    print(f"      Profile_chi2 on K1 □ K2         : {kept_prof_w / n_weak:.4f}  (under-covers because Body 1 is at rest)")
    print(f"      Fitted-split CLR (ours37e.lump) : {kept_fit_w / n_weak:.4f}")
    print(f"      Projected box (25 splits)       : {kept_sup_w / n_weak:.4f}  (finite grid includes this true split)", flush=True)

    # B2: E24 boundary witness in local limit (exact analytic/MC: D = X_+^2 + Y_+^2 vs D* = X*_+^2 + (Y* + min(Y,0))_+^2)
    n_lim = 20000
    from met.ours34 import _gauss_legendre_01, norm_cdf
    gl_x, gl_w = _gauss_legendre_01(24)

    def p_plug_limit(x, y):
        if y >= 0.0:
            c2 = (max(0.0, x) ** 2) + y * y
            if c2 <= 0.0:
                return 1.0
            c = math.sqrt(c2)
            return norm_cdf(-c) + 0.25 * math.exp(-0.5 * c2)
        if x <= 0.0:
            return 1.0
        c = x
        inv_s2pi = 1.0 / math.sqrt(2.0 * math.pi)
        p = norm_cdf(-y) * norm_cdf(-c) + norm_cdf(y - c)
        integ = 0.0
        for gx, gw in zip(gl_x, gl_w):
            b = c * gx
            rem = max(0.0, c * c - b * b)
            z = b - y
            integ += gw * norm_cdf(-math.sqrt(rem)) * math.exp(-0.5 * z * z)
        return p + c * inv_s2pi * integ

    kept_lim_prof = kept_lim_plug = kept_lim_oracle = 0
    for _ in range(n_lim):
        X = rng.gauss(0.0, 1.0)
        Y = rng.gauss(0.0, 1.0)
        d_obs = (max(0.0, X) ** 2) + (max(0.0, Y) ** 2)
        if d_obs <= CHI2_95:
            kept_lim_prof += 1
        p_or = 1.0 if d_obs <= 0.0 else norm_cdf(-math.sqrt(d_obs)) + 0.25 * math.exp(-0.5 * d_obs)
        if p_or > ALPHA:
            kept_lim_oracle += 1
        if p_plug_limit(X, Y) > ALPHA:
            kept_lim_plug += 1

    print(f"\n  (C) E24 two-body boundary-split limit (M = 1, m1 -> 0+, m2 -> 1; {n_lim} exact limiting draws):")
    print(f"      Oracle true-split CLR           : {kept_lim_oracle / n_lim:.4f}  (exact 0.9500)")
    print(f"      Fitted-split plug-in CLR        : {kept_lim_plug / n_lim:.4f}  (E24 limiting prediction 0.9414)")
    print(f"      Profile_chi2 (cut = 3.841)      : {kept_lim_prof / n_lim:.4f}  (under-covers at boundary; exact theory 0.9384)")
    print(flush=True)


def main():
    parser = argparse.ArgumentParser(description="Computational-physics benchmark for ours37e positive-ray 3D CLR.")
    parser.add_argument("--quick", action="store_true", help="Fast smoke run")
    parser.add_argument("--nsim", type=int, default=None, help="Series per cell for Regimes 1 & 3")
    parser.add_argument("--seed", type=int, default=20261203, help="Base RNG seed")
    parser.add_argument("--one-body", action="store_true", help="Only Regimes 1 to 4 (T89)")
    args = parser.parse_args()
    if args.nsim is not None and args.nsim < 1:
        parser.error("nsim must be positive")

    nsim = args.nsim if args.nsim is not None else (500 if args.quick else 2000)
    arc_nsim = min(nsim, 100 if args.quick else 250)
    het_nsim = 60 if args.quick else 200
    if args.one_body:
        het_nsim = min(nsim, het_nsim)
    two_nsim = 100 if args.quick else 400

    t0 = time.time()
    run_regime_1(nsim, arc_nsim, args.seed)
    run_regime_2()
    run_regime_3(nsim, args.seed + 101)
    run_regime_4(het_nsim, args.seed + 202)
    if not args.one_body:
        run_regime_5(two_nsim, args.seed + 303)
    print(f"Total benchmark runtime: {time.time() - t0:.1f} s  (seed = {args.seed})", flush=True)


if __name__ == "__main__":
    main()
