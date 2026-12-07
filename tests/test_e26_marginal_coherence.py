"""Executable pure-stdlib verification of E26 Part 1:
- Two-Body Noise-Dilution Paradox (unweighted profile LR collapses as n2 -> inf, T_mc stays 100% sharp)
- Theorem E26-1 (Marginal-Coherence Dichotomy & exact quadratures on E24 Limits #1 and #2)
- Theorem E26-2 (Signal-weighted marginal-coherent cut T_mc: deterministic marginal coherence,
  correlated rho=+0.8 orthogonal-split trap, L3/L4/L16/exchange symmetry, boundary-exactness,
  and strong-interior validity)
"""
import math
import random

from explore.e26_methods import (
    body_one_sided_rise,
    e24_limit1_mc_tail,
    e24_limit2_mc_tail,
    eigenvalue_screen_bound,
    one_body_lower_bound_p,
    push_weight,
    two_body_coherent_common_force,
    two_body_coherent_lump,
    two_body_coherent_p,
)
from met.ours34 import Reading, isotropic, scalar
from met.ours37e import _inf_conv_mass_with_split, prepare_evidence


# ---------------------------------------------------------------------------
# 1. Exact quadratures for T_mc on E24 Boundary Limits #1 and #2
# ---------------------------------------------------------------------------

def test_e24_limits_mc_quadratures():
    # Limit #1 (L1 << L2): T_mc rejects ALL {X > 1.9600} U {Y > 1.9600} (prob 0.049375)
    # plus diagonal corner X^2 + Y^2 >= q1 ~ 6.0434 (X = Y >= 1.7383 SE) at exact size 0.05!
    lo, hi = 4.0, 7.6
    for _ in range(45):
        mid = 0.5 * (lo + hi)
        if e24_limit1_mc_tail(mid, alpha=0.05) > 0.05:
            lo = mid
        else:
            hi = mid
    q1 = 0.5 * (lo + hi)
    assert abs(q1 - 6.0434) < 0.005
    assert math.sqrt(0.5 * q1) < 1.75  # sharper than L_inf square 1.9545 SE on diagonal!

    # Limit #2 (L1 == L2, a = 0): T_mc exact cutoff q2 ~ 3.8484 vs unweighted q(0) = 3.8466
    # (diff < +0.002 -> ZERO inflation!)
    lo, hi = 3.84, 3.88
    for _ in range(45):
        mid = 0.5 * (lo + hi)
        if e24_limit2_mc_tail(mid, alpha=0.05) > 0.05:
            lo = mid
        else:
            hi = mid
    q2 = 0.5 * (lo + hi)
    assert 3.846 < q2 < 3.852


# ---------------------------------------------------------------------------
# 2. Two-Body Noise-Dilution Paradox & Deterministic Marginal Coherence
# ---------------------------------------------------------------------------

def test_noise_dilution_paradox_and_marginal_coherence():
    # Body 1: m1 = 5.0 +/- 0.51 -> rejects M = 4.0 alone (1-body D1(4.0) = 5.88, 1s p < 0.015!)
    e1 = prepare_evidence([isotropic((50.0, 0.0, 0.0), (10.0, 0.0, 0.0), 1.0, 1.0)])
    assert one_body_lower_bound_p(e1, 4.0) < 0.02

    # Body 2: pure-noise block with n2 = 300 (100 3D readings at push = 0)!
    rng = random.Random(202612071)
    unw_rej = 0
    mc_rej = 0
    trials = 15
    for t in range(trials):
        noise_readings = [
            isotropic(
                (rng.gauss(0, 1), rng.gauss(0, 1), rng.gauss(0, 1)),
                (rng.gauss(0, 1), rng.gauss(0, 1), rng.gauss(0, 1)),
                1.0, 1.0,
            )
            for _ in range(100)
        ]
        e2 = prepare_evidence(noise_readings)
        p_unw = two_body_coherent_p(e1, e2, 4.0, mode="unweighted", draws=100, seed=500 + t)
        p_mc = two_body_coherent_p(e1, e2, 4.0, mode="mc", draws=100, seed=500 + t)
        if p_unw <= 0.05:
            unw_rej += 1
        if p_mc <= 0.05:
            mc_rej += 1

    # Unweighted profile LR collapses under 100 pure-noise 3D readings (mostly keeps M = 4.0!),
    # while T_mc rejects M = 4.0 on 100% of trials!
    assert unw_rej <= 5
    assert mc_rej == trials


# ---------------------------------------------------------------------------
# 3. Correlated rho = +0.8 orthogonal-split trap: T_mc preserves 1.96 SE!
# ---------------------------------------------------------------------------

def test_T_mc_kills_correlated_rho_orthogonal_split_trap():
    rho = 0.8
    m1 = 0.25
    s_orth = (rho * m1 - 1.0) / (m1 - rho)
    cov1 = [[0.0] * 6 for _ in range(6)]
    for i in range(3):
        cov1[i][i] = 1.0
        cov1[i + 3][i + 3] = 1.0
        cov1[i][i + 3] = rho
        cov1[i + 3][i] = rho

    a1 = 200.0
    e1 = prepare_evidence([Reading((m1 * a1, 0.0, 0.0), (a1, 0.0, 0.0), cov1)])
    e2 = prepare_evidence([isotropic((500.0, 0.0, 0.0), (100.0, 0.0, 0.0), 1.0, 1.0)])

    M_true = m1 + 5.0
    k_base = e1.extrema()[1] + e2.extrema()[1]
    lo, hi = M_true, M_true + 0.5
    for _ in range(25):
        mid = 0.5 * (lo + hi)
        km, _ = _inf_conv_mass_with_split(e1, e2, mid, e1.extrema()[4], e2.extrema()[4], False, False)
        if km - k_base < 4.15:
            lo = mid
        else:
            hi = mid
    M_test = 0.5 * (lo + hi)

    p_mc = two_body_coherent_p(e1, e2, M_test, mode="mc", draws=200, seed=71, extra_splits=(s_orth,))
    assert p_mc < 0.06  # cleanly rejects near chi2_1 p ~ 0.042 (no orthogonal-split blowup!)

    # Also verify exact closed-form eigenvalue_screen_bound scaling: ~16.5 at strong signal, O(sqrt(n)) at rest
    assert 16.0 < eigenvalue_screen_bound(1e6, 3000) < 17.5
    assert 200.0 < eigenvalue_screen_bound(3000.0, 3000) < 600.0
    assert push_weight(3000.0, 3000) == 0.0
    assert push_weight(3500.0, 3000) == 1.0


# ---------------------------------------------------------------------------
# 4. Exact invariances (L3 units, L4 swap, L16 rotations, exchange symmetry)
#    and never-emptiness of two_body_coherent_lump / common_force
# ---------------------------------------------------------------------------

def test_T_mc_invariances_and_symmetry():
    r1 = [isotropic((50.0, 0.0, 0.0), (10.0, 0.0, 0.0), 1.0, 1.0)]
    r2 = [isotropic((30.0, 0.0, 0.0), (10.0, 0.0, 0.0), 1.0, 1.0)]

    rep = two_body_coherent_lump(r1, r2, mode="mc", draws=160, seed=101, cal_draws=400)
    assert not rep["is_empty"]
    assert abs(rep["point"] - 8.0) < 1e-6
    lo, hi = rep["intervals"][0]
    assert 6.5 < lo < 7.2 and 9.0 < hi < 9.8

    # Exact Body 1 <-> Body 2 exchange symmetry
    rep_ex = two_body_coherent_lump(r2, r1, mode="mc", draws=160, seed=101, cal_draws=400)
    lo_ex, hi_ex = rep_ex["intervals"][0]
    assert abs(lo_ex - lo) < 1e-4 and abs(hi_ex - hi) < 1e-4

    # Exact L3 unit invariance
    lam = 5.0
    r1_s = [isotropic((50.0 * lam, 0.0, 0.0), (10.0, 0.0, 0.0), lam, 1.0)]
    r2_s = [isotropic((30.0 * lam, 0.0, 0.0), (10.0, 0.0, 0.0), lam, 1.0)]
    rep_s = two_body_coherent_lump(r1_s, r2_s, mode="mc", draws=160, seed=101, cal_draws=400)
    lo_s, hi_s = rep_s["intervals"][0]
    assert abs(lo_s - lam * lo) / (lam * lo) < 1e-4
    assert abs(hi_s - lam * hi) / (lam * hi) < 1e-4

    # Exact L16 rotation invariance
    cr, sr = math.cos(0.9), math.sin(0.9)
    r1_rot = [isotropic((50.0 * cr, 50.0 * sr, 0.0), (10.0 * cr, 10.0 * sr, 0.0), 1.0, 1.0)]
    r2_rot = [isotropic((0.0, 30.0 * cr, 30.0 * sr), (0.0, 10.0 * cr, 10.0 * sr), 1.0, 1.0)]
    rep_rot = two_body_coherent_lump(r1_rot, r2_rot, mode="mc", draws=160, seed=101, cal_draws=400)
    lo_r, hi_r = rep_rot["intervals"][0]
    assert abs(lo_r - lo) < 1e-5 and abs(hi_r - hi) < 1e-5

    # Exact L4 swap duality via common_force (1/M = 1/5 + 1/3 -> M = 1.875)
    rep_cf = two_body_coherent_common_force(r1, r2, mode="mc", draws=160, seed=101, cal_draws=400)
    assert not rep_cf["is_empty"]
    assert abs(rep_cf["point"] - 1.875) < 1e-5
    cf_lo, cf_hi = rep_cf["intervals"][0]
    assert 1.4 < cf_lo < 1.875 < cf_hi < 2.3


# ---------------------------------------------------------------------------
# 5. Seeded MC coverage: boundary-exactness beside resting Body 2 & strong interior
# ---------------------------------------------------------------------------

def test_T_mc_boundary_exactness_and_validity():
    rng = random.Random(202612075)
    # Boundary m1 = M = 5.0, Body 2 at rest (n2 = 3): ~95% boundary-exact (target >= 0.92 with N=120)
    N = 120
    kept_bdy = 0
    for i in range(N):
        f1 = (50.0 + rng.gauss(0, 1), rng.gauss(0, 1), rng.gauss(0, 1))
        a1 = (10.0 + rng.gauss(0, 1), rng.gauss(0, 1), rng.gauss(0, 1))
        f2 = (rng.gauss(0, 1), rng.gauss(0, 1), rng.gauss(0, 1))
        a2 = (rng.gauss(0, 1), rng.gauss(0, 1), rng.gauss(0, 1))
        e1 = prepare_evidence([isotropic(f1, a1, 1.0, 1.0)])
        e2 = prepare_evidence([isotropic(f2, a2, 1.0, 1.0)])
        if two_body_coherent_p(e1, e2, 5.0, mode="mc", draws=80, seed=7000 + i,
                               cal_draws=300, short_circuit_alpha=0.05) > 0.05:
            kept_bdy += 1
    assert 0.90 <= kept_bdy / N <= 0.99

    # Strong interior m1 = 5, m2 = 3, M = 8: valid ~95%
    kept_int = 0
    for i in range(N):
        f1 = (50.0 + rng.gauss(0, 1), rng.gauss(0, 1), rng.gauss(0, 1))
        a1 = (10.0 + rng.gauss(0, 1), rng.gauss(0, 1), rng.gauss(0, 1))
        f2 = (30.0 + rng.gauss(0, 1), rng.gauss(0, 1), rng.gauss(0, 1))
        a2 = (10.0 + rng.gauss(0, 1), rng.gauss(0, 1), rng.gauss(0, 1))
        e1 = prepare_evidence([isotropic(f1, a1, 1.0, 1.0)])
        e2 = prepare_evidence([isotropic(f2, a2, 1.0, 1.0)])
        if two_body_coherent_p(e1, e2, 8.0, mode="mc", draws=80, seed=9000 + i,
                               cal_draws=300, short_circuit_alpha=0.05) > 0.05:
            kept_int += 1
    assert kept_int / N >= 0.91
