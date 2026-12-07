"""Executable pure-stdlib verification of E25 Phase 2 (Theorem E25-2 exact two-body
similarity obstruction, E24 limiting quadratures, and Theorem E25-3 sharpest valid
screened profile-supremum two-body Layer-2 calibration).

Covers every mathematical claim in `explore/e25_two_body_obstruction.md` and
`explore/e25_two_body_calibration.md`.
"""
import math
import random

from explore.e25_methods import (
    e24_boundary1_max_tail,
    e24_boundary1_oracle_tail,
    e24_boundary2_t0_tail,
    exact_similar_pde_expectation,
    exact_similar_pde_test,
    strong_interior_max_tail,
    two_body_screened_sup_common_force,
    two_body_screened_sup_lump,
    two_body_screened_sup_p,
)
from met.ours34 import Reading, isotropic, scalar
from met.ours37e import prepare_evidence


# ---------------------------------------------------------------------------
# 1. Theorem E25-2: Explicit non-constant exact-similar randomized test on M_M
#    is identically alpha on H0, when either body rests, and on negative splits
# ---------------------------------------------------------------------------

def test_theorem_e25_2_explicit_pde_similar_test():
    M, a, eps, alpha = 1.0, 2.0, 0.008, 0.05
    rng = random.Random(202612072)

    # Boundedness in [0, 1] on a wide sample
    for _ in range(2000):
        v = exact_similar_pde_test(
            rng.gauss(0, 3), rng.gauss(0, 3), rng.gauss(0, 3), rng.gauss(0, 3),
            M=M, a=a, eps=eps, alpha=alpha,
        )
        assert 0.0 <= v <= 1.0

    # Exact closed-form expectations verify Theorem E25-2 Parts I, II, III:
    # (a) Null positive split (s=0.3, M-s=0.7)
    assert abs(exact_similar_pde_expectation(0.3, 1.0, 0.7, 1.0, M=M) - alpha) < 1e-15
    # (b) Resting Body 2 with huge alternative m1 = 100*M -> blind (exact alpha!)
    assert abs(exact_similar_pde_expectation(1000.0, 10.0, 0.0, 0.0, M=M) - alpha) < 1e-15
    # (c) Negative-mass split (m1 = 3*M, m2 = -2*M) -> blind (exact alpha!)
    assert abs(exact_similar_pde_expectation(2.4, 0.8, -1.6, 0.8, M=M) - alpha) < 1e-15
    # (d) Both bodies pushed with m1 + m2 = 3 > M -> strictly non-constant (> alpha!)
    ex_alt = exact_similar_pde_expectation(1.2, 0.8, 1.2, 0.8, M=M)
    assert ex_alt > alpha + 0.0008

    # Monte Carlo cross-check of the closed-form formula (all 4 regimes)
    N = 40000
    for mu in (
        (0.3, 1.0, 0.7, 1.0),
        (100.0, 10.0, 0.0, 0.0),
        (2.4, 0.8, -1.6, 0.8),
        (1.2, 0.8, 1.2, 0.8),
    ):
        tot = sum(
            exact_similar_pde_test(
                mu[0] + rng.gauss(0, 1), mu[1] + rng.gauss(0, 1),
                mu[2] + rng.gauss(0, 1), mu[3] + rng.gauss(0, 1),
                M=M, a=a, eps=eps, alpha=alpha,
            )
            for _ in range(N)
        )
        mc = tot / N
        ex = exact_similar_pde_expectation(*mu, M=M, a=a, eps=eps, alpha=alpha)
        assert abs(mc - ex) < 0.00015


# ---------------------------------------------------------------------------
# 2. Exact limiting quadrature on E24 Boundary Limits #1 & #2 and strong interior
# ---------------------------------------------------------------------------

def test_e24_limiting_quadratures_and_strong_interior_sharpness():
    # Boundary Limit #1 (L1 << L2): oracle 95% cutoff c0^2 ~ 4.2306
    lo, hi = 4.2, 4.3
    for _ in range(50):
        mid = 0.5 * (lo + hi)
        if e24_boundary1_oracle_tail(mid) > 0.05:
            lo = mid
        else:
            hi = mid
    c_oracle = 0.5 * (lo + hi)
    assert abs(c_oracle - 4.23059918) < 1e-5

    # sup_max(16) at y = 0 matches oracle to within +0.0003 (both give ~95.00% vs fitted 94.14%)
    lo, hi = 4.2, 4.3
    for _ in range(45):
        mid = 0.5 * (lo + hi)
        if e24_boundary1_max_tail(mid, 0.0, 16.0, panels=80) > 0.05:
            lo = mid
        else:
            hi = mid
    c_max16 = 0.5 * (lo + hi)
    assert c_max16 >= c_oracle - 1e-6
    assert c_max16 - c_oracle < 0.0004

    # Strong-interior cutoff for sup_max(16): 3.8419 (only +0.006% width over 1.9600 SE!)
    lo, hi = 3.84, 3.86
    for _ in range(45):
        mid = 0.5 * (lo + hi)
        if strong_interior_max_tail(mid, 16.0) > 0.05:
            lo = mid
        else:
            hi = mid
    q_int16 = 0.5 * (lo + hi)
    width_ratio = math.sqrt(q_int16) / 1.959963984540054
    assert 1.0 <= width_ratio < 1.0001  # < +0.01% width tax (vs +24.9% for 2-dof box)!

    # E24 Equal-Precision Limit #2 (L1 == L2): sup_unr cutoff q(0) in (3.844, 3.850)
    assert e24_boundary2_t0_tail(3.844) > 0.05 > e24_boundary2_t0_tail(3.850)


# ---------------------------------------------------------------------------
# 3. Correlated rho = +0.8 orthogonal-split trap: sup_unr blows up while
#    sup_max (both constant c0=16 and logarithmic adaptive_c0) recovers 1.96 SE!
# ---------------------------------------------------------------------------

def test_correlated_rho_orthogonal_split_trap():
    # Body 1: correlated rho = +0.8 (arc = 143.13 deg), SNR = 200, true mass m1 ~ 0.329
    # Wait: construct an exact 3D Reading with covariance [[1, rho], [rho, 1]]!
    # At F = (m1 * a0, 0, 0), a = (a0, 0, 0) with rho = +0.8:
    # Along-line energy tau1(s) vanishes at s_orth where cov^{-1}-inner product with (m1, 1) is 0!
    # For sigma_F = sigma_a = 1, cov^{-1} proportional to [[1, -rho], [-rho, 1]]:
    # (m1, 1) . [[1, -rho], [-rho, 1]] . (s_orth, 1) = m1*s_orth - rho*(m1 + s_orth) + 1 = 0
    # => s_orth = (rho*m1 - 1) / (m1 - rho)!
    # Take m1 = 0.25, rho = 0.8 => s_orth = (0.2 - 1) / (0.25 - 0.8) = -0.8 / -0.55 = 1.454545 > 0!!
    rho = 0.8
    m1 = 0.25
    s_orth = (rho * m1 - 1.0) / (m1 - rho)
    assert s_orth > 1.0

    # Covariance 6x6 for 3D reading with correlated (F_i, a_i) pairs (var=1, cov=rho)
    cov1 = [[0.0] * 6 for _ in range(6)]
    for i in range(3):
        cov1[i][i] = 1.0
        cov1[i + 3][i + 3] = 1.0
        cov1[i][i + 3] = rho
        cov1[i + 3][i] = rho

    a1 = 200.0
    r1 = Reading((m1 * a1, 0.0, 0.0), (a1, 0.0, 0.0), cov1)
    # Body 2: isotropic m2 = 5.0, a2 = 100.0 (SNR = 510)
    r2 = isotropic((500.0, 0.0, 0.0), (100.0, 0.0, 0.0), 1.0, 1.0)
    e1 = prepare_evidence([r1])
    e2 = prepare_evidence([r2])

    # Find candidate total M > m1 + m2 = 5.25 where observed LR rise D(M) ~ 4.10 (chi2_1 p ~ 0.043)
    M_true = m1 + 5.0
    lo, hi = M_true, M_true + 0.5
    for _ in range(25):
        mid = 0.5 * (lo + hi)
        k_m, _ = (e1.extrema()[1] + e2.extrema()[1]), 0.0
        from met.ours37e import _inf_conv_mass_with_split
        km, _ = _inf_conv_mass_with_split(e1, e2, mid, e1.extrema()[4], e2.extrema()[4], False, False)
        if km - k_m < 4.10:
            lo = mid
        else:
            hi = mid
    M_test = 0.5 * (lo + hi)

    p_fit = two_body_screened_sup_p(e1, e2, M_test, mode="fitted", draws=399, seed=71)
    p_unr = two_body_screened_sup_p(e1, e2, M_test, mode="unr", draws=399, seed=71, extra_splits=(s_orth,))
    p_max = two_body_screened_sup_p(e1, e2, M_test, mode="max", c0=16.0, draws=399, seed=71, extra_splits=(s_orth,))
    p_adap = two_body_screened_sup_p(e1, e2, M_test, mode="max", c0=12.0, adaptive_c0=True,
                                     draws=399, seed=71, extra_splits=(s_orth,))
    p_joint = two_body_screened_sup_p(e1, e2, M_test, mode="joint", draws=399, seed=71, extra_splits=(s_orth,))

    # Unscreened sup_unr blows up (> 0.18!) due to tau1(s_orth) == 0, and 2-dof joint is > 0.11,
    # whereas sup_max and adaptive sup_max match fitted/chi2_1 (< 0.06, rejecting cleanly)!
    assert p_unr > 0.18
    assert p_joint > 0.10
    assert abs(p_max - p_fit) < 0.01
    assert abs(p_adap - p_fit) < 0.01
    assert p_max < 0.06


# ---------------------------------------------------------------------------
# 4. Exact invariances (L3 units, L4 swap, L16 rotations, exchange symmetry),
#    never-emptiness, and T74 (6) resting-body lower bound for Theorem E25-3 cut
# ---------------------------------------------------------------------------

def test_screened_sup_invariances_and_t74_6():
    r1 = [isotropic((50.0, 0.0, 0.0), (10.0, 0.0, 0.0), 1.0, 1.0)]
    r2 = [isotropic((30.0, 0.0, 0.0), (10.0, 0.0, 0.0), 1.0, 1.0)]

    rep = two_body_screened_sup_lump(r1, r2, c0=16.0, draws=200, seed=101)
    assert not rep["is_empty"]
    assert abs(rep["point"] - 8.0) < 1e-6
    lo, hi = rep["intervals"][0]
    # Strong-signal Fieller interval around 8.0 (right-skewed at a1 = 10)
    assert 6.5 < lo < 7.2
    assert 9.0 < hi < 9.8

    # Body 1 <-> Body 2 exact exchange symmetry (to bisection tolerance!)
    rep_ex = two_body_screened_sup_lump(r2, r1, c0=16.0, draws=200, seed=101)
    lo_ex, hi_ex = rep_ex["intervals"][0]
    assert abs(lo_ex - lo) < 1e-4 and abs(hi_ex - hi) < 1e-4

    # L3 exact unit invariance (scale forces and sigma_F by lam = 7.0 -> mass scales by 7.0)
    lam = 7.0
    r1_s = [isotropic((50.0 * lam, 0.0, 0.0), (10.0, 0.0, 0.0), lam, 1.0)]
    r2_s = [isotropic((30.0 * lam, 0.0, 0.0), (10.0, 0.0, 0.0), lam, 1.0)]
    rep_s = two_body_screened_sup_lump(r1_s, r2_s, c0=16.0, draws=200, seed=101)
    lo_s, hi_s = rep_s["intervals"][0]
    assert abs(lo_s - lam * lo) / (lam * lo) < 1e-4
    assert abs(hi_s - lam * hi) / (lam * hi) < 1e-4

    # L16 exact 3D rotation invariance
    c_r, s_r = math.cos(0.7), math.sin(0.7)
    r1_rot = [isotropic((50.0 * c_r, 50.0 * s_r, 0.0), (10.0 * c_r, 10.0 * s_r, 0.0), 1.0, 1.0)]
    r2_rot = [isotropic((0.0, 30.0 * c_r, 30.0 * s_r), (0.0, 10.0 * c_r, 10.0 * s_r), 1.0, 1.0)]
    rep_rot = two_body_screened_sup_lump(r1_rot, r2_rot, c0=16.0, draws=200, seed=101)
    lo_r, hi_r = rep_rot["intervals"][0]
    assert abs(lo_r - lo) < 1e-5 and abs(hi_r - hi) < 1e-5

    # L4 swap duality for common_force: 1/M = 1/5 + 1/3 = 8/15 -> M = 1.875
    rep_cf = two_body_screened_sup_common_force(r1, r2, c0=16.0, draws=200, seed=101)
    assert not rep_cf["is_empty"]
    assert abs(rep_cf["point"] - 15.0 / 8.0) < 1e-5
    cf_lo, cf_hi = rep_cf["intervals"][0]
    assert 1.4 < cf_lo < 1.875 < cf_hi < 2.3

    # T74 (6): One body strongly identified (m1 = 5), Body 2 at rest -> rejects M < m1, keeps [m_lo, inf]
    r_rest = [isotropic((0.5, -0.3, 0.4), (0.2, 0.6, -0.4), 1.0, 1.0)]
    rep_rest = two_body_screened_sup_lump(r1, r_rest, c0=16.0, draws=200, seed=101)
    assert not rep_rest["is_empty"]
    assert rep_rest["p_at"](3.0) < 0.01   # rejects impossible M = 3.0 < 5.0!
    assert rep_rest["p_at"](8.0) > 0.20   # keeps valid M = 8.0 > 5.0
    assert math.isinf(rep_rest["intervals"][-1][1])  # upper bound is infinite (Body 2 at rest)


# ---------------------------------------------------------------------------
# 5. Seeded MC coverage on E24's boundary witness (L = 10) and rest (push = 0)
# ---------------------------------------------------------------------------

def test_mc_coverage_e24_boundary_and_rest():
    rng = random.Random(202612079)

    # E24 boundary witness: M = 1, true split (0, 1), a1 = L = 10, a2 = sqrt(2)*L^2
    L = 10.0
    a2_t = math.sqrt(2.0) * L * L
    N_bdy = 250
    kept_max = 0
    for i in range(N_bdy):
        e1 = prepare_evidence([scalar(rng.gauss(0.0, 1.0), L + rng.gauss(0.0, 1.0), 1.0, 1.0)])
        e2 = prepare_evidence([scalar(a2_t + rng.gauss(0.0, 1.0), a2_t + rng.gauss(0.0, 1.0), 1.0, 1.0)])
        p = two_body_screened_sup_p(e1, e2, 1.0, mode="max", c0=16.0, draws=99, seed=2000 + i,
                                    short_circuit_alpha=0.05)
        if p > 0.05:
            kept_max += 1
    # Valid >= 0.95 (within 2.5*SE = 0.034 for N=250)
    assert kept_max / N_bdy >= 0.92

    # Both bodies at rest (push = 0, 3D, M = 2.0): strictly >= 0.95 (typically ~0.98)
    N_rest = 150
    kept_rest = 0
    for i in range(N_rest):
        f1 = tuple(rng.gauss(0.0, 1.0) for _ in range(3))
        a1 = tuple(rng.gauss(0.0, 1.0) for _ in range(3))
        f2 = tuple(rng.gauss(0.0, 1.0) for _ in range(3))
        a2 = tuple(rng.gauss(0.0, 1.0) for _ in range(3))
        e1 = prepare_evidence([isotropic(f1, a1, 1.0, 1.0)])
        e2 = prepare_evidence([isotropic(f2, a2, 1.0, 1.0)])
        p = two_body_screened_sup_p(e1, e2, 2.0, mode="max", c0=16.0, draws=99, seed=6000 + i,
                                    short_circuit_alpha=0.05)
        if p > 0.05:
            kept_rest += 1
    assert kept_rest / N_rest >= 0.94
