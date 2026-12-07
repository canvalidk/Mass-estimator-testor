"""Executable pure-stdlib verification of E26 Part 2 (Theorem E26-3: Newton 3 coupled-push
restoration of exact 95.00% similarity and the Positivity Twist).
"""
import math
import random

from explore.e26_methods import (
    newton3_common_accel_lump,
    newton3_common_force_reduced,
    newton3_mach_ratio,
)
from met.ours34 import isotropic


# ---------------------------------------------------------------------------
# 1. Commitment N3-a: Common acceleration (F12 + F21 = 0, a1 = a2 = mu)
#    restores exact 95.00% similarity across extreme splits AND weak pushes!
# ---------------------------------------------------------------------------

def test_newton3_common_accel_exact_similarity_and_positivity_twist():
    rng = random.Random(202612091)
    M = 5.0
    N = 1000
    # Extreme boundary split (m1 = 0.01, m2 = 4.99) where independent pushes fail at 94.14%,
    # plus push = 0 and balanced split: all hit exact 95.00% (+/- 3*SE ~ 0.021)!
    for s1, mu in ((0.01, 2.0), (0.01, 20.0), (2.5, 0.0)):
        s2 = M - s1
        kept = 0
        for _ in range(N):
            r1 = isotropic(
                (s1 * mu + rng.gauss(0, 1), rng.gauss(0, 1), rng.gauss(0, 1)),
                (mu + rng.gauss(0, 1), rng.gauss(0, 1), rng.gauss(0, 1)),
                1.0, 1.0,
            )
            r2 = isotropic(
                (s2 * mu + rng.gauss(0, 1), rng.gauss(0, 1), rng.gauss(0, 1)),
                (mu + rng.gauss(0, 1), rng.gauss(0, 1), rng.gauss(0, 1)),
                1.0, 1.0,
            )
            rep = newton3_common_accel_lump([(r1, r2)], p_only=True)
            if rep["p_at"](M) > 0.05:
                kept += 1
        assert abs(kept / N - 0.95) < 0.022

    # Full power on physical positive-mass alternative (m1 = 8, m2 = 2 -> true M = 10 != 5)
    r1_alt = isotropic((160.0, 0.0, 0.0), (20.0, 0.0, 0.0), 1.0, 1.0)
    r2_alt = isotropic((40.0, 0.0, 0.0), (20.0, 0.0, 0.0), 1.0, 1.0)
    rep_alt = newton3_common_accel_lump([(r1_alt, r2_alt)])
    assert rep_alt["p_at"](5.0) < 1e-6
    assert abs(rep_alt["point"] - 10.0) < 1e-6

    # Theorem E26-3 Part IV (Positivity Twist): the exact-similar projection (F1 + F2, a_bar)
    # is completely blind to unphysical negative-mass split (m1 = 100*M, m2 = -99*M)!
    r1_neg = isotropic((100.0 * M * 20.0, 0.0, 0.0), (20.0, 0.0, 0.0), 1.0, 1.0)
    r2_neg = isotropic((-99.0 * M * 20.0, 0.0, 0.0), (20.0, 0.0, 0.0), 1.0, 1.0)
    rep_neg = newton3_common_accel_lump([(r1_neg, r2_neg)])
    assert abs(rep_neg["point"] - M) < 1e-6
    assert rep_neg["p_at"](M) > 0.99  # exact blindness to negative-mass split summing to M!


# ---------------------------------------------------------------------------
# 2. Commitment N3-b: Action-reaction common force (F1 = -F2 = phi)
#    restores exact 95.00% similarity for reduced mass M_red = (1/m1 + 1/m2)^{-1}
# ---------------------------------------------------------------------------

def test_newton3_common_force_reduced_exact_similarity():
    rng = random.Random(202612092)
    m1, m2 = 2.0, 6.0
    M_red = 1.0 / (1.0 / m1 + 1.0 / m2)  # 1.5
    N = 1000
    kept = 0
    for _ in range(N):
        phi = 10.0
        F = (phi + rng.gauss(0, 1), rng.gauss(0, 1), rng.gauss(0, 1))
        a1 = (phi / m1 + rng.gauss(0, 1), rng.gauss(0, 1), rng.gauss(0, 1))
        a2 = (-phi / m2 + rng.gauss(0, 1), rng.gauss(0, 1), rng.gauss(0, 1))
        rep = newton3_common_force_reduced([(F, a1, a2, 1.0, 1.0, 1.0)], p_only=True)
        if rep["p_at"](M_red) > 0.05:
            kept += 1
    assert abs(kept / N - 0.95) < 0.022

    # Deterministic strong-signal check
    rep_det = newton3_common_force_reduced([((30.0, 0.0, 0.0), (15.0, 0.0, 0.0), (-5.0, 0.0, 0.0), 1.0, 1.0, 1.0)])
    assert abs(rep_det["point"] - 1.5) < 1e-6
    assert rep_det["p_at"](1.5) > 0.99
    assert rep_det["p_at"](3.0) < 1e-4


# ---------------------------------------------------------------------------
# 3. Commitment N3-c: Mach's collision ratio (m1*a1 + m2*a2 = 0, zero force sensor!)
#    restores exact 95.00% similarity for r = m1 / m2 and exact swap r <-> 1/r
# ---------------------------------------------------------------------------

def test_newton3_mach_ratio_exact_similarity_and_swap():
    rng = random.Random(202612093)
    r_true = 3.0  # m1 / m2 = 3 -> a2_true = -3 * a1_true
    N = 1000
    for mu_a1 in (0.0, 5.0):
        kept = 0
        for _ in range(N):
            a1 = (mu_a1 + rng.gauss(0, 1), rng.gauss(0, 1), rng.gauss(0, 1))
            a2 = (-r_true * mu_a1 + rng.gauss(0, 1), rng.gauss(0, 1), rng.gauss(0, 1))
            rep = newton3_mach_ratio([(a1, a2, 1.0, 1.0)], p_only=True)
            if rep["p_at"](r_true) > 0.05:
                kept += 1
        assert abs(kept / N - 0.95) < 0.022

    # Exact Body 1 <-> Body 2 swap duality: r -> 1/r!
    a1_d = (10.0, 0.0, 0.0)
    a2_d = (-30.0, 0.0, 0.0)
    rep12 = newton3_mach_ratio([(a1_d, a2_d, 1.0, 1.0)])
    rep21 = newton3_mach_ratio([(a2_d, a1_d, 1.0, 1.0)])
    assert abs(rep12["point"] - 3.0) < 1e-6
    assert abs(rep21["point"] - 1.0 / 3.0) < 1e-6
    lo12, hi12 = rep12["intervals"][0]
    lo21, hi21 = rep21["intervals"][0]
    assert abs(lo21 - 1.0 / hi12) < 1e-6
    assert abs(hi21 - 1.0 / lo12) < 1e-6
