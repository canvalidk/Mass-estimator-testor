# E21's own tests for ours37a, taken across on 2 Dec 2026 from explore/e21-positive-sublevel at 77f4c98, where the
# file is tests/test_e21_positive_sublevel.py (the same file at both of E21's commits). One line is changed: the
# import, from explore.e21_positive_sublevel to met.ours37a. They are the branch's evidence, not Claude's check.
"""Executable verification and adversarial test suite for E21 (purely positive-domain sublevel probe).

Run with:
    python3 -m unittest -v tests/test_e21_positive_sublevel.py
"""
import math
import random
import unittest

from met.ours37a import (
    Reading,
    State,
    common_force,
    common_force_known,
    e21_probe,
    exact_qF_and_A,
    isotropic,
    lump,
    lump_known,
    scalar,
)
from met.ours36 import ours36


class TestE21PositiveSublevel(unittest.TestCase):
    def test_exact_A_monotone_decreasing_in_M(self):
        """Both F_{1, M-1} and A(M, alpha) strictly decrease in M => deterministic M_eff <= M nesting."""
        prev_qF = math.inf
        prev_A = math.inf
        for M in (1.5, 2.0, 2.5, 3.0, 4.0, 6.0, 12.0, 25.0, 50.0, 100.0):
            qF, A = exact_qF_and_A(M, 0.05)
            self.assertLess(qF, prev_qF)
            self.assertLess(A, prev_A)
            prev_qF, prev_A = qF, A

    def test_fixes_t82_19_t82_15_and_produces_clean_two_segment_anti_aligned(self):
        """E21 fixes correlated-3D emptiness (T82 (19)), 1D opposed {0,inf} (T82 (15)),
        never produces hilltop ghosts, and splits strong anti-aligned series into 2 clean segments.
        """
        # T82 (19): correlated 3D reading where ours36 returns []
        rho = -49.0 / 50.0
        cov_corr = [[1.0 if i == j else (rho if abs(i - j) == 3 else 0.0) for j in range(6)] for i in range(6)]
        r_corr = Reading([10.0, 0.0, 0.0], [-10.0, 0.0, 0.0], cov_corr)
        res_corr = e21_probe([r_corr])
        self.assertFalse(res_corr["is_empty"])
        self.assertTrue(res_corr["is_full_ray"])

        # T82 (15): 1D opposed pair (10,-3) & (10,-3.1) -> no {0, inf} boundary glitch
        hill_1d = [scalar(10.0, -3.0, 1.0, 1.0), scalar(10.0, -3.1, 1.0, 1.0)]
        res_h1 = e21_probe(hill_1d)
        self.assertFalse(res_h1["is_empty"])
        self.assertTrue(math.isinf(res_h1["point"]))
        self.assertTrue(any(lo <= 1e6 <= hi for lo, hi in res_h1["intervals"]))

        # 12x 3D anti-aligned (M = 36): cleanly splits into 2 disjoint segments around 0 and inf,
        # excluding the worst-fitting hilltop mass m = 1.0
        anti_12 = [isotropic([10.0, 0.0, 0.0], [-10.0, 0.0, 0.0], 1.0, 1.0) for _ in range(12)]
        res_anti = e21_probe(anti_12)
        self.assertEqual(len(res_anti["intervals"]), 2)
        (lo1, hi1), (lo2, hi2) = res_anti["intervals"]
        self.assertEqual(lo1, 0.0)
        self.assertTrue(0.0 < hi1 < 1.0 < lo2 < math.inf)
        self.assertTrue(math.isinf(hi2))

    def test_sharper_than_ours36_on_agreeing_and_aligned_benchmarks(self):
        """Zero Sidak hill-split tax => strictly sharper than ours36 on Scene A, B, M=6, 1x 3D aligned."""
        near = [scalar(5.5, 1.0, 0.1, 1e-6), scalar(5.6, 1.0, 0.1, 1e-6)]
        far = [scalar(5.0, 1.0, 0.1, 1e-6), scalar(6.0, 1.0, 0.1, 1e-6)]
        six = [scalar(5.5 + 0.02 * (i - 2.5), 1.0, 0.1, 1e-6) for i in range(6)]
        cov3 = [[0.01 if i == j else 0.0 for j in range(6)] for i in range(6)]
        r3_al = [Reading([10.0, 0.0, 0.0], [2.0, 0.01, -0.01], cov3)]

        for readings, g36 in ((near, 721), (far, 721), (r3_al, 7201)):
            re = e21_probe(readings)
            r36 = ours36(readings, grid=g36)
            self.assertEqual(len(re["intervals"]), 1)
            lo_e, hi_e = re["intervals"][0]
            lo_36, hi_36 = r36["intervals"][0]
            self.assertLess(hi_e - lo_e, hi_36 - lo_36)

        # Six agreeing readings hit the exact Gaussian 95% width 2 * 1.96 * 0.1 / sqrt(6) = 0.16003
        r6 = e21_probe(six)
        self.assertEqual(len(r6["intervals"]), 1)
        lo6, hi6 = r6["intervals"][0]
        self.assertAlmostEqual(hi6 - lo6, 2.0 * 1.959964 * 0.1 / math.sqrt(6.0), places=3)

        # Scene B still much wider than Scene A
        ra = e21_probe(near)["intervals"][0]
        rb = e21_probe(far)["intervals"][0]
        self.assertGreater(rb[1] - rb[0], 5.0 * (ra[1] - ra[0]))

    def test_off_grid_high_snr_t82_20_21(self):
        """Immune to T82 (20)-(21) fixed-grid misses at R = 1e4, 1e8 and noisy L = 1e5."""
        phi0 = math.pi / 4.0 + math.pi / 1440.0
        truth = math.tan(phi0)
        for R in (1e4, 1e8):
            r = isotropic([R * math.sin(phi0), 0.0, 0.0], [R * math.cos(phi0), 0.0, 0.0], 1.0, 1.0)
            res = e21_probe([r], grid=361)
            self.assertFalse(res["is_empty"])
            self.assertAlmostEqual(res["k_min"], 0.0, delta=1e-9)
            self.assertAlmostEqual(res["point"], truth, places=10)
            self.assertTrue(any(lo <= truth <= hi for lo, hi in res["intervals"]))

        errors = ((0.3, -0.2, 0.6), (-0.4, 0.7, 0.1))
        for idx in (35, 180, 287):
            phi = (idx + 0.5) * math.pi / 720.0
            m_true = math.tan(phi)
            F = [errors[0][0] + 100_000.0 * math.sin(phi), errors[0][1], errors[0][2]]
            a = [errors[1][0] + 100_000.0 * math.cos(phi), errors[1][1], errors[1][2]]
            res = e21_probe([isotropic(F, a, 1.0, 1.0)], grid=361)
            self.assertFalse(res["is_empty"])
            self.assertTrue(any(lo <= m_true <= hi for lo, hi in res["intervals"]))

    def test_l20_zero_identity_continuity_l25_monoid_l3_units_l4_swap_l16_rotation(self):
        """Exact Z, 0/0-continuity, L25(b) 2-piece monoid, L3 units, L4 swap, L16 rotation."""
        near = [scalar(5.5, 1.0, 0.1, 1e-6), scalar(5.6, 1.0, 0.1, 1e-6)]
        far = [scalar(5.0, 1.0, 0.1, 1e-6), scalar(6.0, 1.0, 0.1, 1e-6)]
        z = scalar(0.0, 0.0, 0.1, 0.1)

        # L20 exact Z & 0/0 continuity
        s_near = State.from_readings(near)
        s_near_z = State.from_readings(near + [z, z])
        self.assertAlmostEqual(s_near.M_eff, s_near_z.M_eff, places=12)
        self.assertEqual(e21_probe(near)["intervals"], e21_probe(near + [z, z])["intervals"])

        near_eps = near + [scalar(1e-9, 1e-9, 0.1, 0.1) for _ in range(20)]
        r_a = e21_probe(near)
        r_eps = e21_probe(near_eps)
        self.assertAlmostEqual(r_a["intervals"][0][0], r_eps["intervals"][0][0], places=9)
        self.assertAlmostEqual(r_a["intervals"][0][1], r_eps["intervals"][0][1], places=9)

        # L25(b) additive monoid
        s_ab = s_near + State.from_readings(far)
        s_joint = State.from_readings(near + far)
        self.assertAlmostEqual(s_ab.M_eff, s_joint.M_eff, places=12)
        for a, b in zip(s_ab.K, s_joint.K):
            self.assertAlmostEqual(a, b, delta=1e-10 * max(1.0, abs(b)))

        # L3 units scaling (F -> lam * F)
        lam = 7.5
        near_scaled = [r.scaled(lam) for r in near]
        r_sc = e21_probe(near_scaled)
        self.assertAlmostEqual(r_sc["point"], lam * r_a["point"], places=8)
        self.assertAlmostEqual(r_sc["intervals"][0][0], lam * r_a["intervals"][0][0], places=6)
        self.assertAlmostEqual(r_sc["intervals"][0][1], lam * r_a["intervals"][0][1], places=6)

        # L4 swap equivariance
        r_sw = e21_probe([r.swapped() for r in near])
        self.assertAlmostEqual(r_a["intervals"][0][0], 1.0 / r_sw["intervals"][0][1], places=8)
        self.assertAlmostEqual(r_a["intervals"][0][1], 1.0 / r_sw["intervals"][0][0], places=8)

        # L16 3D rotation invariance
        ang = 0.73
        c, s = math.cos(ang), math.sin(ang)
        r3 = isotropic([10.0, 0.0, 0.0], [2.0, 0.05, -0.03], 0.1, 0.1)
        r3_rot = isotropic([10.0 * c, 10.0 * s, 0.0], [2.0 * c - 0.05 * s, 2.0 * s + 0.05 * c, -0.03], 0.1, 0.1)
        res3 = e21_probe([r3])
        res3_rot = e21_probe([r3_rot])
        self.assertAlmostEqual(res3["intervals"][0][0], res3_rot["intervals"][0][0], places=8)
        self.assertAlmostEqual(res3["intervals"][0][1], res3_rot["intervals"][0][1], places=8)

    def test_two_body_l5_lump_and_l14_common_force(self):
        """L5 lumping, L14 common force, and known-mass composition directly from 2-piece State."""
        clean6 = State.from_readings([scalar(6.0 + 0.01 * i, 1.0, 0.1, 1e-6) for i in range(6)])
        clean3 = State.from_readings([scalar(3.0 + 0.01 * i, 1.0, 0.1, 1e-6) for i in range(6)])
        single1 = State.from_readings([scalar(5.0, 1.0, 0.1, 1e-6)])

        rl = lump(clean6, clean3)
        self.assertAlmostEqual(rl["point"], 9.05, delta=0.1)
        lo_l, hi_l = rl["intervals"][0]
        self.assertTrue(8.5 < lo_l < 9.05 < hi_l < 9.6)

        rl_m1 = lump(single1, clean6)
        self.assertTrue(5.5 < rl_m1["intervals"][0][0] < 6.5)
        self.assertTrue(math.isinf(rl_m1["intervals"][0][1]))

        rc = common_force(clean6, clean3)
        self.assertAlmostEqual(rc["point"], 2.01, delta=0.05)
        lo_c, hi_c = rc["intervals"][0]
        self.assertTrue(1.7 < lo_c < 2.01 < hi_c < 2.3)

        rc_m1 = common_force(single1, clean6)
        self.assertEqual(rc_m1["intervals"][0][0], 0.0)
        self.assertTrue(5.5 < rc_m1["intervals"][0][1] < 6.5)

        rk_l = lump_known(clean6, 4.0)
        self.assertAlmostEqual(rk_l["point"], 10.025, delta=0.05)
        rk_c = common_force_known(clean6, 3.0)
        self.assertAlmostEqual(rk_c["point"], 2.0, delta=0.05)

    def test_adversarial_opposite_correlated_3d_coverage(self):
        """Regression against the gamma_line breaker: opposite-correlated 3D (rho = +-0.99, mu = 1, 2)
        crashed gamma_line to 0.87 but holds >= 0.95 under purely positive-domain gamma_plus.
        """
        rng = random.Random(2026)
        rho = 0.99
        s_o = math.sqrt(1.0 - rho * rho)
        qF6, A6 = exact_qF_and_A(6.0, 0.05)
        phis = [0.5 * math.pi * i / 90.0 for i in range(91)]
        cs = [(math.cos(p), math.sin(p)) for p in phis]
        for mu in (1.0, 2.0):
            ok = 0
            n_sim = 600
            for _ in range(n_sim):
                eF1 = [rng.gauss(0, 1) for _ in range(3)]
                ea1 = [rho * eF1[j] + s_o * rng.gauss(0, 1) for j in range(3)]
                eF2 = [rng.gauss(0, 1) for _ in range(3)]
                ea2 = [-rho * eF2[j] + s_o * rng.gauss(0, 1) for j in range(3)]
                F1 = [mu + eF1[0], eF1[1], eF1[2]]
                a1 = [mu + ea1[0], ea1[1], ea1[2]]
                F2 = [mu + eF2[0], eF2[1], eF2[2]]
                a2 = [mu + ea2[0], ea2[1], ea2[2]]
                FF1 = sum(x * x for x in F1)
                aa1 = sum(x * x for x in a1)
                Fa1 = sum(x * y for x, y in zip(F1, a1))
                FF2 = sum(x * x for x in F2)
                aa2 = sum(x * x for x in a2)
                Fa2 = sum(x * y for x, y in zip(F2, a2))
                k_plus = 1e300
                k_max = 0.0
                for cp, sp in cs:
                    kv = (cp * cp * FF1 - 2 * cp * sp * Fa1 + sp * sp * aa1) / (1.0 - 2 * rho * sp * cp) + \
                         (cp * cp * FF2 - 2 * cp * sp * Fa2 + sp * sp * aa2) / (1.0 + 2 * rho * sp * cp)
                    if kv < k_plus:
                        k_plus = kv
                    if kv > k_max:
                        k_max = kv
                k_m0 = (FF1 - 2 * Fa1 + aa1) / (2.0 * (1.0 - rho)) + (FF2 - 2 * Fa2 + aa2) / (2.0 * (1.0 + rho))
                k_plus = max(1e-30, k_plus)
                g_plus = k_max / k_plus
                Fp = (k_m0 - k_plus) / (k_plus / 5.0)
                if Fp <= qF6 + A6 / max(1e-12, g_plus - 1.0):
                    ok += 1
            self.assertGreaterEqual(ok / n_sim, 0.95)


if __name__ == "__main__":
    unittest.main()
