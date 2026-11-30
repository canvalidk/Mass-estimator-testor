"""Verification and adversarial test suite for `met/ours37.py` (two-layer positive-domain probe).

Run with:
    python3 -m unittest -v tests/test_ours37.py
"""
import math
import unittest

from met.ours36 import ours36
from met.ours37 import (
    Evidence,
    Reading,
    closed_form_u_b_w,
    common_force,
    common_force_evidence,
    common_force_known,
    isotropic,
    lump,
    lump_evidence,
    lump_known,
    ours37,
    quote,
    scalar,
)


class TestOurs37(unittest.TestCase):
    def test_e22_closed_form_calibration_strictly_monotone_and_continuous_at_c1(self):
        """E22 closed-form u(c), b(c) strictly decrease in c => deterministic M_eff <= M nesting,
        and w(c) = min(1, c - 1) eliminates the c = 1 discontinuity on fading agreeing pairs.
        """
        prev_u = math.inf
        prev_b = math.inf
        for c in (1.2, 1.5, 2.0, 3.0, 6.0, 12.0, 25.0, 50.0, 100.0):
            u, b, w = closed_form_u_b_w(c, 0.05)
            self.assertLess(u, prev_u)
            self.assertLess(b, prev_b)
            self.assertAlmostEqual(w, min(1.0, c - 1.0), places=12)
            prev_u, prev_b = u, b

        # E22's fading agreeing pair: (3, 3) + (y, y) near y0 = sqrt(-log(1 - e^-9)) ~ 0.01110934
        # Near c = 1+, q_chi / w(c) exceeds K_max = 18, so the set stays the full ray smoothly!
        for y in (0.011, 0.0112, 0.015, 0.05):
            res = ours37([scalar(3.0, 3.0, 1.0, 1.0), scalar(y, y, 1.0, 1.0)])
            self.assertTrue(res["is_full_ray"])

    def test_e22_symmetric_anti_aligned_tie_respects_l4_and_l16(self):
        """On 20x symmetric opposed 3D readings F=(10,0,0), a=(-10,0,0) (M=60, u+b < 1):
        - Set splits cleanly into 2 disjoint segments [0, m_lo] U [m_hi, inf] excluding m = 1.
        - `minimizers` is (0.0, inf), `point_is_convention` is True, and `point == 1.0` both
          before and after L4 swap (no asymmetric tie-break to 0).
        """
        anti_20 = [isotropic([10.0, 0.0, 0.0], [-10.0, 0.0, 0.0], 1.0, 1.0) for _ in range(20)]
        r1 = ours37(anti_20)
        r2 = ours37([r.swapped() for r in anti_20])

        self.assertFalse(r1["is_empty"])
        self.assertEqual(len(r1["intervals"]), 2)
        (lo1, hi1), (lo2, hi2) = r1["intervals"]
        self.assertEqual(lo1, 0.0)
        self.assertTrue(0.0 < hi1 < 1.0 < lo2 < math.inf)
        self.assertTrue(math.isinf(hi2))
        self.assertAlmostEqual(hi1 * lo2, 1.0, places=8)

        self.assertEqual(r1["minimizers"], (0.0, math.inf))
        self.assertTrue(r1["point_is_convention"])
        self.assertEqual(r1["point"], 1.0)
        self.assertEqual(r2["minimizers"], (0.0, math.inf))
        self.assertTrue(r2["point_is_convention"])
        self.assertEqual(r2["point"], 1.0)

    def test_fixes_t82_19_t82_15_and_t82_20_21(self):
        """Fixes correlated-3D emptiness (T82 (19)), 1D opposed {0,inf} (T82 (15)),
        and fixed-grid high-SNR misses (T82 (20)-(21)).
        """
        # T82 (19): correlated 3D reading where ours36 returns []
        rho = -49.0 / 50.0
        cov_corr = [[1.0 if i == j else (rho if abs(i - j) == 3 else 0.0) for j in range(6)] for i in range(6)]
        res_corr = ours37([Reading([10.0, 0.0, 0.0], [-10.0, 0.0, 0.0], cov_corr)])
        self.assertFalse(res_corr["is_empty"])
        self.assertTrue(res_corr["is_full_ray"])

        # T82 (15): 1D opposed pair keeps finite large masses near m* = inf
        res_opp = ours37([scalar(10.0, -3.0, 1.0, 1.0), scalar(10.0, -3.1, 1.0, 1.0)])
        self.assertFalse(res_opp["is_empty"])
        self.assertTrue(math.isinf(res_opp["point"]))
        self.assertTrue(any(lo <= 1e6 <= hi for lo, hi in res_opp["intervals"]))

        # T82 (20)-(21): off-grid midpoint at R = 1e4, 1e8 and noisy L = 1e5
        phi0 = math.pi / 4.0 + math.pi / 1440.0
        truth = math.tan(phi0)
        for R in (1e4, 1e8):
            r = isotropic([R * math.sin(phi0), 0.0, 0.0], [R * math.cos(phi0), 0.0, 0.0], 1.0, 1.0)
            res = ours37([r], grid=361)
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
            res = ours37([isotropic(F, a, 1.0, 1.0)], grid=361)
            self.assertFalse(res["is_empty"])
            self.assertTrue(any(lo <= m_true <= hi for lo, hi in res["intervals"]))

    def test_benchmarks_and_exact_vs_chi2_count_modes(self):
        """Benchmarks vs ours36, exact Gaussian recovery at M=6, and both count modes ('chi2', 'exact')."""
        near = [scalar(5.5, 1.0, 0.1, 1e-6), scalar(5.6, 1.0, 0.1, 1e-6)]
        far = [scalar(5.0, 1.0, 0.1, 1e-6), scalar(6.0, 1.0, 0.1, 1e-6)]
        six = [scalar(5.5 + 0.02 * (i - 2.5), 1.0, 0.1, 1e-6) for i in range(6)]
        cov3 = [[0.01 if i == j else 0.0 for j in range(6)] for i in range(6)]
        r3_al = [Reading([10.0, 0.0, 0.0], [2.0, 0.01, -0.01], cov3)]

        for readings, g36 in ((near, 721), (far, 721), (r3_al, 7201)):
            r37 = ours37(readings)
            r36 = ours36(readings, grid=g36)
            self.assertEqual(len(r37["intervals"]), 1)
            lo7, hi7 = r37["intervals"][0]
            lo6, hi6 = r36["intervals"][0]
            self.assertLess(hi7 - lo7, hi6 - lo6)

        # Six agreeing readings hit exact Gaussian 95% width
        r6 = ours37(six)
        lo6, hi6 = r6["intervals"][0]
        self.assertAlmostEqual(hi6 - lo6, 2.0 * 1.959964 * 0.1 / math.sqrt(6.0), places=3)

        # Scene B >> Scene A
        ra = ours37(near)["intervals"][0]
        rb = ours37(far)["intervals"][0]
        self.assertGreater(rb[1] - rb[0], 5.0 * (ra[1] - ra[0]))

        # count_mode="exact" counts integer M = sum k_i even for exact zero readings
        z = scalar(0.0, 0.0, 0.1, 0.1)
        ev_chi2 = Evidence.from_readings(near + [z, z], count_mode="chi2")
        ev_exact = Evidence.from_readings(near + [z, z], count_mode="exact")
        self.assertAlmostEqual(ev_chi2.M_eff, 2.0, places=6)
        self.assertEqual(ev_exact.M_eff, 4.0)

    def test_layer1_monoid_symmetries_and_two_body_composition(self):
        """Layer-1 Evidence obeys L25 addition, L20 exact Z, 0/0 continuity, L3, L4, L16,
        and exact Layer-1 two-body composition (K1 □ K2, df1 + df2) before Layer-2 quote().
        """
        near = [scalar(5.5, 1.0, 0.1, 1e-6), scalar(5.6, 1.0, 0.1, 1e-6)]
        far = [scalar(5.0, 1.0, 0.1, 1e-6), scalar(6.0, 1.0, 0.1, 1e-6)]
        z = scalar(0.0, 0.0, 0.1, 0.1)

        # L20 exact Z & 0/0 continuity
        r_a = ours37(near)
        self.assertEqual(r_a["intervals"], ours37(near + [z, z])["intervals"])
        r_eps = ours37(near + [scalar(1e-9, 1e-9, 0.1, 0.1) for _ in range(20)])
        self.assertAlmostEqual(r_a["intervals"][0][0], r_eps["intervals"][0][0], places=9)
        self.assertAlmostEqual(r_a["intervals"][0][1], r_eps["intervals"][0][1], places=9)

        # L25 additive monoid
        e_ab = Evidence.from_readings(near) + Evidence.from_readings(far)
        e_joint = Evidence.from_readings(near + far)
        self.assertAlmostEqual(e_ab.M_eff, e_joint.M_eff, places=12)
        for a, b in zip(e_ab.K, e_joint.K):
            self.assertAlmostEqual(a, b, delta=1e-10 * max(1.0, abs(b)))

        # L3 units & L4 swap
        lam = 7.5
        r_sc = ours37([r.scaled(lam) for r in near])
        self.assertAlmostEqual(r_sc["point"], lam * r_a["point"], places=8)
        self.assertAlmostEqual(r_sc["intervals"][0][0], lam * r_a["intervals"][0][0], places=6)
        r_sw = ours37([r.swapped() for r in near])
        self.assertAlmostEqual(r_a["intervals"][0][0], 1.0 / r_sw["intervals"][0][1], places=8)

        # L16 3D rotation invariance
        ang = 0.73
        c, s = math.cos(ang), math.sin(ang)
        r3 = isotropic([10.0, 0.0, 0.0], [2.0, 0.05, -0.03], 0.1, 0.1)
        r3_rot = isotropic([10.0 * c, 10.0 * s, 0.0], [2.0 * c - 0.05 * s, 2.0 * s + 0.05 * c, -0.03], 0.1, 0.1)
        self.assertAlmostEqual(ours37([r3])["intervals"][0][0], ours37([r3_rot])["intervals"][0][0], places=8)

        # Layer-1 two-body composition: df_res adds (5 + 5 = 10 => M_eff = 11)
        clean6 = Evidence.from_readings([scalar(6.0 + 0.01 * i, 1.0, 0.1, 1e-6) for i in range(6)])
        clean3 = Evidence.from_readings([scalar(3.0 + 0.01 * i, 1.0, 0.1, 1e-6) for i in range(6)])
        single1 = Evidence.from_readings([scalar(5.0, 1.0, 0.1, 1e-6)])

        comp_l = lump_evidence(clean6, clean3)
        self.assertAlmostEqual(comp_l.df_res, clean6.df_res + clean3.df_res, places=6)
        rl = quote(comp_l)
        self.assertAlmostEqual(rl["point"], 9.05, delta=0.1)
        lo_l, hi_l = rl["intervals"][0]
        self.assertTrue(8.5 < lo_l < 9.05 < hi_l < 9.6)

        rl_m1 = lump(single1, clean6)
        self.assertTrue(5.5 < rl_m1["intervals"][0][0] < 6.5)
        self.assertTrue(math.isinf(rl_m1["intervals"][0][1]))

        comp_c = common_force_evidence(clean6, clean3)
        self.assertAlmostEqual(comp_c.df_res, clean6.df_res + clean3.df_res, places=6)
        rc = common_force(clean6, clean3)
        self.assertAlmostEqual(rc["point"], 2.01, delta=0.05)
        lo_c, hi_c = rc["intervals"][0]
        self.assertTrue(1.7 < lo_c < 2.01 < hi_c < 2.3)

        rc_m1 = common_force(single1, clean6)
        self.assertEqual(rc_m1["intervals"][0][0], 0.0)
        self.assertTrue(5.5 < rc_m1["intervals"][0][1] < 6.5)

        self.assertAlmostEqual(lump_known(clean6, 4.0)["point"], 10.025, delta=0.05)
        self.assertAlmostEqual(common_force_known(clean6, 3.0)["point"], 2.0, delta=0.05)


if __name__ == "__main__":
    unittest.main()
