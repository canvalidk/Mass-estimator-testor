"""Verification and adversarial test suite for `met/ours36.py` (Door B2 shared-fluke probe).

Run with:
    python3 -m unittest -v tests/test_ours36.py
"""
import math
import unittest

from met.ours36 import (
    Reading,
    State,
    common_force,
    common_force_known,
    isotropic,
    lump,
    lump_known,
    ours36,
    scalar,
)


class TestOurs36(unittest.TestCase):
    def test_single_scalar_honest_full_ray_vs_single_3d_vector_finite(self):
        """T82 (18): single 1D scalar reading returns [0, inf] (0 alignment directions),
        while a single 3D vector reading (k - 1 = 2 alignment directions, M_eff = 3) returns
        a tight finite set when aligned and widens when misaligned.
        """
        r1 = ours36([scalar(5.5, 1.0, 0.1, 1e-6)])
        self.assertTrue(r1["is_full_ray"])
        self.assertAlmostEqual(r1["point"], 5.5, delta=0.05)

        cov3 = [[0.01 if i == j else 0.0 for j in range(6)] for i in range(6)]
        r3_al = ours36([Reading([10.0, 0.0, 0.0], [2.0, 0.01, -0.01], cov3)], grid=721)
        r3_mis = ours36([Reading([10.0, 0.0, 0.0], [2.0, 0.5, -0.5], cov3)], grid=721)
        self.assertAlmostEqual(r3_al["m_eff"], 3.0, places=5)
        self.assertFalse(r3_al["is_full_ray"])
        self.assertEqual(len(r3_al["intervals"]), 1)
        lo_a, hi_a = r3_al["intervals"][0]
        self.assertTrue(4.3 < lo_a < 5.0 < hi_a < 5.8)
        self.assertGreater(max(hi for _, hi in r3_mis["intervals"]), 50.0)

    def test_exact_zero_identity_zero_continuity_and_l25_additive_monoid(self):
        """L20 (Z), T82 (16) 0/0-continuity, and L25(b) associative/commutative state addition."""
        near = [scalar(5.5, 1.0, 0.1, 1e-6), scalar(5.6, 1.0, 0.1, 1e-6)]
        far = [scalar(5.0, 1.0, 0.1, 1e-6), scalar(6.0, 1.0, 0.1, 1e-6)]
        z = scalar(0.0, 0.0, 0.1, 0.1)

        s_near = State.from_readings(near)
        s_near_z = State.from_readings(near + [z, z])
        self.assertAlmostEqual(s_near.M_eff, s_near_z.M_eff, places=12)
        self.assertAlmostEqual(s_near.E, s_near_z.E, places=12)

        # 0/0-continuity: 20 near-zero readings (1e-9) do not jump the interval
        near_eps = near + [scalar(1e-9, 1e-9, 0.1, 0.1) for _ in range(20)]
        r_a = ours36(near, grid=721)
        r_eps = ours36(near_eps, grid=721)
        self.assertAlmostEqual(r_a["m_eff"], r_eps["m_eff"], places=6)
        self.assertEqual(r_a["intervals"], r_eps["intervals"])

        # L25(b) additive monoid: (A + B) == from_readings(A + B)
        s_ab = s_near + State.from_readings(far)
        s_joint = State.from_readings(near + far)
        self.assertAlmostEqual(s_ab.M_eff, s_joint.M_eff, places=12)
        self.assertAlmostEqual(s_ab.E, s_joint.E, places=12)
        for a, b in zip(s_ab.K, s_joint.K):
            self.assertAlmostEqual(a, b, delta=1e-10 * max(1.0, abs(b)))

    def test_scene_a_scene_b_m6_and_l19_mixed_strength(self):
        """Scene A vs Scene B widening, M=6 Gaussian recovery, and L19 mixed-strength stability."""
        near = [scalar(5.5, 1.0, 0.1, 1e-6), scalar(5.6, 1.0, 0.1, 1e-6)]
        far = [scalar(5.0, 1.0, 0.1, 1e-6), scalar(6.0, 1.0, 0.1, 1e-6)]
        six = [scalar(5.5 + 0.02 * (i - 2.5), 1.0, 0.1, 1e-6) for i in range(6)]
        mixed = [scalar(50.0, 10.0, 1.0, 1.0), scalar(5.05, 1.0, 1.0, 1.0)]

        r_a = ours36(near, grid=721)
        r_b = ours36(far, grid=721)
        r_6 = ours36(six, grid=721)
        r_m = ours36(mixed, grid=721)

        lo_a, hi_a = r_a["intervals"][0]
        lo_b, hi_b = r_b["intervals"][0]
        lo_6, hi_6 = r_6["intervals"][0]
        lo_m, hi_m = r_m["intervals"][0]

        self.assertTrue(4.5 < lo_a < 5.5 < hi_a < 6.5)
        self.assertGreater(hi_b - lo_b, 5.0 * (hi_a - lo_a))
        self.assertLess(hi_6 - lo_6, 0.25)
        self.assertGreater(r_m["m_eff"], 1.999)
        self.assertTrue(3.5 < lo_m < 5.0 < hi_m < 7.0)

    def test_over_agreement_l18_floor_and_hilltops_killed(self):
        """L18 floor prevents false rejection on over-agreement; 1D & 2D anti-aligned hilltops killed."""
        over = [scalar(5.0, 1.0, 0.1, 1e-6) for _ in range(4)]
        st = State.from_readings(over, grid=721)
        self.assertGreater(st.p_at_mass(5.002), 0.50)

        # 1D anti-aligned hilltop killed; boundary m = inf kept (never empty)
        hill_1d = [scalar(10.0, -3.0, 1.0, 1.0), scalar(10.0, -3.1, 1.0, 1.0)]
        r1 = ours36(hill_1d)
        self.assertFalse(r1["is_empty"])
        self.assertTrue(math.isinf(r1["point"]))
        for lo, hi in r1["intervals"]:
            self.assertFalse(lo <= 0.305 <= hi)
        self.assertTrue(any(math.isinf(hi) for _, hi in r1["intervals"]))

        # 2D anti-aligned hilltop killed
        r2 = ours36([isotropic([10.0, 0.0], [-10.0, 0.0], 1.0, 1.0)])
        self.assertFalse(r2["is_empty"])
        for lo, hi in r2["intervals"]:
            self.assertFalse(lo <= 1.0 <= hi)

        # Perpendicular 2D -> full ray [0, inf]
        rp = ours36([isotropic([10.0, 0.0], [0.0, 10.0], 1.0, 1.0)])
        self.assertTrue(rp["is_full_ray"])

    def test_l4_swap_l5_lump_l14_common_force_and_known_mass(self):
        """Exact L4 swap equivariance, L5 lumping, L14 common force, and known-mass composition."""
        near = [scalar(5.5, 1.0, 0.1, 1e-6), scalar(5.6, 1.0, 0.1, 1e-6)]
        near_sw = [scalar(1.0, 5.5, 1e-6, 0.1), scalar(1.0, 5.6, 1e-6, 0.1)]
        r1 = ours36(near, grid=721)
        r2 = ours36(near_sw, grid=721)
        self.assertAlmostEqual(r1["m_eff"], r2["m_eff"], places=12)
        lo1, hi1 = r1["intervals"][0]
        lo2, hi2 = r2["intervals"][0]
        self.assertAlmostEqual(lo1, 1.0 / hi2, places=6)
        self.assertAlmostEqual(hi1, 1.0 / lo2, places=6)

        clean6 = State.from_readings([scalar(6.0 + 0.01 * i, 1.0, 0.1, 1e-6) for i in range(6)])
        clean3 = State.from_readings([scalar(3.0 + 0.01 * i, 1.0, 0.1, 1e-6) for i in range(6)])
        single1 = State.from_readings([scalar(5.0, 1.0, 0.1, 1e-6)])

        # L5 lump: 6 + 3 = 9; M=1 + 6 -> [~6, inf]
        rl = lump(clean6, clean3)
        self.assertAlmostEqual(rl["point"], 9.05, delta=0.1)
        lo_l, hi_l = rl["intervals"][0]
        self.assertTrue(8.5 < lo_l < 9.05 < hi_l < 9.6)

        rl_m1 = lump(single1, clean6)
        self.assertTrue(5.5 < rl_m1["intervals"][0][0] < 6.5)
        self.assertTrue(math.isinf(rl_m1["intervals"][0][1]))

        # L14 common_force: 6 || 3 = 2; M=1 || 6 -> [0, ~6]
        rc = common_force(clean6, clean3)
        self.assertAlmostEqual(rc["point"], 2.01, delta=0.05)
        lo_c, hi_c = rc["intervals"][0]
        self.assertTrue(1.7 < lo_c < 2.01 < hi_c < 2.3)

        rc_m1 = common_force(single1, clean6)
        self.assertEqual(rc_m1["intervals"][0][0], 0.0)
        self.assertTrue(5.5 < rc_m1["intervals"][0][1] < 6.5)

        # Known mass composition
        rk_l = lump_known(clean6, 4.0)
        self.assertAlmostEqual(rk_l["point"], 10.025, delta=0.05)
        rk_c = common_force_known(clean6, 3.0)
        self.assertAlmostEqual(rk_c["point"], 2.0, delta=0.05)

    def test_off_grid_high_snr_adaptive_refinement(self):
        """T82 (20)-(21): default 361-point grid must not miss narrow off-grid intervals at high SNR."""
        # Exact midpoint of the 361-point grid (pi/4 + pi/1440) at R = 1e4 and R = 1e8
        phi0 = math.pi / 4.0 + math.pi / 1440.0
        truth = math.tan(phi0)
        for R in (1e4, 1e8):
            r = isotropic([R * math.sin(phi0), 0.0, 0.0], [R * math.cos(phi0), 0.0, 0.0], 1.0, 1.0)
            coarse = ours36([r], grid=361)
            fine = ours36([r], grid=721)
            self.assertFalse(coarse["is_empty"])
            self.assertAlmostEqual(coarse["k_min"], 0.0, delta=1e-9)
            self.assertAlmostEqual(coarse["point"], truth, places=10)
            self.assertEqual(len(coarse["intervals"]), 1)
            lo_c, hi_c = coarse["intervals"][0]
            lo_f, hi_f = fine["intervals"][0]
            self.assertTrue(lo_c <= truth <= hi_c)
            self.assertAlmostEqual(lo_c, lo_f, places=9)
            self.assertAlmostEqual(hi_c, hi_f, places=9)

        # Noisy off-grid 3D strong-signal controls from E20 (L = 100,000)
        errors = ((0.3, -0.2, 0.6), (-0.4, 0.7, 0.1))
        for idx in (35, 180, 287):
            phi = (idx + 0.5) * math.pi / 720.0
            m_true = math.tan(phi)
            F = [errors[0][0] + 100_000.0 * math.sin(phi), errors[0][1], errors[0][2]]
            a = [errors[1][0] + 100_000.0 * math.cos(phi), errors[1][1], errors[1][2]]
            reading = isotropic(F, a, 1.0, 1.0)
            res = ours36([reading], grid=361)
            self.assertFalse(res["is_empty"])
            self.assertTrue(any(lo <= m_true <= hi for lo, hi in res["intervals"]))

        # Verify exact evaluation survives State addition and L4 swap
        r_a = isotropic([1e5 * math.sin(phi0), 0.0, 0.0], [1e5 * math.cos(phi0), 0.0, 0.0], 1.0, 1.0)
        st_sum = State.from_readings([r_a]) + State.from_readings([r_a])
        res_sum = ours36(st_sum)
        res_sw = ours36(st_sum.swapped())
        self.assertFalse(res_sum["is_empty"])
        self.assertAlmostEqual(res_sum["intervals"][0][0], 1.0 / res_sw["intervals"][0][1], places=10)
        self.assertAlmostEqual(res_sum["intervals"][0][1], 1.0 / res_sw["intervals"][0][0], places=10)


if __name__ == "__main__":
    unittest.main()
