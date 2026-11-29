"""Adversarial stress-test suite for the strictly type-correct Door B2 probe (`explore/e19_probe.py`).

Run with:
    python3 -m unittest -v tests/test_e19_probe.py
"""
import math
import random
import unittest

from met.ours34 import Reading, scalar

from explore.e19_probe import DoorB2State, lump_door_b2, probe_door_b2
from explore.e19_shared_fluke import sample_joint_spherical_readings


class TestE19DoorB2Probe(unittest.TestCase):
    def test_single_scalar_honest_full_ray(self):
        """M = 1 scalar reading has 0 df on unknown fluke v >= 1 -> strictly [0, inf] (no cheat)."""
        res = probe_door_b2([scalar(5.5, 1.0, 0.1, 1e-6)])
        self.assertTrue(res["is_full_ray"])
        self.assertAlmostEqual(res["point"], 5.5, delta=0.05)

    def test_exact_zero_identity_and_additive_monoid(self):
        """Exact 0/0 reading is the exact Z identity; L25(b) state combines additively."""
        near = [scalar(5.5, 1.0, 0.1, 1e-6), scalar(5.6, 1.0, 0.1, 1e-6)]
        far = [scalar(5.0, 1.0, 0.1, 1e-6), scalar(6.0, 1.0, 0.1, 1e-6)]
        z = scalar(0.0, 0.0, 0.1, 0.1)

        s_near = DoorB2State.from_readings(near)
        s_near_z = DoorB2State.from_readings(near + [z, z])
        self.assertEqual(s_near.M_nz, s_near_z.M_nz)
        self.assertAlmostEqual(s_near.E, s_near_z.E, places=12)
        for a, b in zip(s_near.K, s_near_z.K):
            self.assertAlmostEqual(a, b, places=12)

        s_ab = s_near.combine(DoorB2State.from_readings(far))
        s_joint = DoorB2State.from_readings(near + far)
        self.assertEqual(s_ab.M_nz, s_joint.M_nz)
        self.assertAlmostEqual(s_ab.E, s_joint.E, places=12)
        for a, b in zip(s_ab.K, s_joint.K):
            self.assertAlmostEqual(a, b, delta=1e-10 * max(1.0, abs(b)))

    def test_scene_a_vs_scene_b_and_m6_recovery(self):
        """M=2 agreeing tightens strictly from M=1's [0, inf]; M=2 disagreeing widens;
        M=6 agreeing snaps down near the Gaussian floor.
        """
        near = [scalar(5.5, 1.0, 0.1, 1e-6), scalar(5.6, 1.0, 0.1, 1e-6)]
        far = [scalar(5.0, 1.0, 0.1, 1e-6), scalar(6.0, 1.0, 0.1, 1e-6)]
        six_agree = [scalar(5.5 + 0.02 * (i - 2.5), 1.0, 0.1, 1e-6) for i in range(6)]

        r_a = probe_door_b2(near, hill_mode="sidak", alpha_hill=0.005, n_grid=721)
        r_b = probe_door_b2(far, hill_mode="sidak", alpha_hill=0.005, n_grid=721)
        r_6 = probe_door_b2(six_agree, hill_mode="sidak", alpha_hill=0.005, n_grid=721)

        self.assertEqual(len(r_a["intervals"]), 1)
        lo_a, hi_a = r_a["intervals"][0]
        self.assertTrue(4.5 < lo_a < 5.5 < hi_a < 6.5)

        lo_b, hi_b = r_b["intervals"][0]
        self.assertGreater(hi_b - lo_b, 5.0 * (hi_a - lo_a))

        lo_6, hi_6 = r_6["intervals"][0]
        self.assertLess(hi_6 - lo_6, 0.25)

    def test_over_agreement_l18_floor(self):
        """Over-agreeing readings (tiny residual) do not falsely reject a 0.02 sigma offset (L18)."""
        # 4 identical readings at m = 5.0 with sigma_F = 0.1 -> residual K_min = 0
        # At m = 5.002 (0.04 sigma shift on mean), L18 Gaussian floor must keep it!
        over = [scalar(5.0, 1.0, 0.1, 1e-6) for _ in range(4)]
        st = DoorB2State.from_readings(over, n_grid=721)
        p_near = st.p_at_phi(math.atan(5.002), alpha=0.05, hill_mode="tippett")
        self.assertGreater(p_near, 0.50)

    def test_anti_aligned_hilltops_killed_and_never_empty(self):
        """Both scalar (10,-3)&(10,-3.1) and 2D (10,0),(-10,0) anti-aligned hilltops are
        killed cleanly, while boundary m* = inf is kept (never empty, R-2026-11-24-4).
        """
        hill_1d = [scalar(10.0, -3.0, 1.0, 1.0), scalar(10.0, -3.1, 1.0, 1.0)]
        r1 = probe_door_b2(hill_1d, hill_mode="tippett")
        self.assertFalse(r1["is_empty"])
        self.assertTrue(math.isinf(r1["point"]))
        # Hilltop m = 0.305 must NOT be in any kept interval
        for lo, hi in r1["intervals"]:
            self.assertFalse(lo <= 0.305 <= hi, msg=f"1D hilltop leaked into [{lo}, {hi}]")
        # Boundary m = inf MUST be kept
        self.assertTrue(any(math.isinf(hi) for _, hi in r1["intervals"]))

        # 2D anti-aligned: F=(10,0), a=(-10,0)
        cov2 = [[1.0 if i == j else 0.0 for j in range(4)] for i in range(4)]
        hill_2d = [Reading([10.0, 0.0], [-10.0, 0.0], cov2)]
        r2 = probe_door_b2(hill_2d, hill_mode="tippett")
        self.assertFalse(r2["is_empty"])
        for lo, hi in r2["intervals"]:
            self.assertFalse(lo <= 1.0 <= hi, msg=f"2D hilltop leaked into [{lo}, {hi}]")

    def test_perpendicular_2d_readings_behavior(self):
        """Perpendicular 2D reading F=(10,0), a=(0,10): K(phi) is constant = 100 across all phi,
        E = 200, so R_hill = 100/100 = 1.0 and S = 0 -> full ray [0, inf] (no mass information!).
        """
        cov2 = [[1.0 if i == j else 0.0 for j in range(4)] for i in range(4)]
        perp = [Reading([10.0, 0.0], [0.0, 10.0], cov2)]
        res = probe_door_b2(perp, hill_mode="tippett")
        self.assertTrue(res["is_full_ray"])

    def test_two_body_lumping_clean_m1_and_discordant(self):
        """Two-body lumping (L5) directly from carried state:
        - Clean (5) + Clean (10) -> tight around 15
        - M=1 ([0, inf]) + Clean (10) -> bounded below near 10, unbounded above ([~10, inf])
        - Discordant (5, 6) + Clean (10) -> widens around 15.5
        """
        clean5 = DoorB2State.from_readings([scalar(5.0 + 0.01 * i, 1.0, 0.1, 1e-6) for i in range(6)], n_grid=361)
        clean10 = DoorB2State.from_readings([scalar(10.0 + 0.01 * i, 1.0, 0.1, 1e-6) for i in range(6)], n_grid=361)
        single1 = DoorB2State.from_readings([scalar(3.0, 1.0, 0.1, 1e-6)], n_grid=361)
        disc = DoorB2State.from_readings([scalar(5.0, 1.0, 0.1, 1e-6), scalar(6.0, 1.0, 0.1, 1e-6)], n_grid=361)

        r_cc = lump_door_b2(clean5, clean10, hill_mode="sidak", alpha_hill=0.005)
        self.assertAlmostEqual(r_cc["point"], 15.05, delta=0.2)
        lo_cc, hi_cc = r_cc["intervals"][0]
        self.assertTrue(14.0 < lo_cc < 15.05 < hi_cc < 16.5)

        r_m1 = lump_door_b2(single1, clean10, hill_mode="sidak", alpha_hill=0.005)
        self.assertEqual(len(r_m1["intervals"]), 1)
        lo_m1, hi_m1 = r_m1["intervals"][0]
        self.assertGreater(lo_m1, 9.0)
        self.assertLess(lo_m1, 10.5)
        self.assertTrue(math.isinf(hi_m1))

        r_dc = lump_door_b2(disc, clean10, hill_mode="sidak", alpha_hill=0.005)
        lo_dc, hi_dc = r_dc["intervals"][0]
        self.assertGreater(hi_dc - lo_dc, 3.0 * (hi_cc - lo_cc))

    def test_zero_continuity_and_mixed_strength_l19_stability(self):
        """E19-9: Saturating additive M_eff (c_sat=1.0) eliminates the 0/0 jump on
        Scene A + 20*(1e-9, 1e-9) while staying tight on L19 mixed-strength agreeing pairs
        (50, 10) + (5.05, 1) (unlike M_PR in E19-4).
        """
        near = [scalar(5.5, 1.0, 0.1, 1e-6), scalar(5.6, 1.0, 0.1, 1e-6)]
        near_eps = near + [scalar(1e-9, 1e-9, 0.1, 0.1) for _ in range(20)]
        r_a = probe_door_b2(near, hill_mode="sidak", alpha_hill=0.005, n_grid=721)
        r_eps = probe_door_b2(near_eps, hill_mode="sidak", alpha_hill=0.005, n_grid=721)
        self.assertAlmostEqual(r_a["state"].M_eff, r_eps["state"].M_eff, places=6)
        self.assertEqual(r_a["intervals"], r_eps["intervals"])

        mixed = [scalar(50.0, 10.0, 1.0, 1.0), scalar(5.05, 1.0, 1.0, 1.0)]
        r_mix = probe_door_b2(mixed, hill_mode="sidak", alpha_hill=0.005, n_grid=721)
        self.assertGreater(r_mix["state"].M_eff, 1.95)
        self.assertEqual(len(r_mix["intervals"]), 1)
        lo_m, hi_m = r_mix["intervals"][0]
        self.assertTrue(3.5 < lo_m < 5.0 < hi_m < 7.0)

    def test_l4_swap_equivariance_and_l14_common_force(self):
        """E19-10: Exact L4 swap equivariance (m -> 1/m) and L14 common-force harmonic dual
        (1/M = 1/m1 + 1/m2), including M=1 ([0, inf]) + Clean 10 -> [0, ~10] upper bound.
        """
        from explore.e19_probe import common_force_door_b2

        near = [scalar(5.5, 1.0, 0.1, 1e-6), scalar(5.6, 1.0, 0.1, 1e-6)]
        near_sw = [scalar(1.0, 5.5, 1e-6, 0.1), scalar(1.0, 5.6, 1e-6, 0.1)]
        r1 = probe_door_b2(near, n_grid=721)
        r2 = probe_door_b2(near_sw, n_grid=721)
        self.assertAlmostEqual(r1["state"].M_eff, r2["state"].M_eff, places=12)
        lo1, hi1 = r1["intervals"][0]
        lo2, hi2 = r2["intervals"][0]
        self.assertAlmostEqual(lo1, 1.0 / hi2, places=6)
        self.assertAlmostEqual(hi1, 1.0 / lo2, places=6)

        # L14 common-force: Clean 6 || Clean 3 -> harmonic sum = 2.0
        clean6 = DoorB2State.from_readings([scalar(6.0 + 0.01 * i, 1.0, 0.1, 1e-6) for i in range(6)], n_grid=361)
        clean3 = DoorB2State.from_readings([scalar(3.0 + 0.01 * i, 1.0, 0.1, 1e-6) for i in range(6)], n_grid=361)
        single1 = DoorB2State.from_readings([scalar(5.0, 1.0, 0.1, 1e-6)], n_grid=361)

        rc = common_force_door_b2(clean6, clean3)
        self.assertAlmostEqual(rc["point"], 2.01, delta=0.05)
        lo_c, hi_c = rc["intervals"][0]
        self.assertTrue(1.7 < lo_c < 2.01 < hi_c < 2.3)

        # M=1 ([0, inf]) || Clean 6 -> bounded ABOVE near 6, unbounded below to 0: [0, ~6]
        rc_m1 = common_force_door_b2(single1, clean6)
        self.assertEqual(len(rc_m1["intervals"]), 1)
        lo_m1, hi_m1 = rc_m1["intervals"][0]
        self.assertEqual(lo_m1, 0.0)
        self.assertTrue(5.5 < hi_m1 < 6.5)

    def test_single_3d_vector_reading_uses_alignment_fluke(self):
        """In 3D (k = 3), a single vector reading already has k - 1 = 2 alignment directions
        (M_eff = 3.0), returning a tight finite set when aligned and widening when misaligned.
        """
        cov3 = [[0.01 if i == j else 0.0 for j in range(6)] for i in range(6)]
        r_al = probe_door_b2([Reading([10.0, 0.0, 0.0], [2.0, 0.01, -0.01], cov3)], n_grid=721)
        r_mis = probe_door_b2([Reading([10.0, 0.0, 0.0], [2.0, 0.5, -0.5], cov3)], n_grid=721)

        self.assertAlmostEqual(r_al["state"].M_eff, 3.0, places=5)
        self.assertFalse(r_al["is_full_ray"])
        self.assertEqual(len(r_al["intervals"]), 1)
        lo_a, hi_a = r_al["intervals"][0]
        self.assertTrue(4.3 < lo_a < 5.0 < hi_a < 5.8)

        # Misaligned 3D reading widens dramatically from the misalignment fluke
        max_hi_mis = max(hi for _, hi in r_mis["intervals"])
        self.assertGreater(max_hi_mis, 50.0)


if __name__ == "__main__":
    unittest.main()
