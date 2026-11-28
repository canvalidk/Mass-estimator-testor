"""Executable verification suite for E19 (Door B2: Shared-Fluke / Jointly Spherical Class).

Run with:
    python3 -m unittest -v tests/test_e19_door_b_shared_fluke.py

Verifies Theorems E19-1 through E19-4 on exploration branch `explore/e19-door-b-shared-fluke`:
  1. E19-1: Exact 95% coverage of `t_joint` across jointly spherical laws (Gaussian,
            multivariate Cauchy nu=1, multivariate t_3, uniform-on-ball) on mixed
            full-type readings (1D + 2D), vs T45 collapse and per-reading Cauchy EIV
            leverage drop (Wall 4).
  2. E19-2: Sharp assumption-free Scene A lower bound B_low(w0; M, alpha) > 3.8 at M=2
            for every type-safe v >= 1 test; exact quadrature calibration of restricted-
            scale LR_{v >= 1} across M in {2, 3, 4, 6, 10, 20}; Scene A & B intervals.
  3. E19-3: Wall 1 trilemma — fixed-cut F-ratio weak-signal collapse on M=100 noise;
            eta_share*(K - K_min) pure-noise undercoverage; jointly spherical conditional
            LR_line hilltop ghost (p ~ 1.0) and LR_pos keeping T81 boundary m=inf (p=1.0)
            while t_joint rejects m=inf; composite v >= 1 CLR hilltop revival as v -> inf.
  4. E19-4: Participation-ratio effective df M_PR = (sum E_i)^2 / (sum E_i^2 / k_i) —
            deterministic Cauchy-Schwarz bound M_PR <= M_nz and p_PR >= p_tjoint, exact Z,
            0/0-continuity, noise-dilution resistance, L25(b) additive monoid (K, C, S1, S2),
            and explicit L19 mixed-strength agreeing-pair break.
"""
import math
import random
import unittest

from met.ours34 import Reading, scalar

from explore.e19_shared_fluke import (
    ParticipationState,
    calibrate_lr_v_ge_1,
    composite_v_clr_p,
    eta_share_weighted_stat,
    fixed_cut_f_ratio,
    floor_pr_p_value,
    interval_for_boundary_rule,
    joint_spherical_clr_p,
    lr_v_ge_1_boundary,
    lr_v_ge_1_sup_size,
    m_pr_from_wrs,
    ours34_boundary,
    sample_joint_spherical_readings,
    scene_a_lower_bound,
    t45_p_value,
    t_crit_two_sided,
    t_joint_p_value,
    t_pr_p_value,
    whitened_reading,
)


class TestE19DoorBSharedFluke(unittest.TestCase):
    def test_e19_1_jointly_spherical_exact_coverage_and_wall4_control(self):
        """E19-1 & Wall 4: t_joint holds exact 95% coverage across W_{joint-sph}
        (multivariate Cauchy, multivariate t_3, uniform-on-ball) on mixed 1D+2D readings,
        while T45 collapses under shared heavy tails and t_joint drops below 95% under
        independent per-reading Cauchy scales (Herschel-Maxwell boundary).
        """
        specs = [([1.0], 0.5, 0.2), ([2.0, -1.0], 0.4, 0.3), ([0.5, 1.5], 0.3, 0.2)]
        true_m = 3.0
        phi0 = math.atan(true_m)
        n_rep = 2500

        results = {}
        for law in ("gaussian", "multivariate_cauchy", "multivariate_t3", "uniform_ball", "per_reading_cauchy"):
            rng = random.Random(42)
            cov_t45 = cov_tj = cov_pr = 0
            for _ in range(n_rep):
                rs = sample_joint_spherical_readings(true_m, specs, law, rng)
                wrs = [whitened_reading(r) for r in rs]
                p_45 = t45_p_value(wrs, phi0)
                p_tj = t_joint_p_value(wrs, phi0)
                p_pr = t_pr_p_value(wrs, phi0)
                # Deterministic pointwise dominance: p_PR >= p_tjoint
                self.assertGreaterEqual(p_pr + 1e-12, p_tj)
                if p_45 > 0.05:
                    cov_t45 += 1
                if p_tj > 0.05:
                    cov_tj += 1
                if p_pr > 0.05:
                    cov_pr += 1
            results[law] = (cov_t45 / n_rep, cov_tj / n_rep, cov_pr / n_rep)

        # Exact 95% coverage (+/- 0.015 MC tol) across all jointly spherical laws
        for law in ("gaussian", "multivariate_cauchy", "multivariate_t3", "uniform_ball"):
            _, cov_tj, cov_pr = results[law]
            self.assertAlmostEqual(cov_tj, 0.95, delta=0.015, msg=f"{law}: t_joint={cov_tj}")
            self.assertGreaterEqual(cov_pr, 0.945, msg=f"{law}: t_PR={cov_pr}")

        # T45 breaks severely under shared multivariate Cauchy
        self.assertLess(results["multivariate_cauchy"][0], 0.75)

        # Wall 4: independent per-reading Cauchy breaks t_joint below 95%
        self.assertLess(results["per_reading_cauchy"][1], 0.94)

    def test_e19_2_scene_a_lower_bound_and_exact_lr_v_ge_1(self):
        """E19-2 (Wall 2): Assumption-free sharp lower bound B_low > 3.8 at M=2, w0=sqrt(0.5);
        exact quadrature calibration of restricted-scale LR_{v>=1} across M;
        ours34 beats exact LR_{v>=1} on Scene A and hits exact 1.96 by M=6.
        """
        b_low_2, v_star_2 = scene_a_lower_bound(math.sqrt(0.5), 2, 0.05)
        self.assertGreater(b_low_2, 3.80)
        self.assertGreater(v_star_2, 10.0)

        # Verify monotonicity and exact calibration across M
        prev_b_low = math.inf
        for M in (2, 3, 4, 6, 10, 20):
            w0 = math.sqrt(0.5 * (M - 1))
            b_low, _ = scene_a_lower_bound(w0, M, 0.05)
            b_34 = ours34_boundary(w0, M, 0.05)
            c_lr = calibrate_lr_v_ge_1(M, 0.05)
            p_sup, _ = lr_v_ge_1_sup_size(c_lr, M)
            b_lr = lr_v_ge_1_boundary(w0, M, c_lr)

            self.assertLessEqual(b_low, prev_b_low + 1e-9)
            prev_b_low = b_low
            self.assertAlmostEqual(p_sup, 0.05, delta=1e-3)
            # Every type-safe rule must exceed B_low
            self.assertGreaterEqual(b_34, b_low - 1e-6)
            self.assertGreaterEqual(b_lr, b_low - 1e-6)
            # ours34 is tighter than exact LR_{v>=1} on Scene A at every tested M
            self.assertLess(b_34, b_lr)

        # By M=6, ours34 already recovers the exact Gaussian floor 1.960
        self.assertAlmostEqual(ours34_boundary(math.sqrt(2.5), 6, 0.05), 1.959964, places=4)

        # Scene A (5.5, 5.6 +/- 0.1) and Scene B (5.0, 6.0 +/- 0.1) intervals
        near = [scalar(5.5, 1.0, 0.1, 1e-6), scalar(5.6, 1.0, 0.1, 1e-6)]
        far = [scalar(5.0, 1.0, 0.1, 1e-6), scalar(6.0, 1.0, 0.1, 1e-6)]
        c_lr_2 = calibrate_lr_v_ge_1(2, 0.05)
        grid = [0.02 * i for i in range(1, 700)]
        iv_t45_a = interval_for_boundary_rule(near, lambda W, M: 1.95996398454, grid)
        iv_34_a = interval_for_boundary_rule(near, lambda W, M: ours34_boundary(W, M, 0.05), grid)
        iv_lr_a = interval_for_boundary_rule(near, lambda W, M: lr_v_ge_1_boundary(W, M, c_lr_2), grid)
        w_t45 = iv_t45_a[1] - iv_t45_a[0]
        w_34 = iv_34_a[1] - iv_34_a[0]
        w_lr = iv_lr_a[1] - iv_lr_a[0]
        self.assertLess(w_t45, 0.35)
        self.assertGreater(w_34, 1.1)
        self.assertGreater(w_lr, w_34)

        # On Scene B (5.0, 6.0), both ours34 and LR_{v>=1} widen dramatically beyond T45
        iv_t45_b = interval_for_boundary_rule(far, lambda W, M: 1.95996398454, grid)
        iv_34_b = interval_for_boundary_rule(far, lambda W, M: ours34_boundary(W, M, 0.05), grid)
        self.assertLess(iv_t45_b[1] - iv_t45_b[0], 0.35)
        self.assertGreater(iv_34_b[1] - iv_34_b[0], 10.0)

    def test_e19_3_wall1_hilltop_weak_signal_disagreement_trilemma(self):
        """E19-3 (Wall 1):
        (a) Fixed-cut F-ratio collapses on M=100 pure noise.
        (b) Single reliability weight eta_share*(K - K_min) undercovers on M=20 pure noise.
        (c) Jointly spherical conditional LR_line revives the hilltop ghost (p ~ 1.0);
            LR_pos keeps T81 boundary m=inf (p=1.0) where t_joint rejects it, yet still
            leaves hilltop p ~ 0.50 at M=2.
        (d) Composite v >= 1 CLR given U alone kills hilltops at v=1 (p < 0.01) but
            revives them as v -> inf (p -> 1.0 on line, p > 0.5 on positive).
        """
        # (a) Fixed-cut F-ratio collapses on M=100 pure noise
        rng = random.Random(7)
        noise100 = [([0.0], 1.0, 1.0) for _ in range(100)]
        cov_F = 0
        n_f = 60
        for _ in range(n_f):
            rs = sample_joint_spherical_readings(1.0, noise100, "gaussian", rng)
            wrs = [whitened_reading(r) for r in rs]
            _, pF = fixed_cut_f_ratio(wrs, math.atan(1.0), domain="line")
            if pF > 0.05:
                cov_F += 1
        self.assertLess(cov_F / n_f, 0.55)

        # (b) eta_share * (K - K_min) undercovers at chi2_1(0.95) = 3.841 on M=20 pure noise
        rng = random.Random(11)
        noise20 = [([0.0], 1.0, 1.0) for _ in range(20)]
        n_eta = 300
        kept_eta = 0
        for _ in range(n_eta):
            rs = sample_joint_spherical_readings(1.0, noise20, "gaussian", rng)
            wrs = [whitened_reading(r) for r in rs]
            st, _ = eta_share_weighted_stat(wrs, math.atan(1.0))
            if st <= 3.8414588:
                kept_eta += 1
        self.assertLess(kept_eta / n_eta, 0.82)

        # (c) Jointly spherical CLR on anti-aligned hilltop (10,-3)&(10,-3.1) at m=0.305
        hill = [scalar(10.0, -3.0, 1.0, 1.0), scalar(10.0, -3.1, 1.0, 1.0)]
        wrs_hill = [whitened_reading(r) for r in hill]
        phi_hill = math.atan(0.305)
        p_line, _ = joint_spherical_clr_p(wrs_hill, phi_hill, domain="line", n_mc=500, seed=1)
        p_pos, _ = joint_spherical_clr_p(wrs_hill, phi_hill, domain="positive", n_mc=500, seed=1)
        p_inf, _ = joint_spherical_clr_p(wrs_hill, 0.5 * math.pi, domain="positive", n_mc=500, seed=1)
        p_tj_inf = t_joint_p_value(wrs_hill, 0.5 * math.pi)

        self.assertGreater(p_line, 0.98)       # hilltop ghost revived on line
        self.assertGreater(p_pos, 0.40)        # still cannot reject hilltop on positive at M=2
        self.assertAlmostEqual(p_inf, 1.0, places=6)  # LR_pos keeps T81 boundary m=inf
        self.assertLess(p_tj_inf, 0.05)        # t_joint rejects T81 boundary m=inf

        # (d) Composite v >= 1 CLR given U alone: kills hilltop at v=1, revives as v -> inf
        sup_line, by_v_line, _ = composite_v_clr_p(
            wrs_hill, phi_hill, v_values=(1.0, 100.0, 10000.0), domain="line", n_mc=300, seed=1
        )
        sup_pos, by_v_pos, _ = composite_v_clr_p(
            wrs_hill, phi_hill, v_values=(1.0, 100.0, 10000.0), domain="positive", n_mc=300, seed=1
        )
        self.assertLess(by_v_line[1.0], 0.02)
        self.assertGreater(sup_line, 0.95)
        self.assertLess(by_v_pos[1.0], 0.02)
        self.assertGreater(sup_pos, 0.45)

    def test_e19_4_participation_ratio_m_pr_properties_and_l19_break(self):
        """E19-4 (Wall 3): M_PR satisfies deterministic Cauchy-Schwarz M_PR <= M_nz,
        exact Z, 0/0-continuity, noise-dilution resistance, and L25(b) additive monoid
        combination, but breaks under L19 mixed-strength agreeing pairs.
        """
        near = [scalar(5.5, 1.0, 0.1, 1e-6), scalar(5.6, 1.0, 0.1, 1e-6)]
        far = [scalar(5.0, 1.0, 0.1, 1e-6), scalar(6.0, 1.0, 0.1, 1e-6)]
        zero_r = scalar(0.0, 0.0, 0.1, 0.1)

        # Exact Z: exact 0/0 reading changes nothing
        mpr_near = m_pr_from_wrs([whitened_reading(r) for r in near])
        mpr_near_z = m_pr_from_wrs([whitened_reading(r) for r in near + [zero_r, zero_r]])
        self.assertAlmostEqual(mpr_near, mpr_near_z, places=12)

        # 0/0-continuity: 20 near-zero readings of size 1e-9 barely change M_PR
        near_eps = near + [scalar(1e-9, 1e-9, 0.1, 0.1) for _ in range(20)]
        mpr_eps = m_pr_from_wrs([whitened_reading(r) for r in near_eps])
        self.assertAlmostEqual(mpr_near, mpr_eps, places=6)

        # Noise-dilution resistance: Scene B + 40 pure-noise readings keeps M_PR ~ 2.0
        rng = random.Random(99)
        far_noise = far + [scalar(rng.gauss(0.0, 0.1), rng.gauss(0.0, 0.1), 0.1, 0.1) for _ in range(40)]
        mpr_far_noise = m_pr_from_wrs([whitened_reading(r) for r in far_noise])
        self.assertLess(mpr_far_noise, 2.05)

        # L25(b) fixed-size additive monoid: combine(A, B) == from_readings(A + B)
        phi_grid = tuple(0.1 * i for i in range(1, 15))
        s_a = ParticipationState.from_readings(near, phi_grid)
        s_b = ParticipationState.from_readings(far, phi_grid)
        s_ab = s_a.combine(s_b)
        s_joint = ParticipationState.from_readings(near + far, phi_grid)
        for ka, kj in zip(s_ab.K, s_joint.K):
            self.assertAlmostEqual(ka, kj, places=11)
        for ca, cj in zip(s_ab.C, s_joint.C):
            self.assertAlmostEqual(ca, cj, places=11)
        self.assertAlmostEqual(s_ab.S1, s_joint.S1, places=11)
        self.assertAlmostEqual(s_ab.S2, s_joint.S2, places=11)
        self.assertAlmostEqual(s_ab.m_pr, s_joint.m_pr, places=11)

        # Deterministic Cauchy-Schwarz bound M_PR <= M_nz on random multi-dim readings
        rng = random.Random(123)
        specs = [([1.0], 0.5, 0.2), ([2.0, -1.0], 0.4, 0.3), ([0.5, 1.5, -0.5], 0.3, 0.2)]
        for _ in range(50):
            rs = sample_joint_spherical_readings(2.5, specs, "multivariate_cauchy", rng)
            wrs = [whitened_reading(r) for r in rs]
            m_nz = sum(wr.k for wr in wrs if wr.E > 0.0)
            self.assertLessEqual(m_pr_from_wrs(wrs), m_nz + 1e-12)

        # L19 mixed-strength agreeing-pair break: (50, 10) + (5.05, 1)
        mixed = [scalar(50.0, 10.0, 1.0, 1.0), scalar(5.05, 1.0, 1.0, 1.0)]
        wrs_mix = [whitened_reading(r) for r in mixed]
        mpr_mix = m_pr_from_wrs(wrs_mix)
        self.assertLess(mpr_mix, 1.05)
        self.assertGreater(t_crit_two_sided(mpr_mix - 1.0, 0.05), 1e9)
        # At m=1.0 (5x off true mass ~5.0), t_joint rejects cleanly while t_PR/floor_PR keep it
        self.assertLess(t_joint_p_value(wrs_mix, math.atan(1.0)), 0.005)
        self.assertGreater(t_pr_p_value(wrs_mix, math.atan(1.0)), 0.50)
        self.assertGreater(floor_pr_p_value(wrs_mix, math.atan(1.0)), 0.50)

    def test_e19_6_zero_hitting_fixed_cut_eta_power_wall(self):
        """E19-6: Zero-hitting fixed-cut family eta_share^p * (K - K_min) <= 3.841 and
        eta_share^p * F <= F_{1, M-1, 0.95}:
        - Works at large M (M=40, p>=4 holds <= 0.05 across all Delta).
        - Hits a hard pure-noise wall at small M: at M=2 scale-invariant stays near ~0.10
          (2x nominal 0.05) for every p in {1, 2, 4, 6}, because F > 161.4 already forces
          eta_share > 0.994; at M=4 even p=6 exceeds 0.12.
        """
        from explore.e19_shared_fluke import eval_zero_hitting_eta_power_1instr

        deltas = (0.0, 0.5, 2.0, 10.0, 50.0, 200.0)
        _, sph_m2 = eval_zero_hitting_eta_power_1instr(2, (0.0,), p_list=(1, 2, 4, 6), n_rep=2500, seed=42)
        for p in (1, 2, 4, 6):
            self.assertGreater(sph_m2[p][0], 0.085, msg=f"M=2 p={p}: {sph_m2[p]}")

        _, sph_m4 = eval_zero_hitting_eta_power_1instr(4, (0.0,), p_list=(1, 6), n_rep=2000, seed=42)
        self.assertGreater(sph_m4[1][0], 0.18)
        self.assertGreater(sph_m4[6][0], 0.11)

        v1_m40, sph_m40 = eval_zero_hitting_eta_power_1instr(40, deltas, p_list=(1, 4), n_rep=1500, seed=42)
        self.assertGreater(v1_m40[1][0], 0.20)
        self.assertLessEqual(v1_m40[4][0], 0.055)
        self.assertLessEqual(sph_m40[4][0], 0.055)

    def test_e19_7_unconditional_r_hill_hilltop_killer_and_boundary_safety(self):
        """E19-7: Unconditional shared-fluke pivot R_hill = K(phi) / (E - K(phi)) <=_{st} F_{M, M}
        is exact F_{M, M} at Delta = 0 across all of W_{joint-sph} on the full type,
        independent of t_joint, kills anti-aligned hilltops even at M=2 (p_hill = 2.1e-5),
        and with one-sided boundary score keeps T81's boundary minimum m=inf (p=1.0).
        """
        from explore.e19_shared_fluke import combined_unconditional_hilltop_p

        hill = [scalar(10.0, -3.0, 1.0, 1.0), scalar(10.0, -3.1, 1.0, 1.0)]
        wrs_h = [whitened_reading(r) for r in hill]

        # Kills anti-aligned hilltop at M=2 even under unknown scale v > 0
        p_eff_h, p_tj_h, p_hl_h = combined_unconditional_hilltop_p(wrs_h, math.atan(0.305))
        self.assertGreater(p_tj_h, 0.99)
        self.assertLess(p_hl_h, 1e-4)
        self.assertLess(p_eff_h, 1e-3)

        # One-sided boundary score keeps T81's boundary minimum m = inf (never empty)
        p_eff_inf, p_tj_inf, p_hl_inf = combined_unconditional_hilltop_p(wrs_h, 0.5 * math.pi, boundary_safe=True)
        self.assertAlmostEqual(p_tj_inf, 1.0, places=12)
        self.assertGreater(p_hl_inf, 0.80)
        self.assertAlmostEqual(p_eff_inf, 1.0, places=6)

        # Full-type exact >= 95% coverage across pure noise and signal on W_{joint-sph}
        true_m = 3.0
        phi0 = math.atan(true_m)
        for delta_scale in (0.0, 2.0):
            specs = [
                ([delta_scale * 1.0], 0.5, 0.2),
                ([delta_scale * 2.0, -delta_scale * 1.0], 0.4, 0.3),
                ([delta_scale * 0.5, delta_scale * 1.5], 0.3, 0.2),
            ]
            for law in ("gaussian", "multivariate_cauchy", "uniform_ball"):
                rng = random.Random(42)
                n_rep = 1500
                kept = 0
                for _ in range(n_rep):
                    rs = sample_joint_spherical_readings(true_m, specs, law, rng)
                    wrs = [whitened_reading(r) for r in rs]
                    pe, _, _ = combined_unconditional_hilltop_p(wrs, phi0)
                    if pe > 0.05:
                        kept += 1
                cov = kept / n_rep
                self.assertGreaterEqual(cov, 0.935, msg=f"scale={delta_scale} {law}: cov={cov}")

    def test_e19_8_pareto_frontier_and_lambda_line_blowup(self):
        """E19-8: Unconditional Lambda_line calibrated at Delta=0 blows up strong-signal width
        with M (2.0x at M=2 to >3.2x at M=100); on the exact (p_t, p_hill) Pareto frontier
        (1 - w)(1 - h) = 1 - alpha, Tippett is +14.1%, Sidak(0.005) is +2.2%, Fisher is +33.9%.
        """
        from explore.e19_shared_fluke import exact_lambda_line_q95, inv_norm_cdf

        _, _, _, r2 = exact_lambda_line_q95(2, n_rep=6000, seed=42)
        _, _, _, r40 = exact_lambda_line_q95(40, n_rep=4000, seed=42)
        self.assertGreater(r2, 1.9)
        self.assertGreater(r40, 2.7)

        z_nom = inv_norm_cdf(0.975)
        z_tip = inv_norm_cdf(1.0 - 0.5 * (1.0 - math.sqrt(0.95)))
        z_sid = inv_norm_cdf(1.0 - 0.5 * (1.0 - 0.95 / 0.995))
        z_fish = inv_norm_cdf(1.0 - 0.5 * math.exp(-9.487729036781154 / 2.0))
        self.assertAlmostEqual(z_tip / z_nom, 1.141, delta=0.005)
        self.assertAlmostEqual(z_sid / z_nom, 1.022, delta=0.005)
        self.assertAlmostEqual(z_fish / z_nom, 1.339, delta=0.005)


if __name__ == "__main__":
    unittest.main()
