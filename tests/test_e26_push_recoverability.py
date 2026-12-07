"""Executable pure-stdlib verification of Proposition E26-4:
Exact four-case informational recoverability of push info `(tau, n)` from carried curves:
1. One common-instrument unshifted curve K(m) recovers tau(theta) == K(theta) + 0.5*K''(theta)
   for ALL rho in (-1, 1), while n remains unrecoverable (identical K at n=3 vs n=300).
2. Re-zeroed curve D(m) = K(m) - k_min destroys tau (S -> S + c*I_2).
3. Mixed-instrument unshifted sum K1 + K2 destroys (tau1, tau2) via (S1 + d*I_2, S2 - d*I_2).
4. Two-body unshifted lumped curve K1 □ K2 destroys (tau1, tau2) via floor shifts and swaps.
"""
import math

from explore.e26_methods import push_weight
from met.ours34 import Reading, isotropic, scalar
from met.ours37e import _analyze_common_geometry, _theta_of_phi, lump_evidence, prepare_evidence


# ---------------------------------------------------------------------------
# Case 1: Unshifted common-instrument K(m) recovers tau(theta) = K + 0.5*K''
#         for EVERY rho in (-1, 1), but CANNOT recover n!
# ---------------------------------------------------------------------------

def test_case1_common_instrument_recovers_tau_not_n():
    for rho in (-0.8, 0.0, 0.8):
        cov = [[0.0] * 6 for _ in range(6)]
        for i in range(3):
            cov[i][i] = 1.0
            cov[i + 3][i + 3] = 1.0
            cov[i][i + 3] = rho
            cov[i + 3][i] = rho
        r = Reading((7.0, -2.0, 3.0), (4.0, 1.5, -1.0), cov)
        ev = prepare_evidence([r])
        g = _analyze_common_geometry(ev)
        assert g["is_common"]
        rf, arc = g["r_f"], g["theta_arc"]

        # Map any arc angle theta back to chart phi via tan(phi) = sin(theta)/(rf * sin(arc - theta))
        def k_of_theta(th):
            phi = math.atan2(math.sin(th), rf * math.sin(arc - th))
            return ev.eval_k(phi)

        # Verify tau(theta) == K(theta) + 0.5 * K''(theta) across interior arc points!
        h = 1e-4
        for frac in (0.15, 0.35, 0.55, 0.80):
            th = frac * arc
            k0 = k_of_theta(th)
            k_pp = (k_of_theta(th + h) - 2.0 * k0 + k_of_theta(th - h)) / (h * h)
            tau_recovered = k0 + 0.5 * k_pp
            tau_exact = g["e_tot"] - k0
            assert abs(tau_recovered - tau_exact) < 1e-5

    # Non-recoverability of n from identical unshifted K(m):
    # Realize the EXACT same Gram matrix (A = 10, B = 0, C = 300) at n = 3 vs n = 300!
    r_n3 = [
        scalar(math.sqrt(10.0), 0.0, 1.0, 1.0),
        scalar(0.0, math.sqrt(300.0), 1.0, 1.0),
        scalar(0.0, 1e-12, 1.0, 1.0),  # 3rd nonzero component
    ]
    r_n300 = (
        [scalar(math.sqrt(10.0 / 150.0), 0.0, 1.0, 1.0) for _ in range(150)]
        + [scalar(0.0, math.sqrt(300.0 / 150.0), 1.0, 1.0) for _ in range(150)]
    )
    ev3 = prepare_evidence(r_n3)
    ev300 = prepare_evidence(r_n300)
    for m in (0.0, 0.5, 1.0, 3.0, 10.0, math.inf):
        assert abs(ev3.eval_k(ev3.angle_of(m)) - ev300.eval_k(ev300.angle_of(m))) < 1e-10
    # Same K(m) and same tau(0) = 300, yet opposite push weights!
    assert push_weight(300.0, 3) == 1.0
    assert push_weight(300.0, 300) == 0.0


# ---------------------------------------------------------------------------
# Case 2: Re-zeroed curve D(m) = K(m) - k_min loses tau (S -> S + c*I_2)
# ---------------------------------------------------------------------------

def test_case2_rezeroed_curve_loses_tau():
    # Base reading: F=(5, 0, 0), a=(1, 0, 0) -> S = [[25, 5], [5, 1]]
    r_base = [isotropic((5.0, 0.0, 0.0), (1.0, 0.0, 0.0), 1.0, 1.0)]
    # Add c*I_2 with c = 100 in orthogonal components -> S_shift = S + 100*I_2
    r_shift = [isotropic((5.0, 10.0, 0.0), (1.0, 0.0, 10.0), 1.0, 1.0)]

    ev_a = prepare_evidence(r_base)
    ev_b = prepare_evidence(r_shift)
    ka, kb = ev_a.extrema()[1], ev_b.extrema()[1]

    # Re-zeroed D(m) is IDENTICAL everywhere, yet tau(m) shifts by +100!
    ga, gb = _analyze_common_geometry(ev_a), _analyze_common_geometry(ev_b)
    for m in (0.0, 0.5, 2.0, 5.0, 20.0, math.inf):
        pa, pb = ev_a.angle_of(m), ev_b.angle_of(m)
        da = ev_a.eval_k(pa) - ka
        db = ev_b.eval_k(pb) - kb
        assert abs(da - db) < 1e-11
        tau_a = ga["e_tot"] - ev_a.eval_k(pa)
        tau_b = gb["e_tot"] - ev_b.eval_k(pb)
        assert abs((tau_b - tau_a) - 100.0) < 1e-10


# ---------------------------------------------------------------------------
# Case 3: Mixed-instrument unshifted sum K1 + K2 loses (tau1, tau2)
# ---------------------------------------------------------------------------

def test_case3_mixed_instrument_unshifted_sum_loses_per_instrument_tau():
    # Instrument 1: sigma_F = 1, sigma_a = 1 (scale s1 = 1)
    # Instrument 2: sigma_F = 2, sigma_a = 1 (scale s2 = 2)
    # Dataset A: Inst 1 has S1 = diag(25, 25) + rank1, Inst 2 has S2 = diag(64, 64) + rank1 (whitened!)
    # Shift delta = 16: move +16*I_2 onto Inst 1 and -16*I_2 off Inst 2!
    # In physical coords: Inst 1 (sF=1, sa=1) adds F_y=sqrt(16), a_z=sqrt(16) -> +16 to K1(m) for ALL m!
    # Inst 2 (sF=2, sa=1) reduces whitened F_y^2/4 and a_z^2 by 16: from (2*8, 8) -> (2*sqrt(48), sqrt(48))!
    r1_A = isotropic((10.0, 5.0, 0.0), (2.0, 0.0, 5.0), 1.0, 1.0)
    r2_A = isotropic((12.0, 16.0, 0.0), (3.0, 0.0, 8.0), 2.0, 1.0)  # whitened orth = (8, 8) -> 64*I_2

    r1_B = isotropic((10.0, math.sqrt(41.0), 0.0), (2.0, 0.0, math.sqrt(41.0)), 1.0, 1.0)  # +16*I_2
    r2_B = isotropic((12.0, 2.0 * math.sqrt(48.0), 0.0), (3.0, 0.0, math.sqrt(48.0)), 2.0, 1.0)  # -16*I_2

    ev_sum_A = prepare_evidence([r1_A, r2_A])
    ev_sum_B = prepare_evidence([r1_B, r2_B])

    # Unshifted summed curve K(m) is IDENTICAL everywhere to machine precision!
    for m in (0.0, 0.5, 1.0, 2.0, 5.0, 15.0, math.inf):
        assert abs(ev_sum_A.eval_k(ev_sum_A.angle_of(m))
                   - ev_sum_B.eval_k(ev_sum_B.angle_of(m))) < 1e-10

    # Yet individual instrument push energies tau1, tau2 shifted by +16 and -16!
    e1A, e2A = prepare_evidence([r1_A]), prepare_evidence([r2_A])
    e1B, e2B = prepare_evidence([r1_B]), prepare_evidence([r2_B])
    g1A, g2A = _analyze_common_geometry(e1A), _analyze_common_geometry(e2A)
    g1B, g2B = _analyze_common_geometry(e1B), _analyze_common_geometry(e2B)
    tau1A = g1A["e_tot"] - e1A.eval_k(e1A.angle_of(2.0))
    tau1B = g1B["e_tot"] - e1B.eval_k(e1B.angle_of(2.0))
    tau2A = g2A["e_tot"] - e2A.eval_k(e2A.angle_of(2.0))
    tau2B = g2B["e_tot"] - e2B.eval_k(e2B.angle_of(2.0))
    assert abs((tau1B - tau1A) - 16.0) < 1e-10
    assert abs((tau2B - tau2A) + 16.0) < 1e-10


# ---------------------------------------------------------------------------
# Case 4: Two-body unshifted lumped curve K1 □ K2 loses (tau1, tau2)
# ---------------------------------------------------------------------------

def test_case4_two_body_lumped_curve_loses_per_body_tau():
    # Pair A vs Pair B: shift +9*I_2 onto Body 1 and -9*I_2 off Body 2!
    # Since (K1 + 9) □ (K2 - 9) == K1 □ K2 identically, the unshifted lumped curve is unchanged
    # while Body 1's tau increases by +9 and Body 2's tau decreases by -9!
    b1_A = prepare_evidence([isotropic((50.0, 0.0, 0.0), (10.0, 0.0, 0.0), 1.0, 1.0)])
    b2_A = prepare_evidence([isotropic((30.0, 5.0, 0.0), (10.0, 0.0, 5.0), 1.0, 1.0)])  # +25*I_2

    b1_B = prepare_evidence([isotropic((50.0, 3.0, 0.0), (10.0, 0.0, 3.0), 1.0, 1.0)])  # +9*I_2
    b2_B = prepare_evidence([isotropic((30.0, 4.0, 0.0), (10.0, 0.0, 4.0), 1.0, 1.0)])  # +16*I_2

    lump_A = lump_evidence(b1_A, b2_A)
    lump_B = lump_evidence(b1_B, b2_B)

    for M in (0.0, 2.0, 6.0, 8.0, 10.0, 20.0):
        assert abs(lump_A.eval_k(lump_A.angle_of(M))
                   - lump_B.eval_k(lump_B.angle_of(M))) < 1e-7

    g1A, g2A = _analyze_common_geometry(b1_A), _analyze_common_geometry(b2_A)
    g1B, g2B = _analyze_common_geometry(b1_B), _analyze_common_geometry(b2_B)
    assert abs((g1B["e_tot"] - g1A["e_tot"]) - 18.0) < 1e-10
    assert abs((g2B["e_tot"] - g2A["e_tot"]) + 18.0) < 1e-10
