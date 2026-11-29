"""E19 Door B2 Probe: Strictly Type-Correct Shared-Fluke Estimator (Left-Wall Walk).

Exploration branch `explore/e19-door-b-shared-fluke`. NOT the definition; nothing in
`definition/`, `problems/`, `rulings.md`, or `met/` is modified.

Implements the strictly type-correct Door B2 equation assembled from E19-1 through E19-8:
  - Fixed-size additive monoid state (L25(b)): (K(phi), S(phi), C(phi), E, M_nz),
    with exact 0/0 identity (0, 0, 0, 0, 0).
  - Point (T81): m_hat = argmin_{m in [0, inf]} K(m) on the closed ray [0, inf].
  - Strictly type-correct compatibility set under v >= 1 / W_{joint-sph} (R-2026-11-24-3):
      * At M_nz <= 1: NO cheat — returns [0, inf] (0 df on unknown fluke v >= 1).
      * At M_nz >= 2: keep m iff
            max(p_T45_bsafe(m), p_tjoint_bsafe(m)) > alpha_t   AND   p_hill(m) > alpha_hill
        where (1 - alpha_t)(1 - alpha_hill) = 1 - alpha (default: zero-parameter Tippett
        symmetric split alpha_t = alpha_hill = 1 - sqrt(1 - alpha); optional Sidak split).
        By subset dominance {p_score <= alpha_t} <= {p_tjoint <= alpha_t} and exact
        independence of (t_joint, R_hill), coverage is >= 1 - alpha across ALL Delta >= 0,
        ALL v >= 1, and ALL W_{joint-sph} on the full type.
  - Two-body composition (L5 lumping & L14 common force) directly from carried state.
"""
from dataclasses import dataclass
import math

from met.ours34 import chi2_sf, norm_cdf

from explore.e19_shared_fluke import (
    beta_cosine_sf,
    f_sf,
    whitened_reading,
)


def _t45_bsafe_p(S, C, phi):
    if C <= 0.0:
        return 1.0
    z = abs(S) / math.sqrt(C)
    p2 = 2.0 * (1.0 - norm_cdf(z))
    if phi <= 1e-12:
        return 1.0 if S <= 0.0 else 0.5 * p2
    if phi >= 0.5 * math.pi - 1e-12:
        return 1.0 if S >= 0.0 else 0.5 * p2
    return p2


def _tjoint_bsafe_p(K, S, C, M_eff, phi):
    if M_eff <= 1.0 or C <= 0.0 or K <= 0.0:
        return 1.0
    Z2 = (S * S) / C
    cos2 = min(1.0, max(0.0, Z2 / K))
    p2 = beta_cosine_sf(cos2, M_eff - 1.0)
    if phi <= 1e-12:
        return 1.0 if S <= 0.0 else 0.5 * p2
    if phi >= 0.5 * math.pi - 1e-12:
        return 1.0 if S >= 0.0 else 0.5 * p2
    return p2


def _hill_p(K, E, M_eff):
    if M_eff <= 0.0 or E <= 0.0:
        return 1.0
    U2 = max(0.0, E - K)
    if U2 <= 1e-15:
        return 0.0 if K > 1e-15 else 1.0
    return f_sf(K / U2, M_eff, M_eff)


@dataclass
class DoorB2State:
    """Fixed-size L25(b) additive monoid (K(phi), S(phi), C(phi), E, M_eff) on phi in [0, pi/2].
    Uses saturating additive M_eff = sum_i k_i * E_i / (E_i + c_sat * k_i) <= M_nz (E19-9),
    giving exact Z identity, 0/0-continuity, L19 mixed-strength stability, and deterministic
    >= (1 - alpha) type-safe coverage across all of W_{joint-sph} and v >= 1.
    Set c_sat = 0.0 to recover discrete M_nz.
    """
    phi_grid: tuple
    K: tuple
    S: tuple
    C: tuple
    E: float
    M_eff: float

    @property
    def M_nz(self):
        """Backwards-compatible alias for M_eff."""
        return self.M_eff

    @classmethod
    def from_readings(cls, readings, n_grid=361, m_eff_mode="chi2", c_sat=1.0):
        phi_grid = tuple(0.5 * math.pi * i / (n_grid - 1) for i in range(n_grid))
        wrs = [whitened_reading(r) for r in readings]
        E = sum(wr.E for wr in wrs)
        if m_eff_mode == "chi2":
            M_eff = sum(wr.k * (1.0 - chi2_sf(wr.E, 2 * wr.k)) if wr.E > 0.0 else 0.0 for wr in wrs)
        elif m_eff_mode == "discrete" or c_sat <= 0.0:
            M_eff = float(sum(wr.k for wr in wrs if wr.E > 0.0))
        elif m_eff_mode == "rational":
            M_eff = sum(wr.k * (wr.E / (wr.E + c_sat * wr.k)) if wr.E > 0.0 else 0.0 for wr in wrs)
        else:
            raise ValueError(f"Unknown m_eff_mode: {m_eff_mode}")
        Ks, Ss, Cs = [], [], []
        for phi in phi_grid:
            k_sum = s_sum = c_sum = 0.0
            for wr in wrs:
                ki, si, ci = wr.eval_phi(phi)
                k_sum += ki
                s_sum += si
                c_sum += ci
            Ks.append(k_sum)
            Ss.append(s_sum)
            Cs.append(c_sum)
        return cls(phi_grid, tuple(Ks), tuple(Ss), tuple(Cs), E, M_eff)

    def combine(self, other):
        if self.phi_grid != other.phi_grid:
            raise ValueError("phi_grid mismatch")
        return DoorB2State(
            self.phi_grid,
            tuple(a + b for a, b in zip(self.K, other.K)),
            tuple(a + b for a, b in zip(self.S, other.S)),
            tuple(a + b for a, b in zip(self.C, other.C)),
            self.E + other.E,
            self.M_eff + other.M_eff,
        )

    def swapped(self):
        """Exact L4 swap dual (F <-> a, m -> 1/m, phi -> pi/2 - phi):
        reverses K, C, negates reversed S, preserves E and M_eff identically.
        """
        return DoorB2State(
            self.phi_grid,
            tuple(reversed(self.K)),
            tuple(-s for s in reversed(self.S)),
            tuple(reversed(self.C)),
            self.E,
            self.M_eff,
        )

    def _hill_split(self, alpha, hill_mode, alpha_hill):
        if hill_mode == "asymptotic":
            a_h = min(0.5 * alpha, alpha / (self.M_eff * self.M_eff))
            a_t = 1.0 - (1.0 - alpha) / (1.0 - a_h)
            return a_t, a_h
        if hill_mode == "tippett":
            a_h = 1.0 - math.sqrt(1.0 - alpha)
            return a_h, a_h
        if hill_mode == "sidak":
            a_h = alpha_hill
            a_t = 1.0 - (1.0 - alpha) / (1.0 - a_h)
            return a_t, a_h
        raise ValueError(f"Unknown hill_mode: {hill_mode}")

    def p_at_index(self, idx, *, alpha=0.05, hill_mode="asymptotic", alpha_hill=0.005):
        """Strictly type-correct Door B2 p-value at grid index `idx`.
        Returns p_eff in [0, 1] such that p_eff > alpha iff m(phi_idx) is kept.
        At M_eff <= 1.0: returns 1.0 everywhere (no cheat at M=1 under v >= 1).
        """
        if self.M_eff <= 1.0:
            return 1.0
        phi = self.phi_grid[idx]
        K, S, C = self.K[idx], self.S[idx], self.C[idx]
        p_t45 = _t45_bsafe_p(S, C, phi)
        p_tj = _tjoint_bsafe_p(K, S, C, self.M_eff, phi)
        p_score = max(p_t45, p_tj)
        p_hl = _hill_p(K, self.E, self.M_eff)
        a_t, a_h = self._hill_split(alpha, hill_mode, alpha_hill)
        return min(1.0, p_score * (alpha / a_t), p_hl * (alpha / a_h))

    def p_at_phi(self, phi, *, alpha=0.05, hill_mode="asymptotic", alpha_hill=0.005):
        """Continuous evaluation of p_eff(phi) by linear interpolation of (K, S, C) on phi_grid."""
        if self.M_eff <= 1.0:
            return 1.0
        n = len(self.phi_grid)
        pos = max(0.0, min(float(n - 1), phi / (0.5 * math.pi) * (n - 1)))
        i0 = int(math.floor(pos))
        i1 = min(n - 1, i0 + 1)
        t = pos - i0
        K = (1.0 - t) * self.K[i0] + t * self.K[i1]
        S = (1.0 - t) * self.S[i0] + t * self.S[i1]
        C = (1.0 - t) * self.C[i0] + t * self.C[i1]
        p_t45 = _t45_bsafe_p(S, C, phi)
        p_tj = _tjoint_bsafe_p(K, S, C, self.M_eff, phi)
        p_score = max(p_t45, p_tj)
        p_hl = _hill_p(K, self.E, self.M_eff)
        a_t, a_h = self._hill_split(alpha, hill_mode, alpha_hill)
        return min(1.0, p_score * (alpha / a_t), p_hl * (alpha / a_h))


def _phi_to_mass(phi):
    if phi <= 0.0:
        return 0.0
    if phi >= 0.5 * math.pi - 1e-15:
        return math.inf
    return math.tan(phi)


def _extract_intervals_from_flags(phi_grid, kept_flags):
    """Extract contiguous [lo, hi] mass intervals from boolean kept flags on phi_grid."""
    intervals = []
    in_seg = False
    start = 0
    for i, flag in enumerate(kept_flags):
        if flag and not in_seg:
            start = i
            in_seg = True
        elif not flag and in_seg:
            intervals.append((_phi_to_mass(phi_grid[start]), _phi_to_mass(phi_grid[i - 1])))
            in_seg = False
    if in_seg:
        intervals.append((_phi_to_mass(phi_grid[start]), _phi_to_mass(phi_grid[-1])))
    return intervals


def probe_door_b2(readings, *, level=0.95, hill_mode="asymptotic", alpha_hill=0.005,
                  m_eff_mode="chi2", c_sat=1.0, n_grid=361):
    """Run the strictly type-correct Door B2 probe on a list of readings.
    Defaults to zero-parameter canonical chi2-CDF M_eff and asymptotically 1.960-exact
    hilltop split h(M_eff) = alpha / M_eff^2.
    """
    alpha = 1.0 - level
    st = DoorB2State.from_readings(readings, n_grid=n_grid, m_eff_mode=m_eff_mode, c_sat=c_sat)
    # Point: argmin K on [0, pi/2]
    k_min = min(st.K)
    min_idx = st.K.index(k_min)
    point = _phi_to_mass(st.phi_grid[min_idx])
    ps = [st.p_at_index(i, alpha=alpha, hill_mode=hill_mode, alpha_hill=alpha_hill) for i in range(n_grid)]
    kept = [p > alpha for p in ps]
    intervals = _extract_intervals_from_flags(st.phi_grid, kept)
    is_full_ray = len(intervals) == 1 and intervals[0][0] == 0.0 and math.isinf(intervals[0][1])
    return {
        "state": st,
        "point": point,
        "k_min": k_min,
        "intervals": intervals,
        "is_full_ray": is_full_ray,
        "is_empty": len(intervals) == 0,
        "p_grid": ps,
    }


def _combine_two_body_p(p1, p2, m1_uninformative, m2_uninformative):
    """Exact Fisher chi2 combination of two independent bodies' p-values.
    If one body is uninformative (M_nz <= 1, p == 1 everywhere), uses the other body's p directly.
    """
    if m1_uninformative and m2_uninformative:
        return 1.0
    if m1_uninformative:
        return p2
    if m2_uninformative:
        return p1
    if p1 <= 1e-300 or p2 <= 1e-300:
        return 0.0
    stat = -2.0 * (math.log(p1) + math.log(p2))
    return chi2_sf(stat, 4)


def _state_min_mass(s):
    """Accurate minimum mass of K(phi) using linear interpolation of S(phi) = 0 around min(K)."""
    idx = s.K.index(min(s.K))
    n = len(s.phi_grid)
    # Check adjacent interval for sign change of S (S = -(1/2) K', goes + to - at minimum)
    for a, b in ((idx - 1, idx), (idx, idx + 1)):
        if 0 <= a < b < n:
            sa, sb = s.S[a], s.S[b]
            if sa >= 0.0 >= sb and (sa - sb) > 1e-15:
                t = sa / (sa - sb)
                phi = s.phi_grid[a] + t * (s.phi_grid[b] - s.phi_grid[a])
                return _phi_to_mass(phi)
    return _phi_to_mass(s.phi_grid[idx])


def lump_door_b2(s1, s2, *, level=0.95, hill_mode="tippett", alpha_hill=0.005, n_grid=181):
    """Two-body lumping (L5: M = m1 + m2) directly from carried DoorB2State (K, S, C, E, M_nz)."""
    alpha = 1.0 - level
    u1 = s1.M_nz <= 1
    u2 = s2.M_nz <= 1
    m1_star = _state_min_mass(s1)
    m2_star = _state_min_mass(s2)
    point = m1_star + m2_star

    # Build phi_grid with local refinement around atan(point) so high-mass intervals are resolved
    phi_set = {0.5 * math.pi * i / (n_grid - 1) for i in range(n_grid)}
    if math.isfinite(point) and point > 0.0:
        phi_c = math.atan(point)
        for k in range(-40, 41):
            m_loc = max(0.0, point + 0.025 * k)
            phi_set.add(math.atan(m_loc))
        phi_set.add(phi_c)
    phi_grid = tuple(sorted(phi_set))

    kept = []
    for phi_M in phi_grid:
        M = _phi_to_mass(phi_M)
        if M == 0.0:
            p_tot = _combine_two_body_p(
                s1.p_at_phi(0.0, alpha=alpha, hill_mode=hill_mode, alpha_hill=alpha_hill),
                s2.p_at_phi(0.0, alpha=alpha, hill_mode=hill_mode, alpha_hill=alpha_hill),
                u1, u2,
            )
        elif math.isinf(M):
            p2_candidates = [
                s2.p_at_index(j, alpha=alpha, hill_mode=hill_mode, alpha_hill=alpha_hill)
                for j in range(0, len(s2.phi_grid), 2)
            ]
            if math.isfinite(m2_star):
                p2_candidates.append(s2.p_at_phi(math.atan(m2_star), alpha=alpha, hill_mode=hill_mode, alpha_hill=alpha_hill))
            p1_candidates = [
                s1.p_at_index(j, alpha=alpha, hill_mode=hill_mode, alpha_hill=alpha_hill)
                for j in range(0, len(s1.phi_grid), 2)
            ]
            if math.isfinite(m1_star):
                p1_candidates.append(s1.p_at_phi(math.atan(m1_star), alpha=alpha, hill_mode=hill_mode, alpha_hill=alpha_hill))
            p1_inf = s1.p_at_phi(0.5 * math.pi, alpha=alpha, hill_mode=hill_mode, alpha_hill=alpha_hill)
            p2_inf = s2.p_at_phi(0.5 * math.pi, alpha=alpha, hill_mode=hill_mode, alpha_hill=alpha_hill)
            p_a = max(_combine_two_body_p(p1_inf, p2, u1, u2) for p2 in p2_candidates)
            p_b = max(_combine_two_body_p(p1, p2_inf, u1, u2) for p1 in p1_candidates)
            p_tot = max(p_a, p_b)
        else:
            # Candidate splits m1 in [0, M]: uniform + dense neighborhood of m1* and M - m2*
            splits = [M * j / 40.0 for j in range(41)]
            for center in (m1_star, M - m2_star):
                if math.isfinite(center) and 0.0 <= center <= M:
                    for k in range(-15, 16):
                        m1_c = center + 0.02 * k
                        if 0.0 <= m1_c <= M:
                            splits.append(m1_c)
            best_p = 0.0
            for m1 in splits:
                m2 = M - m1
                p1 = s1.p_at_phi(math.atan(m1), alpha=alpha, hill_mode=hill_mode, alpha_hill=alpha_hill)
                p2 = s2.p_at_phi(math.atan(m2), alpha=alpha, hill_mode=hill_mode, alpha_hill=alpha_hill)
                pc = _combine_two_body_p(p1, p2, u1, u2)
                if pc > best_p:
                    best_p = pc
            p_tot = best_p
        kept.append(p_tot > alpha)

    intervals = _extract_intervals_from_flags(phi_grid, kept)
    return {
        "point": point,
        "intervals": intervals,
        "is_full_ray": len(intervals) == 1 and intervals[0][0] == 0.0 and math.isinf(intervals[0][1]),
        "is_empty": len(intervals) == 0,
    }


def _invert_mass(m):
    if m <= 0.0:
        return math.inf
    if math.isinf(m):
        return 0.0
    return 1.0 / m


def common_force_door_b2(s1, s2, *, level=0.95, hill_mode="asymptotic", alpha_hill=0.005, n_grid=181):
    """Two-body common-force composition (L14: 1/M = 1/m1 + 1/m2) via exact L4 swap duality:
    common_force(s1, s2) = swap(lump(swap(s1), swap(s2))).
    """
    dual = lump_door_b2(s1.swapped(), s2.swapped(), level=level,
                        hill_mode=hill_mode, alpha_hill=alpha_hill, n_grid=n_grid)
    inv_intervals = [(_invert_mass(hi), _invert_mass(lo)) for lo, hi in reversed(dual["intervals"])]
    return {
        "point": _invert_mass(dual["point"]),
        "intervals": inv_intervals,
        "is_full_ray": dual["is_full_ray"],
        "is_empty": dual["is_empty"],
    }
