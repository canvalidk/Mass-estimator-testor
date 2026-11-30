"""ours36: strictly type-correct Door B2 (shared-fluke) probe on the E13 / E19 output type.

NOT the definition. Built from exploration `explore/e19-door-b-shared-fluke` (`E19-1` through
`E19-10`, harvested on main as `T82 (9)-(18)` and `T74 (7)`) as the Door B2 counterpart to
`met/ours35.py` (Door A1) and successor to `met/ours34.py` (Door B2 v1). Nothing in
`definition/equation.md`, `definition/premises.md`, or `rulings.md` is changed.

## The equation

Each reading i in the full type (data y_i = (F_i; a_i) in R^{2d}, SPD covariance Sigma_i,
orthonormal candidate subspace N_i in R^{d x k_i}) is mapped to its whitened 2k_i-dimensional
span (T36) with whitened energy E_i = ||z_{W,i}||^2. At every candidate mass m = tan(phi) on
the closed noise-angle ray [0, inf] (phi in [0, pi/2]):

  K_i(phi) = ||(I - P_i(phi)) z_{W,i}||^2         (T36 / T73 unexplained residual)
  S_i(phi) = -(1/2) dK_i/dphi = V_i^T (P_i' U_i)  (T45 conditional score)
  C_i(phi) = ||P_i'(phi) U_i||^2                  (T45 conditional variance)

Fixed-size L25(b) additive carried state across independent blocks of one body:

  State = (K(phi), S(phi), C(phi), E, M_eff)
    E     = sum_i E_i
    M_eff = sum_i k_i * F_{chi2_{2 k_i}}(E_i)   (zero-parameter chi2-CDF count, <= M_nz)

Exact 0/0 readings contribute (0, 0, 0, 0, 0) (exact Z identity, L20), and M_eff is C^inf-smooth
at 0/0 without breaking L19 mixed-strength agreeing pairs (E19-9, E19-10, T82 (16)).

Point (T81):
  m_hat = argmin_{m in [0, inf]} K(m) on the closed ray [0, inf]. On flat/all-zero curves,
  returns the declared scale with `point_is_convention=True` (R-2026-11-22-2).

Strictly type-correct compatibility set at declared level 1 - alpha (R-2026-11-24-3, E19-7..10):
  - At M_eff <= 1.0 (e.g. a single 1D scalar reading, 0 alignment directions): returns the full
    ray [0, inf] (honest under T82 (18); a single 2D or 3D vector reading already has k - 1 >= 1
    alignment directions, M_eff ~ 2 or 3, and returns a finite set).
  - At M_eff > 1.0: keep m iff
        max(p_T45_bsafe(m), p_tjoint_bsafe(m)) > alpha_t   AND   p_hill(m) > alpha_hill
    where:
      * p_T45_bsafe, p_tjoint_bsafe use one-sided boundary scores at phi in {0, pi/2} and
        df = M_eff - 1 <= M_nz - 1 (exact Beta(1/2, (M_eff - 1)/2) survival);
      * p_hill(phi) = P(F_{M_eff, M_eff} >= K(phi) / (E - K(phi))) is the unconditional
        shared-fluke hilltop killer (exact F_{M, M} at Delta = 0 on the full type, exact-
        independent of t_joint, zero Monte Carlo, E19-7 / T82 (14));
      * (1 - alpha_t)(1 - alpha_hill) = 1 - alpha on the exact unit-square Pareto frontier
        (E19-8), defaulting to the vanishing-tax schedule alpha_hill = min(alpha/2, alpha/M_eff^2)
        (width tax 5.88% at M=2, 0.58% at M=6, 0.00% at M=100; Tippett and Sidak also available).

Two-body composition (`lump` for L5, `common_force` for L14, plus `lump_known` /
`common_force_known`):
  Computed directly from the carried 5-piece State using Fisher chi2_4 projection (T74 (7)),
  exact L4 swap duality `common_force(s1, s2) = swap(lump(swap(s1), swap(s2)))`.

## What ours36 fixes over ours34 (Door B2 v1) and ours35 (Door A1)

  - Over ours35 (Door A1): widens on disagreeing readings (5.0, 6.0) and misaligned vectors
    (T82 (9), (13)), and kills anti-aligned hilltops without Monte Carlo.
  - Over ours34 (Door B2 v1): eliminates the M=1 type-safety cheat (T82 (18)), kills 1D and 2D
    anti-aligned hilltops with zero MC (T82 (14)), and eliminates the 0/0 jump of M_nz while
    preserving L19 mixed-strength agreeing pairs (T82 (16)).

## Known remaining open edges (surfaces for phase-two sorting)

  1. Strongly anti-aligned boundary glitch (T82 (15)): on strongly anti-aligned, mutually
     consistent pairs like (10, -3) & (10, -3.1) at sigma = 1, the interior two-sided score
     rejects large finite masses (e.g. m = 1e6) while keeping only {0, inf}; on weaker or
     2D-misaligned pairs it keeps large finite masses smoothly.
  2. Analytic coverage proof for data-dependent h(M_eff) = alpha / M_eff^2 (T82 (17)):
     fixed h (Tippett / Sidak) has an exact 1-line deterministic dominance proof; random
     h(M_eff) is verified 0.956-0.999 across 32 cells on main's code without a closed-form proof.
  3. Two-body projection margin (T74 (7)): Fisher projection is type-safe by construction
     with a +21.1% width margin over direct measurement of the lumped body.
  4. Shared-fluke boundary (T82 (10), Wall 4): exact under jointly spherical / shared-fluke
     laws (multivariate Cauchy, t_nu, uniform-on-ball), not under independent per-reading
     heavy-tailed outliers (Herschel-Maxwell).
  5. Finite-M F2 choices: chi2-CDF M_eff and h(M_eff) = alpha / M_eff^2 are canonical
     zero-parameter picks, not uniquely forced by F2 at finite M (T82 (16), (17)).

Zero external dependencies (pure Python 3 stdlib). Accepts `met.full.Reading`, `met.ours34.Reading`,
`met.ours35.Reading`, or any duck-typed reading with `.force`, `.acceleration`, `.cov`, and
optional `.subspace`.
"""
from dataclasses import dataclass, field
import math

from met.ours34 import (
    Reading,
    _SpanPre,
    adapt_reading,
    chi2_sf,
    classify_shape,
    isotropic,
    norm_cdf,
    reg_inc_beta,
    scalar,
)


# =============================================================================
# Special functions (continuous non-integer df)
# =============================================================================

def _beta_cosine_sf(cos2, df):
    """Exact P(Beta(1/2, df/2) >= cos2) for any real df > 0."""
    if cos2 <= 0.0 or df <= 0.0:
        return 1.0
    if cos2 >= 1.0:
        return 0.0
    return reg_inc_beta(0.5 * df, 0.5, max(0.0, 1.0 - cos2))


def _f_sf(x, df1, df2):
    """Exact upper tail P(F_{df1, df2} >= x) for any real df1, df2 > 0."""
    if x <= 0.0 or df1 <= 0.0 or df2 <= 0.0:
        return 1.0
    if math.isinf(x):
        return 0.0
    z = df2 / (df2 + df1 * x)
    return reg_inc_beta(0.5 * df2, 0.5 * df1, z)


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
    p2 = _beta_cosine_sf(cos2, M_eff - 1.0)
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
    return _f_sf(K / U2, M_eff, M_eff)


def _phi_to_mass(phi):
    if phi <= 0.0:
        return 0.0
    if phi >= 0.5 * math.pi - 1e-15:
        return math.inf
    return math.tan(phi)


def _mass_to_phi(m):
    if m <= 0.0:
        return 0.0
    if math.isinf(m):
        return 0.5 * math.pi
    return math.atan(m)


def _invert_mass(m):
    if m <= 0.0:
        return math.inf
    if math.isinf(m):
        return 0.0
    return 1.0 / m


# =============================================================================
# Carried L25(b) Additive State: (K(phi), S(phi), C(phi), E, M_eff)
# =============================================================================

@dataclass
class State:
    """Fixed-size L25(b) additive monoid (K(phi), S(phi), C(phi), E, M_eff) on phi in [0, pi/2].

    Exact 0/0 readings contribute (0, 0, 0, 0, 0) (exact Z identity).
    Two blocks of the same body combine by exact componentwise addition (`s1.combine(s2)` or `s1 + s2`).
    """
    phi_grid: tuple
    K: tuple
    S: tuple
    C: tuple
    E: float
    M_eff: float
    _exact_terms: tuple = field(default=(), repr=False, compare=False)

    @classmethod
    def from_readings(cls, readings, *, grid=361, m_eff_mode="chi2", c_sat=1.0):
        phi_grid = tuple(0.5 * math.pi * i / (grid - 1) for i in range(grid))
        pres = [_SpanPre(adapt_reading(r)) for r in readings]
        E = 0.0
        M_eff = 0.0
        for pre in pres:
            if pre.is_exact_zero:
                continue
            ei = sum(x * x for x in pre.zW)
            E += ei
            if ei > 0.0:
                if m_eff_mode == "chi2":
                    M_eff += pre.k * (1.0 - chi2_sf(ei, 2 * pre.k))
                elif m_eff_mode == "discrete":
                    M_eff += float(pre.k)
                elif m_eff_mode == "rational":
                    M_eff += pre.k * (ei / (ei + c_sat * pre.k))
                else:
                    raise ValueError(f"Unknown m_eff_mode: {m_eff_mode}")

        Ks, Ss, Cs = [], [], []
        for phi in phi_grid:
            p_sin, q_cos = math.sin(phi), math.cos(phi)
            k_sum = s_sum = c_sum = 0.0
            for pre in pres:
                ki, si, ci = pre.eval_phi_pq(p_sin, q_cos)
                k_sum += ki
                s_sum += si
                c_sum += ci
            Ks.append(k_sum)
            Ss.append(s_sum)
            Cs.append(c_sum)
        exact_terms = tuple((pre, False) for pre in pres if not pre.is_exact_zero)
        return cls(phi_grid, tuple(Ks), tuple(Ss), tuple(Cs), E, M_eff, exact_terms)

    def combine(self, other):
        if self.phi_grid != other.phi_grid:
            raise ValueError("phi_grid mismatch between states")
        exact_terms = (
            self._exact_terms + other._exact_terms
            if (self._exact_terms or self.E == 0.0) and (other._exact_terms or other.E == 0.0)
            else ()
        )
        return State(
            self.phi_grid,
            tuple(a + b for a, b in zip(self.K, other.K)),
            tuple(a + b for a, b in zip(self.S, other.S)),
            tuple(a + b for a, b in zip(self.C, other.C)),
            self.E + other.E,
            self.M_eff + other.M_eff,
            exact_terms,
        )

    def __add__(self, other):
        return self.combine(other)

    def swapped(self):
        """Exact L4 swap dual (F <-> a, m -> 1/m, phi -> pi/2 - phi)."""
        return State(
            self.phi_grid,
            tuple(reversed(self.K)),
            tuple(-s for s in reversed(self.S)),
            tuple(reversed(self.C)),
            self.E,
            self.M_eff,
            tuple((pre, not sw) for pre, sw in self._exact_terms),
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

    def eval_phi(self, phi):
        """Evaluate (K(phi), S(phi), C(phi)) exactly when backed by readings, else interpolate."""
        if self._exact_terms:
            p_sin, q_cos = math.sin(phi), math.cos(phi)
            k_sum = s_sum = c_sum = 0.0
            for pre, sw in self._exact_terms:
                if sw:
                    ki, si, ci = pre.eval_phi_pq(q_cos, p_sin)
                    si = -si
                else:
                    ki, si, ci = pre.eval_phi_pq(p_sin, q_cos)
                k_sum += ki
                s_sum += si
                c_sum += ci
            return k_sum, s_sum, c_sum
        if self.E == 0.0:
            return 0.0, 0.0, 0.0
        n = len(self.phi_grid)
        pos = max(0.0, min(float(n - 1), phi / (0.5 * math.pi) * (n - 1)))
        i0 = int(math.floor(pos))
        i1 = min(n - 1, i0 + 1)
        t = pos - i0
        K = (1.0 - t) * self.K[i0] + t * self.K[i1]
        S = (1.0 - t) * self.S[i0] + t * self.S[i1]
        C = (1.0 - t) * self.C[i0] + t * self.C[i1]
        return K, S, C

    def p_at_phi(self, phi, *, alpha=0.05, hill_mode="asymptotic", alpha_hill=0.005):
        """Strictly type-correct Door B2 effective p-value at angle `phi` (kept iff > alpha)."""
        if self.M_eff <= 1.0:
            return 1.0
        K, S, C = self.eval_phi(phi)
        p_t45 = _t45_bsafe_p(S, C, phi)
        p_tj = _tjoint_bsafe_p(K, S, C, self.M_eff, phi)
        p_score = max(p_t45, p_tj)
        p_hl = _hill_p(K, self.E, self.M_eff)
        a_t, a_h = self._hill_split(alpha, hill_mode, alpha_hill)
        return min(1.0, p_score * (alpha / a_t), p_hl * (alpha / a_h))

    def p_at_mass(self, m, *, alpha=0.05, hill_mode="asymptotic", alpha_hill=0.005):
        return self.p_at_phi(_mass_to_phi(m), alpha=alpha, hill_mode=hill_mode, alpha_hill=alpha_hill)

    def _local_minima_phis(self):
        """Find all stationary local-minimum angles on [0, pi/2] by bisecting S(phi) = 0."""
        n = len(self.phi_grid)
        phis = [0.0, 0.5 * math.pi]
        for i in range(n - 1):
            sa, sb = self.S[i], self.S[i + 1]
            if sa >= 0.0 >= sb and (sa - sb) > 1e-15:
                lo, hi = self.phi_grid[i], self.phi_grid[i + 1]
                if self._exact_terms:
                    for _ in range(52):
                        mid = 0.5 * (lo + hi)
                        _, sm, _ = self.eval_phi(mid)
                        if sm >= 0.0:
                            lo = mid
                        else:
                            hi = mid
                        if hi - lo <= 1e-14:
                            break
                    phis.append(0.5 * (lo + hi))
                else:
                    t = sa / (sa - sb)
                    phis.append(lo + t * (hi - lo))
        return phis

    def min_point_and_kmin(self, *, scale=None):
        """Return (point, k_min, point_is_convention) for T81's argmin_{m in [0, inf]} K(m)."""
        k_max = max(self.K)
        best_phi = self.phi_grid[self.K.index(min(self.K))]
        best_k = self.eval_phi(best_phi)[0]
        for phi in self._local_minima_phis():
            k_val = self.eval_phi(phi)[0]
            if k_val < best_k:
                best_k = k_val
                best_phi = phi
        if k_max - best_k <= 1e-12 * max(1.0, k_max):
            pt = 1.0 if scale is None else float(scale)
            return pt, best_k, True
        return _phi_to_mass(best_phi), best_k, False


def _extract_intervals(phi_grid, kept_flags):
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


def _bisect_edge(pred, lo, hi, lo_kept, *, tol=1e-13, max_iter=52):
    """Bisect a kept/rejected transition on [lo, hi]; return the outermost kept angle."""
    for _ in range(max_iter):
        if hi - lo <= tol:
            break
        mid = 0.5 * (lo + hi)
        if pred(mid) == lo_kept:
            lo = mid
        else:
            hi = mid
    return lo if lo_kept else hi


def _extract_continuous_intervals(state, *, alpha, hill_mode, alpha_hill):
    """Extract continuous kept mass intervals on [0, inf] with adaptive refinement & bisection."""
    if state.M_eff <= 1.0:
        return [(0.0, math.inf)]

    half_pi = 0.5 * math.pi
    coarse_step = state.phi_grid[1] - state.phi_grid[0] if len(state.phi_grid) > 1 else half_pi
    phi_set = set(state.phi_grid)
    for phi_star in state._local_minima_phis():
        phi_set.add(phi_star)
        _, _, c_val = state.eval_phi(phi_star)
        delta0 = min(coarse_step, max(1e-12, 1.0 / math.sqrt(max(c_val, 1.0))))
        for mult in (0.5, 1.0, 2.0, 4.0, 8.0, 16.0):
            step = mult * delta0
            if step >= coarse_step:
                break
            if phi_star - step > 0.0:
                phi_set.add(phi_star - step)
            if phi_star + step < half_pi:
                phi_set.add(phi_star + step)

    phis = sorted(phi_set)

    def is_kept(phi):
        return state.p_at_phi(phi, alpha=alpha, hill_mode=hill_mode, alpha_hill=alpha_hill) > alpha

    kept = [is_kept(phi) for phi in phis]
    raw_phi_intervals = []
    n = len(phis)
    i = 0
    while i < n:
        if not kept[i]:
            i += 1
            continue
        start = i
        while i + 1 < n and kept[i + 1]:
            i += 1
        end = i
        lo_phi = phis[start] if start == 0 else _bisect_edge(is_kept, phis[start - 1], phis[start], False)
        hi_phi = phis[end] if end == n - 1 else _bisect_edge(is_kept, phis[end], phis[end + 1], True)
        # Snap pure boundary-switch artifacts (1e-12) at exact endpoints
        if start == 0 and hi_phi <= 2e-12 and not is_kept(2e-12):
            hi_phi = 0.0
        if end == n - 1 and lo_phi >= half_pi - 2e-12 and not is_kept(half_pi - 2e-12):
            lo_phi = half_pi
        raw_phi_intervals.append((lo_phi, hi_phi))
        i += 1

    # Merge any intervals that touch or overlap after bisection
    merged = []
    for lo_phi, hi_phi in raw_phi_intervals:
        if merged and lo_phi <= merged[-1][1] + 1e-12:
            merged[-1] = (merged[-1][0], max(merged[-1][1], hi_phi))
        else:
            merged.append((lo_phi, hi_phi))

    return [(_phi_to_mass(lo_phi), _phi_to_mass(hi_phi)) for lo_phi, hi_phi in merged]


# =============================================================================
# Public single-body entry point: ours36
# =============================================================================

def ours36(readings, *, level=0.95, scale=None, hill_mode="asymptotic",
           alpha_hill=0.005, m_eff_mode="chi2", c_sat=1.0, grid=361):
    """Evaluate the strictly type-correct Door B2 probe on a list of readings or a `State`."""
    alpha = 1.0 - level
    st = readings if isinstance(readings, State) else State.from_readings(
        readings, grid=grid, m_eff_mode=m_eff_mode, c_sat=c_sat
    )
    point, k_min, is_conv = st.min_point_and_kmin(scale=scale)
    intervals = _extract_continuous_intervals(
        st, alpha=alpha, hill_mode=hill_mode, alpha_hill=alpha_hill
    )
    is_full_ray = len(intervals) == 1 and intervals[0][0] == 0.0 and math.isinf(intervals[0][1])
    return {
        "state": st,
        "point": point,
        "point_is_convention": is_conv,
        "k_min": k_min,
        "intervals": intervals,
        "shape": classify_shape(intervals),
        "is_full_ray": is_full_ray,
        "is_empty": len(intervals) == 0,
        "level": level,
        "m_eff": st.M_eff,
        "energy": st.E,
    }


# =============================================================================
# Two-body composition (L5 lumping & L14 common force) directly from State
# =============================================================================

def _extract_state(obj, *, grid=361):
    if isinstance(obj, State):
        return obj
    if isinstance(obj, dict) and "state" in obj and isinstance(obj["state"], State):
        return obj["state"]
    return State.from_readings(obj, grid=grid)


def _combine_two_body_p(p1, p2, u1, u2):
    """Exact Fisher chi2_4 combination of two independent bodies' p-values (T74 (7)).
    If one body is uninformative (M_eff <= 1, p == 1 everywhere), uses the other directly.
    """
    if u1 and u2:
        return 1.0
    if u1:
        return p2
    if u2:
        return p1
    if p1 <= 1e-300 or p2 <= 1e-300:
        return 0.0
    return chi2_sf(-2.0 * (math.log(p1) + math.log(p2)), 4)


def lump(first, second, *, level=0.95, hill_mode="asymptotic", alpha_hill=0.005, grid=181):
    """Two-body lumping (L5: M = m1 + m2) directly from carried States."""
    alpha = 1.0 - level
    s1 = _extract_state(first)
    s2 = _extract_state(second)
    u1 = s1.M_eff <= 1.0
    u2 = s2.M_eff <= 1.0
    m1_star, _, c1 = s1.min_point_and_kmin()
    m2_star, _, c2 = s2.min_point_and_kmin()
    point = m1_star + m2_star

    phi_set = {0.5 * math.pi * i / (grid - 1) for i in range(grid)}
    if math.isfinite(point) and point > 0.0:
        phi_set.add(math.atan(point))
        for k in range(-40, 41):
            m_loc = max(0.0, point + 0.025 * k)
            phi_set.add(math.atan(m_loc))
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
            p2_cands = [s2.p_at_phi(phi, alpha=alpha, hill_mode=hill_mode, alpha_hill=alpha_hill)
                        for phi in s2.phi_grid[::2]]
            if math.isfinite(m2_star):
                p2_cands.append(s2.p_at_mass(m2_star, alpha=alpha, hill_mode=hill_mode, alpha_hill=alpha_hill))
            p1_cands = [s1.p_at_phi(phi, alpha=alpha, hill_mode=hill_mode, alpha_hill=alpha_hill)
                        for phi in s1.phi_grid[::2]]
            if math.isfinite(m1_star):
                p1_cands.append(s1.p_at_mass(m1_star, alpha=alpha, hill_mode=hill_mode, alpha_hill=alpha_hill))
            p1_inf = s1.p_at_phi(0.5 * math.pi, alpha=alpha, hill_mode=hill_mode, alpha_hill=alpha_hill)
            p2_inf = s2.p_at_phi(0.5 * math.pi, alpha=alpha, hill_mode=hill_mode, alpha_hill=alpha_hill)
            p_tot = max(
                max(_combine_two_body_p(p1_inf, p2, u1, u2) for p2 in p2_cands),
                max(_combine_two_body_p(p1, p2_inf, u1, u2) for p1 in p1_cands),
            )
        else:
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
                p1 = s1.p_at_mass(m1, alpha=alpha, hill_mode=hill_mode, alpha_hill=alpha_hill)
                p2 = s2.p_at_mass(m2, alpha=alpha, hill_mode=hill_mode, alpha_hill=alpha_hill)
                pc = _combine_two_body_p(p1, p2, u1, u2)
                if pc > best_p:
                    best_p = pc
            p_tot = best_p
        kept.append(p_tot > alpha)

    intervals = _extract_intervals(phi_grid, kept)
    return {
        "point": point,
        "point_is_convention": c1 and c2,
        "intervals": intervals,
        "shape": classify_shape(intervals),
        "is_full_ray": len(intervals) == 1 and intervals[0][0] == 0.0 and math.isinf(intervals[0][1]),
        "is_empty": len(intervals) == 0,
        "level": level,
    }


def common_force(first, second, *, level=0.95, hill_mode="asymptotic", alpha_hill=0.005, grid=181):
    """Two-body common-force composition (L14: 1/M = 1/m1 + 1/m2) via exact L4 swap duality."""
    s1 = _extract_state(first)
    s2 = _extract_state(second)
    dual = lump(s1.swapped(), s2.swapped(), level=level,
                hill_mode=hill_mode, alpha_hill=alpha_hill, grid=grid)
    inv_intervals = [(_invert_mass(hi), _invert_mass(lo)) for lo, hi in reversed(dual["intervals"])]
    return {
        "point": _invert_mass(dual["point"]),
        "point_is_convention": dual["point_is_convention"],
        "intervals": inv_intervals,
        "shape": classify_shape(inv_intervals),
        "is_full_ray": dual["is_full_ray"],
        "is_empty": dual["is_empty"],
        "level": level,
    }


def lump_known(body, m_known, *, level=0.95, hill_mode="asymptotic", alpha_hill=0.005):
    """Lump a measured body with a known positive mass m_known (L5: M = m + m_known)."""
    if m_known < 0.0 or not math.isfinite(m_known):
        raise ValueError("m_known must be finite and >= 0")
    res = ours36(body, level=level, hill_mode=hill_mode, alpha_hill=alpha_hill)
    shifted = [(lo + m_known, hi + m_known) for lo, hi in res["intervals"]]
    return {
        "point": res["point"] + m_known,
        "point_is_convention": res["point_is_convention"],
        "intervals": shifted,
        "shape": classify_shape(shifted),
        "is_full_ray": False,
        "is_empty": len(shifted) == 0,
        "level": level,
    }


def common_force_known(body, m_known, *, level=0.95, hill_mode="asymptotic", alpha_hill=0.005):
    """Common-force composition with a known positive mass m_known (L14: 1/M = 1/m + 1/m_known)."""
    if m_known <= 0.0 or not math.isfinite(m_known):
        raise ValueError("m_known must be finite and > 0")
    s = _extract_state(body)
    dual = lump_known(s.swapped(), 1.0 / m_known, level=level, hill_mode=hill_mode, alpha_hill=alpha_hill)
    inv_intervals = [(_invert_mass(hi), _invert_mass(lo)) for lo, hi in reversed(dual["intervals"])]
    return {
        "point": _invert_mass(dual["point"]),
        "point_is_convention": dual["point_is_convention"],
        "intervals": inv_intervals,
        "shape": classify_shape(inv_intervals),
        "is_full_ray": False,
        "is_empty": len(inv_intervals) == 0,
        "level": level,
    }
