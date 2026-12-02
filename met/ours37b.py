# ours37b: the second rule that went under the name ours37. A probe, superseded; NOT the definition.
# Taken across unchanged on 2 Dec 2026, at Can's word, from the exploration branch explore/e21-positive-sublevel
# at e7f2c37 (30 Nov 2026, 22:35; committed under Can's name), where it is explore/e21_positive_sublevel.py. Everything
# below this header is that file byte for byte; tests/test_ours37_versions.py checks its hash.
# One body: as ours37a. Two bodies: the parts' curves composed and their counts added, then the cut
# (R-2026-11-30-1's two layers).
# The version the theorems T85 to T87 are about is met/ours37.py (ours37c). What differs between the versions
# and what is known to break in this one: problems/O18.md, 2 Dec; tests/test_ours37_versions.py.
# END OF HEADER
"""E21: Purely positive-domain smooth sublevel-set probe (Door B2 shared-fluke class).

Exploration probe on `explore/e21-positive-sublevel`. NOT the definition.

## Core idea
Drop `ours36`'s whole-line derivative score (`S`, `C`) and total-energy hill check (`E`, `p_hill`).
Work exclusively on the positive-mass residual curve `K(phi)` over `phi in [0, pi/2]` (`m = tan(phi)`):

  State = (K(phi) on [0, pi/2], M_eff)          # 2-piece L25(b) additive monoid
    M_eff = sum_i k_i * F_{chi2_{2 k_i}}(E_i)   # zero-parameter C^inf-smooth count at 0/0

Define purely on the positive physical domain [0, inf]:
  K_+       = min_{phi in [0, pi/2]} K(phi)
  K_+^{max} = max_{phi in [0, pi/2]} K(phi)
  gamma_+   = K_+^{max} / K_+ >= 1
  F_+(phi)  = (K(phi) - K_+) / (K_+ / (M_eff - 1))

At declared level 1 - alpha:
  - If M_eff <= 1.0 or K_+^{max} <= K_+ (flat/all-zero): keep the full ray [0, inf].
  - Otherwise keep m = tan(phi) iff
        K(phi) - K_+ <= chi2_1(1 - alpha)     (L18 Gaussian floor)
        OR
        F_+(phi)     <= F_{1, M_eff - 1}(1 - alpha) + A(M_eff, alpha) / (gamma_+ - 1)

where A(M, alpha) is the exact 1D Wishart integral solving
  P_{mu=0}( (M - 1)(gamma - 1) sin^2(theta) > F_{1, M-1}(1 - alpha) + A / (gamma - 1) ) = alpha
under 1 - ((gamma - 1)/(gamma + 1))^2 ~ Beta((M - 1)/2, 1) independent of theta ~ Unif(0, pi/2).

Properties by construction:
  1. Never empty (K(m^*) = K_+ => F_+(m^*) = 0 always; fixes T82 (19) correlated 3D emptiness).
  2. Never keeps a worse-fitting mass while rejecting a better-fitting one (no hilltop ghosts).
  3. Continuous at 0 and inf (fixes T82 (15) {0, inf} boundary glitch).
  4. Naturally produces 2 disjoint segments [0, m_lo] U [m_hi, inf] on strong anti-aligned data.
  5. Exact sharp strong-signal Student width F_{1, M-1}(1 - alpha) as gamma_+ -> inf (T82 (48),
     zero Sidak hill-split tax; strictly sharper than ours36 on agreeing/aligned data).
  6. Deterministic M_eff <= M nesting (both F_{1, M-1} and A(M, alpha) strictly decrease in M).
  7. Adaptive continuous refinement & bisection (immune to T82 (20)-(21) fixed-grid misses).

Zero external dependencies (pure Python 3 stdlib).
"""
from dataclasses import dataclass, field
from functools import lru_cache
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
# Exact special functions & 1D Wishart calibration A(M, alpha)
# =============================================================================

def _beta_cosine_sf(cos2, df):
    """Exact P(Beta(1/2, df/2) >= cos2) for any real df > 0."""
    if cos2 <= 0.0 or df <= 0.0:
        return 1.0
    if cos2 >= 1.0:
        return 0.0
    return reg_inc_beta(0.5 * df, 0.5, max(0.0, 1.0 - cos2))


def f_ppf_1_df2(level, df2):
    """Exact upper quantile F_{1, df2}(level) for any real df2 > 0."""
    if df2 <= 0.0:
        return math.inf
    alpha = 1.0 - level
    if alpha <= 0.0:
        return math.inf
    if alpha >= 1.0:
        return 0.0
    lo, hi = 0.0, 1.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if _beta_cosine_sf(mid, df2) > alpha:
            lo = mid
        else:
            hi = mid
    b = 0.5 * (lo + hi)
    if b >= 1.0 - 1e-15:
        return math.inf
    return df2 * b / (1.0 - b)


def chi2_1_ppf(level):
    """Exact upper quantile chi2_1(level) = (Phi^{-1}((1 + level)/2))^2."""
    alpha = 1.0 - level
    if alpha <= 0.0:
        return math.inf
    if alpha >= 1.0:
        return 0.0
    target = 1.0 - 0.5 * alpha
    lo, hi = 0.0, 10.0
    while norm_cdf(hi) < target:
        hi *= 2.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if norm_cdf(mid) < target:
            lo = mid
        else:
            hi = mid
    z = 0.5 * (lo + hi)
    return z * z


def _p_mu0_whole(M, A, qF, n_quad=128):
    """Exact P_{mu=0}( (M - 1)(gamma - 1) sin^2(theta) > qF + A / (gamma - 1) ).

    Uses the exact 2x2 central Wishart eigenvalue-spread law:
      u = 1 - ((gamma - 1)/(gamma + 1))^2 ~ Beta((M - 1)/2, 1)  =>  t = u^((M - 1)/2) ~ Unif(0, 1)
    independent of theta ~ Unif(0, pi/2).
    """
    exp_u = 2.0 / (M - 1.0)
    total = 0.0
    inv_n = 1.0 / n_quad
    two_over_pi = 2.0 / math.pi
    for i in range(n_quad):
        t = (i + 0.5) * inv_n
        u = t ** exp_u
        rho = math.sqrt(max(0.0, 1.0 - u))
        if rho >= 1.0 - 1e-15:
            total += 1.0
            continue
        gm1 = 2.0 * rho / (1.0 - rho)
        s = (qF + A / gm1) / ((M - 1.0) * gm1)
        if s < 1.0:
            total += two_over_pi * math.acos(math.sqrt(max(0.0, s)))
    return total * inv_n


@lru_cache(maxsize=2048)
def _exact_qF_and_A_cached(M_key, alpha_key):
    M = M_key * 1e-6
    alpha = alpha_key * 1e-9
    qF = f_ppf_1_df2(1.0 - alpha, M - 1.0)
    if not math.isfinite(qF):
        return math.inf, math.inf
    lo, hi = 0.0, max(100.0, 40.0 * qF * qF)
    while _p_mu0_whole(M, hi, qF) > alpha:
        hi *= 2.0
        if hi > 1e18:
            return qF, math.inf
    for _ in range(44):
        mid = 0.5 * (lo + hi)
        if _p_mu0_whole(M, mid, qF) > alpha:
            lo = mid
        else:
            hi = mid
    return qF, 0.5 * (lo + hi)


def exact_qF_and_A(M, alpha=0.05):
    """Return (F_{1, M-1}(1 - alpha), A(M, alpha)) for any real M > 1 and alpha in (0, 1)."""
    if M <= 1.0 + 1e-9 or alpha <= 0.0:
        return math.inf, math.inf
    if alpha >= 1.0:
        return 0.0, 0.0
    return _exact_qF_and_A_cached(round(M * 1e6), round(alpha * 1e9))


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
# 2-Piece Additive Carried State: (K(phi) on [0, pi/2], M_eff)
# =============================================================================

@dataclass
class State:
    """2-piece L25(b) additive monoid (K(phi) on [0, pi/2], M_eff).

    Exact 0/0 readings contribute (0, 0) (exact Z identity, L20).
    Two blocks of the same body combine by exact componentwise addition (`s1 + s2`).
    """
    phi_grid: tuple
    K: tuple
    M_eff: float
    _exact_terms: tuple = field(default=(), repr=False, compare=False)
    _exact_k_fn: object = field(default=None, repr=False, compare=False)
    _extrema_cache: tuple = field(default=None, repr=False, compare=False)
    _p_table: tuple = field(default=None, repr=False, compare=False)

    @classmethod
    def from_readings(cls, readings, *, grid=361, m_eff_mode="chi2", c_sat=1.0):
        phi_grid = tuple(0.5 * math.pi * i / (grid - 1) for i in range(grid))
        pres = [_SpanPre(adapt_reading(r)) for r in readings]
        M_eff = 0.0
        for pre in pres:
            if pre.is_exact_zero:
                continue
            ei = sum(x * x for x in pre.zW)
            if ei > 0.0:
                if m_eff_mode == "chi2":
                    M_eff += pre.k * (1.0 - chi2_sf(ei, 2 * pre.k))
                elif m_eff_mode == "discrete":
                    M_eff += float(pre.k)
                elif m_eff_mode == "rational":
                    M_eff += pre.k * (ei / (ei + c_sat * pre.k))
                else:
                    raise ValueError(f"Unknown m_eff_mode: {m_eff_mode}")

        Ks = []
        for phi in phi_grid:
            p_sin, q_cos = math.sin(phi), math.cos(phi)
            k_sum = 0.0
            for pre in pres:
                ki, _, _ = pre.eval_phi_pq(p_sin, q_cos)
                k_sum += ki
            Ks.append(k_sum)
        exact_terms = tuple((pre, False) for pre in pres if not pre.is_exact_zero)
        return cls(phi_grid, tuple(Ks), M_eff, exact_terms)

    def combine(self, other):
        if self.phi_grid != other.phi_grid:
            raise ValueError("phi_grid mismatch between states")
        self_zero = all(x == 0.0 for x in self.K)
        other_zero = all(x == 0.0 for x in other.K)
        exact_terms = (
            self._exact_terms + other._exact_terms
            if (self._exact_terms or self_zero) and (other._exact_terms or other_zero)
            else ()
        )
        return State(
            self.phi_grid,
            tuple(a + b for a, b in zip(self.K, other.K)),
            self.M_eff + other.M_eff,
            exact_terms,
        )

    def __add__(self, other):
        return self.combine(other)

    def swapped(self):
        """Exact L4 swap dual (F <-> a, m -> 1/m, phi -> pi/2 - phi)."""
        half_pi = 0.5 * math.pi
        sw_fn = (lambda phi, fn=self._exact_k_fn: fn(half_pi - phi)) if self._exact_k_fn is not None else None
        return State(
            self.phi_grid,
            tuple(reversed(self.K)),
            self.M_eff,
            tuple((pre, not sw) for pre, sw in self._exact_terms),
            sw_fn,
        )

    def eval_k(self, phi):
        """Evaluate K(phi) exactly when backed by readings or composition, else interpolate."""
        if self._exact_k_fn is not None:
            return self._exact_k_fn(phi)
        if self._exact_terms:
            p_sin, q_cos = math.sin(phi), math.cos(phi)
            k_sum = 0.0
            for pre, sw in self._exact_terms:
                if sw:
                    ki, _, _ = pre.eval_phi_pq(q_cos, p_sin)
                else:
                    ki, _, _ = pre.eval_phi_pq(p_sin, q_cos)
                k_sum += ki
            return k_sum
        n = len(self.phi_grid)
        pos = max(0.0, min(float(n - 1), phi / (0.5 * math.pi) * (n - 1)))
        i0 = int(math.floor(pos))
        i1 = min(n - 1, i0 + 1)
        t = pos - i0
        return (1.0 - t) * self.K[i0] + t * self.K[i1]

    def _eval_k_and_s(self, phi):
        """Exact (K(phi), S(phi)) for local-minimum polishing; finite-diff fallback for grid-only."""
        if self._exact_terms:
            p_sin, q_cos = math.sin(phi), math.cos(phi)
            k_sum = s_sum = 0.0
            for pre, sw in self._exact_terms:
                if sw:
                    ki, si, _ = pre.eval_phi_pq(q_cos, p_sin)
                    si = -si
                else:
                    ki, si, _ = pre.eval_phi_pq(p_sin, q_cos)
                k_sum += ki
                s_sum += si
            return k_sum, s_sum
        eps = 1e-6
        lo = max(0.0, phi - eps)
        hi = min(0.5 * math.pi, phi + eps)
        k_mid = self.eval_k(phi)
        s_est = -0.5 * (self.eval_k(hi) - self.eval_k(lo)) / max(1e-12, hi - lo)
        return k_mid, s_est

    def _polish_extremum(self, lo, hi, *, find_min=True):
        """Golden-section search for exact minimum or maximum of K(phi) on [lo, hi]."""
        invphi = 0.5 * (math.sqrt(5.0) - 1.0)
        invphi2 = 1.0 - invphi
        a, b = lo, hi
        c = a + invphi2 * (b - a)
        d = a + invphi * (b - a)
        fc = self.eval_k(c)
        fd = self.eval_k(d)
        for _ in range(56):
            if b - a <= 1e-14:
                break
            if (fc < fd) if find_min else (fc > fd):
                b, d, fd = d, c, fc
                c = a + invphi2 * (b - a)
                fc = self.eval_k(c)
            else:
                a, c, fc = c, d, fd
                d = a + invphi * (b - a)
                fd = self.eval_k(d)
        mid = 0.5 * (a + b)
        return mid, self.eval_k(mid)

    def _local_minima_phis(self):
        """Find all local-minimum angles of K(phi) on [0, pi/2]."""
        n = len(self.phi_grid)
        phis = [0.0, 0.5 * math.pi]
        for i in range(1, n - 1):
            if self.K[i] <= self.K[i - 1] and self.K[i] <= self.K[i + 1]:
                phi_star, _ = self._polish_extremum(self.phi_grid[i - 1], self.phi_grid[i + 1], find_min=True)
                phis.append(phi_star)
        # Also catch any sharp minimum strictly between two adjacent grid nodes where S flips
        if self._exact_terms:
            s_prev = self._eval_k_and_s(self.phi_grid[0])[1]
            for i in range(n - 1):
                s_next = self._eval_k_and_s(self.phi_grid[i + 1])[1]
                if s_prev >= 0.0 >= s_next and (s_prev - s_next) > 1e-15:
                    lo, hi = self.phi_grid[i], self.phi_grid[i + 1]
                    for _ in range(52):
                        mid = 0.5 * (lo + hi)
                        if self._eval_k_and_s(mid)[1] >= 0.0:
                            lo = mid
                        else:
                            hi = mid
                        if hi - lo <= 1e-14:
                            break
                    phis.append(0.5 * (lo + hi))
                s_prev = s_next
        return phis

    def extrema(self, *, scale=None):
        """Return (point, k_min, k_max, point_is_convention) over [0, pi/2]."""
        if scale is None and self._extrema_cache is not None:
            return self._extrema_cache
        best_phi = 0.0
        best_k = self.eval_k(0.0)
        for phi in self._local_minima_phis():
            kv = self.eval_k(phi)
            if kv < best_k:
                best_k = kv
                best_phi = phi

        # Polish maximum on [0, pi/2]
        n = len(self.phi_grid)
        max_idx = self.K.index(max(self.K))
        lo_m = self.phi_grid[max(0, max_idx - 1)]
        hi_m = self.phi_grid[min(n - 1, max_idx + 1)]
        _, best_max = self._polish_extremum(lo_m, hi_m, find_min=False)
        best_max = max(best_max, self.K[max_idx], self.eval_k(0.0), self.eval_k(0.5 * math.pi))

        if best_max - best_k <= 1e-12 * max(1.0, best_max):
            pt = 1.0 if scale is None else float(scale)
            res = (pt, best_k, best_max, True)
        else:
            res = (_phi_to_mass(best_phi), best_k, best_max, False)
        if scale is None:
            self._extrema_cache = res
        return res

    def k_cutoff(self, alpha=0.05):
        """Exact sublevel cutoff K_cut(alpha): keep m iff K(m) <= K_cut(alpha)."""
        if self.M_eff <= 1.0 + 1e-9 or alpha <= 0.0:
            return math.inf
        _, k_plus, k_max, is_flat = self.extrema()
        if is_flat or k_max <= k_plus:
            return math.inf
        gamma_plus = k_max / max(1e-30, k_plus)
        if gamma_plus <= 1.0 + 1e-15:
            return math.inf
        qF, A = exact_qF_and_A(self.M_eff, alpha)
        if not math.isfinite(qF) or not math.isfinite(A):
            return math.inf
        c_val = qF + A / (gamma_plus - 1.0)
        k_cut_sf = k_plus * (1.0 + c_val / (self.M_eff - 1.0))
        k_cut_gauss = k_plus + chi2_1_ppf(1.0 - alpha)
        return max(k_cut_sf, k_cut_gauss)

    def _ensure_p_table(self):
        if self._p_table is not None:
            return self._p_table
        if self.M_eff <= 1.0 + 1e-9:
            self._p_table = ()
            return self._p_table
        alphas = [
            1e-3, 2e-3, 5e-3, 0.01, 0.02, 0.03, 0.05, 0.075,
            0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.99,
        ]
        table = tuple((a, self.k_cutoff(a)) for a in alphas)
        self._p_table = table
        return table

    def p_at_phi(self, phi):
        """Effective sublevel p-value at angle `phi` (kept at level 1 - alpha iff > alpha)."""
        if self.M_eff <= 1.0 + 1e-9:
            return 1.0
        _, k_plus, k_max, is_flat = self.extrema()
        if is_flat or k_max <= k_plus:
            return 1.0
        kv = self.eval_k(phi)
        if kv <= k_plus + 1e-15:
            return 1.0
        table = self._ensure_p_table()
        # table has increasing alpha, decreasing k_cut
        if kv >= table[0][1]:
            return 0.0
        if kv <= table[-1][1]:
            return 1.0
        # Binary search for bracket where table[lo][1] > kv >= table[hi][1]
        lo, hi = 0, len(table) - 1
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if table[mid][1] > kv:
                lo = mid
            else:
                hi = mid
        a0, k0 = table[lo]
        a1, k1 = table[hi]
        if k0 == k1:
            return a0
        t = (k0 - kv) / (k0 - k1)
        # Log-linear interpolation in alpha
        return math.exp((1.0 - t) * math.log(a0) + t * math.log(a1))

    def p_at_mass(self, m):
        return self.p_at_phi(_mass_to_phi(m))


def _bisect_edge(pred, lo, hi, lo_kept, *, tol=1e-13, max_iter=52):
    for _ in range(max_iter):
        if hi - lo <= tol:
            break
        mid = 0.5 * (lo + hi)
        if pred(mid) == lo_kept:
            lo = mid
        else:
            hi = mid
    return lo if lo_kept else hi


def _extract_sublevel_intervals(state, k_cut):
    """Extract continuous kept intervals {m in [0, inf] : K(m) <= k_cut} with adaptive refinement."""
    if not math.isfinite(k_cut):
        return [(0.0, math.inf)]

    half_pi = 0.5 * math.pi
    coarse_step = state.phi_grid[1] - state.phi_grid[0] if len(state.phi_grid) > 1 else half_pi
    phi_set = set(state.phi_grid)
    for phi_star in state._local_minima_phis():
        phi_set.add(phi_star)
        # Estimate local curvature K''(phi*) via second difference or exact C
        eps = min(1e-5, 0.25 * coarse_step)
        k0 = state.eval_k(phi_star)
        kl = state.eval_k(max(0.0, phi_star - eps))
        kr = state.eval_k(min(half_pi, phi_star + eps))
        curv = max(1.0, (kl + kr - 2.0 * k0) / (eps * eps))
        delta0 = min(coarse_step, max(1e-12, math.sqrt(max(1e-12, k_cut - k0) / curv)))
        for mult in (0.25, 0.5, 1.0, 2.0, 4.0, 8.0):
            step = mult * delta0
            if step >= coarse_step:
                break
            if phi_star - step > 0.0:
                phi_set.add(phi_star - step)
            if phi_star + step < half_pi:
                phi_set.add(phi_star + step)

    phis = sorted(phi_set)

    def is_kept(phi):
        return state.eval_k(phi) <= k_cut

    kept = [is_kept(phi) for phi in phis]
    raw = []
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
        raw.append((lo_phi, hi_phi))
        i += 1

    merged = []
    for lo_phi, hi_phi in raw:
        if merged and lo_phi <= merged[-1][1] + 1e-12:
            merged[-1] = (merged[-1][0], max(merged[-1][1], hi_phi))
        else:
            merged.append((lo_phi, hi_phi))

    return [(_phi_to_mass(lo_phi), _phi_to_mass(hi_phi)) for lo_phi, hi_phi in merged]


# =============================================================================
# Public single-body entry point: e21_probe
# =============================================================================

def e21_probe(readings, *, level=0.95, scale=None, m_eff_mode="chi2", c_sat=1.0, grid=361):
    """Evaluate the E21 purely positive-domain sublevel-set probe on readings or a `State`."""
    alpha = 1.0 - level
    st = readings if isinstance(readings, State) else State.from_readings(
        readings, grid=grid, m_eff_mode=m_eff_mode, c_sat=c_sat
    )
    point, k_min, k_max, is_conv = st.extrema(scale=scale)
    gamma_plus = 1.0 if is_conv or k_max <= k_min else k_max / max(1e-30, k_min)
    k_cut = st.k_cutoff(alpha=alpha)
    intervals = _extract_sublevel_intervals(st, k_cut)
    is_full_ray = len(intervals) == 1 and intervals[0][0] == 0.0 and math.isinf(intervals[0][1])
    return {
        "state": st,
        "point": point,
        "point_is_convention": is_conv,
        "k_min": k_min,
        "k_max": k_max,
        "gamma_plus": gamma_plus,
        "k_cut": k_cut,
        "intervals": intervals,
        "shape": classify_shape(intervals),
        "is_full_ray": is_full_ray,
        "is_empty": len(intervals) == 0,
        "level": level,
        "m_eff": st.M_eff,
    }


# =============================================================================
# Layer-1 Two-body composition (L5 lumping & L14 common force): (K1 □ K2, df_1 + df_2)
# =============================================================================

def _extract_state(obj, *, grid=361):
    if isinstance(obj, State):
        return obj
    if isinstance(obj, dict) and "state" in obj and isinstance(obj["state"], State):
        return obj["state"]
    return State.from_readings(obj, grid=grid)


def _inf_conv_mass(s1, s2, M, m1_star, m2_star, u1, u2):
    """Exact infimal convolution inf_{m1 + m2 = M} (K1(m1) + K2(m2)) on [0, inf]."""
    if u1 and u2:
        return 0.0
    if M <= 0.0:
        return (0.0 if u1 else s1.eval_k(0.0)) + (0.0 if u2 else s2.eval_k(0.0))
    if math.isinf(M):
        k1_min = 0.0 if u1 else s1.extrema()[1]
        k2_min = 0.0 if u2 else s2.extrema()[1]
        k1_inf = 0.0 if u1 else s1.eval_k(0.5 * math.pi)
        k2_inf = 0.0 if u2 else s2.eval_k(0.5 * math.pi)
        return min(k1_inf + k2_min, k1_min + k2_inf)

    def f(m1):
        v1 = 0.0 if u1 else s1.eval_k(_mass_to_phi(m1))
        v2 = 0.0 if u2 else s2.eval_k(_mass_to_phi(M - m1))
        return v1 + v2

    # If one body is uninformative (M_eff <= 1), inf_{m1 in [0, M]} K_other(M - m1) = min_{[0, M]} K_other
    cands = [M * j / 40.0 for j in range(41)]
    for c in (m1_star, M - m2_star):
        if math.isfinite(c) and 0.0 <= c <= M:
            cands.append(c)
    cands.sort()
    best_i = min(range(len(cands)), key=lambda i: f(cands[i]))
    lo = cands[max(0, best_i - 1)]
    hi = cands[min(len(cands) - 1, best_i + 1)]
    invphi = 0.5 * (math.sqrt(5.0) - 1.0)
    invphi2 = 1.0 - invphi
    a, b = lo, hi
    c = a + invphi2 * (b - a)
    d = a + invphi * (b - a)
    fc, fd = f(c), f(d)
    for _ in range(32):
        if b - a <= 1e-11 * max(1.0, M):
            break
        if fc < fd:
            b, d, fd = d, c, fc
            c = a + invphi2 * (b - a)
            fc = f(c)
        else:
            a, c, fc = c, d, fd
            d = a + invphi * (b - a)
            fd = f(d)
    return min(fc, fd, f(0.5 * (a + b)))


def lump_state(first, second, *, grid=361):
    """Layer-1 two-body lumping (L5: M = m1 + m2) -> composed State (K1 □ K2, df_1 + df_2).

    Residual degrees of freedom add: df_res = (M1 - 1) + (M2 - 1), so effective M = M1 + M2 - 1.
    If one body is uninformative (M_eff <= 1), its residual df is 0 and its curve acts as flat 0.
    """
    s1 = _extract_state(first, grid=grid)
    s2 = _extract_state(second, grid=grid)
    u1 = s1.M_eff <= 1.0 + 1e-9
    u2 = s2.M_eff <= 1.0 + 1e-9
    m1_star = s1.extrema()[0]
    m2_star = s2.extrema()[0]
    phi_grid = tuple(0.5 * math.pi * i / (grid - 1) for i in range(grid))

    if u1 and u2:
        return State(phi_grid, tuple(0.0 for _ in phi_grid), 0.0)
    df1 = 0.0 if u1 else max(0.0, s1.M_eff - 1.0)
    df2 = 0.0 if u2 else max(0.0, s2.M_eff - 1.0)
    m_eff_comb = 1.0 + df1 + df2
    exact_fn = lambda phi: _inf_conv_mass(s1, s2, _phi_to_mass(phi), m1_star, m2_star, u1, u2)
    Ks = tuple(exact_fn(phi) for phi in phi_grid)
    return State(phi_grid, Ks, m_eff_comb, (), exact_fn)


def common_force_state(first, second, *, grid=361):
    """Layer-1 two-body common-force composition (L14) via exact L4 swap duality."""
    s1 = _extract_state(first, grid=grid)
    s2 = _extract_state(second, grid=grid)
    return lump_state(s1.swapped(), s2.swapped(), grid=grid).swapped()


def lump(first, second, *, level=0.95, grid=361):
    """Two-body lumping (L5: M = m1 + m2): Layer-1 (K1 □ K2, df1+df2) + Layer-2 E21 cut."""
    s1 = _extract_state(first, grid=grid)
    s2 = _extract_state(second, grid=grid)
    m1_star, _, _, c1 = s1.extrema()
    m2_star, _, _, c2 = s2.extrema()
    comp = lump_state(s1, s2, grid=grid)
    res = e21_probe(comp, level=level)
    res["point"] = m1_star + m2_star
    res["point_is_convention"] = c1 and c2
    return res


def common_force(first, second, *, level=0.95, grid=361):
    """Two-body common-force composition (L14: 1/M = 1/m1 + 1/m2) via exact L4 swap duality."""
    s1 = _extract_state(first, grid=grid)
    s2 = _extract_state(second, grid=grid)
    dual = lump(s1.swapped(), s2.swapped(), level=level, grid=grid)
    inv_intervals = [(_invert_mass(hi), _invert_mass(lo)) for lo, hi in reversed(dual["intervals"])]
    return {
        "state": dual["state"].swapped(),
        "point": _invert_mass(dual["point"]),
        "point_is_convention": dual["point_is_convention"],
        "intervals": inv_intervals,
        "shape": classify_shape(inv_intervals),
        "is_full_ray": dual["is_full_ray"],
        "is_empty": dual["is_empty"],
        "level": level,
        "m_eff": dual["m_eff"],
    }


def lump_known(body, m_known, *, level=0.95):
    """Lump a measured body with a known positive mass m_known (L5: M = m + m_known)."""
    if m_known < 0.0 or not math.isfinite(m_known):
        raise ValueError("m_known must be finite and >= 0")
    res = e21_probe(body, level=level)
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


def common_force_known(body, m_known, *, level=0.95):
    """Common-force composition with a known positive mass m_known (L14: 1/M = 1/m + 1/m_known)."""
    if m_known <= 0.0 or not math.isfinite(m_known):
        raise ValueError("m_known must be finite and > 0")
    s = _extract_state(body)
    dual = lump_known(s.swapped(), 1.0 / m_known, level=level)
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
