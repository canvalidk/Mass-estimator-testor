"""ours37: two-layer purely positive-domain Door B2 probe (E21 + E22 common-geometry proof).

This file is **ours37c** (named 2 Dec 2026; `problems/O18.md`, `tests/test_ours37_versions.py`). Three rules have
gone under the name ours37: `met/ours37a.py` (exploration E21's first commit), `met/ours37b.py` (its second: two
bodies composed before the cut) and this one (the floor and the last coefficient replaced by E22's closed form).
E22's theorems are about the one-body rule of a and b; T85, T86 and T87 are about this file's.
`met/ours37d.py` (2 Dec, R-2026-12-02-4) is this rule without the larger-of-two step in the cut; T88.

NOT the definition. Built from `explore/e21-positive-sublevel` and `explore/e22-ours37-proof`
under `R-2026-11-30-1` (lossless un-cut object vs. lossy quoted cut) and `R-2026-11-30-2`
(single/common-instrument scope). Nothing in `definition/equation.md` is changed.

## Architecture: Two Explicit Layers

### Layer 1 — Lossless Evidence Object (`Evidence`, alias `State`)
Carries only `(K(phi) on [0, pi/2], M_eff)` (equivalently residual degrees of freedom
`df_res = max(0, M_eff - 1)` for a single body, or `df_1 + df_2` when two bodies are composed):
  - Same-body combination (`L25`): `e1 + e2` adds `K(phi)` and `M_eff` componentwise.
  - Two-body lumping (`L5`): `lump_evidence(e1, e2)` computes exact infimal convolution
    `(K_1 □ K_2, df_1 + df_2)` before any cutting (0% Fisher projection tax).
  - Two-body common force (`L14`): `common_force_evidence(e1, e2)` is the exact `L4` swap dual.
  - Count modes (`O7`/`L20` fork):
      * `count_mode="chi2"` (default): `M_eff = sum_i k_i F_{chi2_{2k_i}}(E_i)` (exact `Z` at
        `0/0`, C^inf-smooth, deterministic `M_eff <= M` nesting).
      * `count_mode="exact"`: `M_eff = sum_i k_i` over all declared readings (under shared-fluke,
        even a quiet reading with finite `sigma` carries `k_i` dimensions of fluke information).

### Layer 2 — Lossy Reporting Cut (`quote` / `ours37`)
On the positive physical domain `m = tan(phi) in [0, inf]`:
  k = min_{phi in [0, pi/2]} K(phi)       (always attains 0 excess: R-2026-11-24-4 / -5)
  l = max_{phi in [0, pi/2]} K(phi)
  d = M_eff - 1

At declared level `1 - alpha` (`alpha in (0, 1)`):
  - If `d <= 0` or `l <= k` (flat / all-zero): return full ray `[0, inf]`.
  - Otherwise, using E22's proven closed-form common-geometry bound:
        p    = sqrt(1 - alpha^(2 / d))
        b(c) = (2 p / (1 - p))^2          (strictly decreasing in c, dominates exact Wishart A(c)/d)
        u(c) = F_{1, d; 1 - alpha} / d    (strictly decreasing in c, exact strong-signal Student)
        w(c) = min(1, d)                  (restores continuity across c = 1 on fading agreeing pairs)
        D*   = max( chi2_1(1 - alpha) / w(c),  u(c) * k + b(c) * k^2 / (l - k) )
    Keep `m in [0, inf]` iff `K(m) <= min(l, k + D*)`.

## Properties
  1. Always non-empty: `K(m*) = k` always passes, with a finite-mass neighborhood (fixes T82 (19) & (15)).
  2. Never keeps a worse-fitting mass while rejecting a better one (no hilltop ghosts; cleanly
     splits strong anti-aligned data into 2 disjoint segments `[0, m_lo] U [m_hi, inf]`).
  3. Proven >= `1 - alpha` coverage on common-geometry instruments at every signal and every shared
     error radius, including fractional `M_eff <= M` (E22 `explore/e22_common_signal.md` & `b(c)`).
  4. Exact `L4`/`L16` tie handling: returns the full `minimizers` tuple; on exact symmetric ties
     (e.g. `{0, inf}` on equal-energy anti-aligned 3D), marks `point_is_convention=True` instead of
     silently breaking the tie asymmetrically.
  5. Exact continuous adaptive refinement & bisection (immune to T82 (20)-(21) fixed-grid misses).
  6. Exact Layer-1 two-body composition `(K_1 □ K_2, df_1 + df_2)` eliminates the ~20% Fisher tax.

## Changed 2 Dec 2026 (Claude; `tests/test_ours37_units.py`, `problems/O18.md`)

The rule is unchanged. The searches for the least, the greatest and the ends of the kept set were made in an
angle measured in the units in use, to fixed tolerances; under a change of units (the force unit by 2^-47) three
readings that agree exactly returned one point that was not their own fit (found by E22 in E21's code). Now:
  - the chart is in noise units, m = scale * tan(phi), `scale` being `declared_scale` of the readings (exact
    zero readings left out, so appending one moves nothing);
  - each half of the arc is searched on the chart where it lies next to zero (masses above the scale on the
    swapped chart), with tolerances relative to the angle;
  - a tie between two least values is judged against the least itself;
  - where every mass is kept, the convention for the point is the declared scale (it was the number 1).
An `Evidence` carries its chart's `scale`; `k_at_mass`, `mass_at` and `angle_of` go between masses and angles.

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
# Exact special functions & E22 closed-form common-geometry calibration
# =============================================================================

def _beta_cosine_sf(cos2, df):
    """Exact P(Beta(1/2, df/2) >= cos2) for any real df > 0."""
    if cos2 <= 0.0 or df <= 0.0:
        return 1.0
    if cos2 >= 1.0:
        return 0.0
    return reg_inc_beta(0.5 * df, 0.5, max(0.0, 1.0 - cos2))


@lru_cache(maxsize=2048)
def _f_ppf_cached(level_key, df2_key):
    level = level_key * 1e-9
    df2 = df2_key * 1e-6
    alpha = 1.0 - level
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


def f_ppf_1_df2(level, df2):
    """Exact upper quantile F_{1, df2}(level) for any real df2 > 0."""
    if df2 <= 1e-9 or level >= 1.0:
        return math.inf
    if level <= 0.0:
        return 0.0
    return _f_ppf_cached(round(level * 1e9), round(df2 * 1e6))


@lru_cache(maxsize=256)
def _chi2_1_ppf_cached(level_key):
    level = level_key * 1e-9
    alpha = 1.0 - level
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


def chi2_1_ppf(level):
    """Exact upper quantile chi2_1(level) = (Phi^{-1}((1 + level)/2))^2."""
    if level >= 1.0:
        return math.inf
    if level <= 0.0:
        return 0.0
    return _chi2_1_ppf_cached(round(level * 1e9))


def closed_form_u_b_w(m_eff, alpha=0.05):
    """E22's exact closed-form monotone calibration (u(c), b(c), w(c)) for c = m_eff > 1.

    d = c - 1 > 0
    u(c) = F_{1, d; 1 - alpha} / d
    p    = sqrt(1 - alpha^(2 / d))
    b(c) = (2 p / (1 - p))^2
    w(c) = min(1, d)
    """
    d = m_eff - 1.0
    if d <= 1e-9 or alpha <= 0.0:
        return math.inf, math.inf, 0.0
    if alpha >= 1.0:
        return 0.0, 0.0, min(1.0, d)
    qF = f_ppf_1_df2(1.0 - alpha, d)
    u = qF / d if math.isfinite(qF) else math.inf
    # Use log/expm1 for numerical stability when alpha^(2/d) is tiny
    log_a = (2.0 / d) * math.log(alpha)
    if log_a < -700.0:
        b = math.inf
    else:
        one_minus_a = -math.expm1(log_a)
        p = math.sqrt(max(0.0, one_minus_a))
        if p >= 1.0 - 1e-15:
            b = math.inf
        else:
            r = 2.0 * p / (1.0 - p)
            b = r * r
    w = min(1.0, d)
    return u, b, w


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


def declared_scale(readings):
    """A mass scale from the declared covariances: the geometric mean over the readings of
    sqrt(trace(cov_FF) / trace(cov_aa)). It carries the units of mass, so a chart m = scale * tan(phi)
    built on it gives the same angles in every choice of units. Exact zero readings are left out when
    any other reading is present, so that appending one cannot move the chart (L20); nothing else of the
    data enters."""
    used = [r for r in readings if not r.is_exact_zero] or list(readings)
    logs = []
    for r in used:
        d = r.dimension
        tr_f = math.fsum(r.cov[i][i] for i in range(d))
        tr_a = math.fsum(r.cov[d + i][d + i] for i in range(d))
        logs.append(0.5 * (math.log(tr_f) - math.log(tr_a)))
    return math.exp(math.fsum(logs) / len(logs)) if logs else 1.0


def _invert_mass(m):
    if m <= 0.0:
        return math.inf
    if math.isinf(m):
        return 0.0
    return 1.0 / m


# =============================================================================
# Layer 1 — Lossless Evidence Object: (K(phi) on [0, pi/2], M_eff)
# =============================================================================

@dataclass
class Evidence:
    """Layer-1 lossless evidence object: 2-piece L25(b) additive monoid (K(phi), M_eff).

    For a single body, `df_res = max(0.0, M_eff - 1.0)` is the residual degrees of freedom.
    - Same-body blocks combine by exact addition: `e1 + e2`.
    - Two bodies lump by exact infimal convolution: `lump_evidence(e1, e2)` -> `(K_1 □ K_2, df_1 + df_2)`.
    - Common force is the exact L4 swap dual: `common_force_evidence(e1, e2)`.
    """
    phi_grid: tuple
    K: tuple
    M_eff: float
    _exact_terms: tuple = field(default=(), repr=False, compare=False)
    _exact_k_fn: object = field(default=None, repr=False, compare=False)
    _extrema_cache: tuple = field(default=None, repr=False, compare=False)
    # The chart: the mass at angle phi is scale * tan(phi). `from_readings` sets it to the declared
    # scale and works in those units, so every search below runs on unit-free angles (L3; 2 Dec 2026).
    scale: float = 1.0

    @property
    def df_res(self):
        return max(0.0, self.M_eff - 1.0)

    def mass_at(self, phi):
        """The mass at chart angle phi (0 at 0, inf at pi/2)."""
        m = _phi_to_mass(phi)
        return m if (m == 0.0 or math.isinf(m)) else self.scale * m

    def angle_of(self, m):
        """The chart angle of a mass in [0, inf]."""
        if m <= 0.0:
            return 0.0
        if math.isinf(m):
            return 0.5 * math.pi
        return math.atan(m / self.scale)

    def k_at_mass(self, m):
        return self.eval_k(self.angle_of(m))

    def _mass_above(self, psi):
        """The mass at angle psi of the swapped chart: inf at 0, the scale at pi/4."""
        return math.inf if psi <= 0.0 else self.scale / math.tan(psi)

    def on_scale(self, scale):
        """The same evidence on a chart with another scale (the curve as a function of mass is unchanged)."""
        if scale == self.scale:
            return self
        if self._exact_k_fn is None and all(x == 0.0 for x in self.K) and not self._exact_terms:
            return Evidence(self.phi_grid, self.K, self.M_eff, (), None, scale=scale)       # nothing but zero readings
        if self._exact_k_fn is None and self._exact_terms:
            # backed by readings: put the readings themselves in the new units, so the curve stays exact
            terms = tuple((_SpanPre(pre.reading.scaled((scale / self.scale) if sw else (self.scale / scale))), sw)
                          for pre, sw in self._exact_terms)
            moved = Evidence(self.phi_grid, self.K, self.M_eff, terms, None, scale=scale)
            return Evidence(self.phi_grid, tuple(moved.eval_k(phi) for phi in self.phi_grid), self.M_eff, terms, None,
                            scale=scale)
        ratio = scale / self.scale
        half_pi = 0.5 * math.pi

        def fn(phi, src=self, ratio=ratio):
            if phi <= 0.0:
                return src.eval_k(0.0)
            if phi >= half_pi - 1e-15:
                return src.eval_k(half_pi)
            return src.eval_k(math.atan(ratio * math.tan(phi)))

        return Evidence(self.phi_grid, tuple(fn(phi) for phi in self.phi_grid), self.M_eff, (), fn, scale=scale)

    @classmethod
    def from_readings(cls, readings, *, grid=361, count_mode="chi2", scale=None):
        phi_grid = tuple(0.5 * math.pi * i / (grid - 1) for i in range(grid))
        adapted = [adapt_reading(r) for r in readings]
        chart = declared_scale(adapted) if scale is None else float(scale)
        if not (chart > 0.0 and math.isfinite(chart)):
            raise ValueError("scale must be finite and positive")
        # forces in units of `chart` times the acceleration unit: the mass in these units is tan(phi)
        pres = [_SpanPre(r if chart == 1.0 else r.scaled(1.0 / chart)) for r in adapted]
        M_eff = 0.0
        for pre in pres:
            if count_mode == "exact":
                M_eff += float(pre.k)
            elif count_mode == "chi2":
                if pre.is_exact_zero:
                    continue
                ei = sum(x * x for x in pre.zW)
                if ei > 0.0:
                    M_eff += pre.k * (1.0 - chi2_sf(ei, 2 * pre.k))
            else:
                raise ValueError(f"Unknown count_mode: {count_mode!r} (expected 'chi2' or 'exact')")

        Ks = []
        for phi in phi_grid:
            p_sin, q_cos = math.sin(phi), math.cos(phi)
            k_sum = 0.0
            for pre in pres:
                if not pre.is_exact_zero:
                    ki, _, _ = pre.eval_phi_pq(p_sin, q_cos)
                    k_sum += ki
            Ks.append(k_sum)
        exact_terms = tuple((pre, False) for pre in pres if not pre.is_exact_zero)
        return cls(phi_grid, tuple(Ks), M_eff, exact_terms, scale=chart)

    def combine(self, other):
        if self.phi_grid != other.phi_grid:
            raise ValueError("phi_grid mismatch between Evidence objects")
        other = other.on_scale(self.scale)
        self_zero = all(x == 0.0 for x in self.K)
        other_zero = all(x == 0.0 for x in other.K)
        if self._exact_k_fn is not None or other._exact_k_fn is not None:
            fn = lambda phi, a=self, b=other: a.eval_k(phi) + b.eval_k(phi)
            exact_terms = ()
        else:
            fn = None
            exact_terms = (
                self._exact_terms + other._exact_terms
                if (self._exact_terms or self_zero) and (other._exact_terms or other_zero)
                else ()
            )
        return Evidence(
            self.phi_grid,
            tuple(a + b for a, b in zip(self.K, other.K)),
            self.M_eff + other.M_eff,
            exact_terms,
            fn,
            scale=self.scale,
        )

    def __add__(self, other):
        return self.combine(other)

    def swapped(self):
        """Exact L4 swap dual (F <-> a, m -> 1/m, phi -> pi/2 - phi)."""
        half_pi = 0.5 * math.pi
        sw_fn = (lambda phi, fn=self._exact_k_fn: fn(half_pi - phi)) if self._exact_k_fn is not None else None
        return Evidence(
            self.phi_grid,
            tuple(reversed(self.K)),
            self.M_eff,
            tuple((pre, not sw) for pre, sw in self._exact_terms),
            sw_fn,
            scale=1.0 / self.scale,
        )

    def eval_k(self, phi):
        """Evaluate K(phi) exactly when backed by readings or composition, else interpolate."""
        if self._exact_k_fn is not None:
            return self._exact_k_fn(phi)
        if self._exact_terms:
            p_sin, q_cos = math.sin(phi), math.cos(phi)
            k_sum = 0.0
            for pre, sw in self._exact_terms:
                ki, _, _ = pre.eval_phi_pq(q_cos, p_sin) if sw else pre.eval_phi_pq(p_sin, q_cos)
                k_sum += ki
            return k_sum
        n = len(self.phi_grid)
        pos = max(0.0, min(float(n - 1), phi / (0.5 * math.pi) * (n - 1)))
        i0 = int(math.floor(pos))
        i1 = min(n - 1, i0 + 1)
        t = pos - i0
        return (1.0 - t) * self.K[i0] + t * self.K[i1]

    def _eval_s(self, phi):
        if self._exact_terms:
            p_sin, q_cos = math.sin(phi), math.cos(phi)
            s_sum = 0.0
            for pre, sw in self._exact_terms:
                if sw:
                    _, si, _ = pre.eval_phi_pq(q_cos, p_sin)
                    s_sum -= si
                else:
                    _, si, _ = pre.eval_phi_pq(p_sin, q_cos)
                    s_sum += si
            return s_sum
        eps = 1e-6
        lo = max(0.0, phi - eps)
        hi = min(0.5 * math.pi, phi + eps)
        return -0.5 * (self.eval_k(hi) - self.eval_k(lo)) / max(1e-12, hi - lo)

    def _polish_extremum(self, lo, hi, *, find_min=True):
        invphi = 0.5 * (math.sqrt(5.0) - 1.0)
        invphi2 = 1.0 - invphi
        a, b = lo, hi
        c = a + invphi2 * (b - a)
        d = a + invphi * (b - a)
        fc, fd = self.eval_k(c), self.eval_k(d)
        for _ in range(120):
            if b - a <= 1e-14 * b:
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
        n = len(self.phi_grid)
        phis = [0.0, 0.5 * math.pi]
        for i in range(1, n - 1):
            if self.K[i] <= self.K[i - 1] and self.K[i] <= self.K[i + 1]:
                phi_star, _ = self._polish_extremum(self.phi_grid[i - 1], self.phi_grid[i + 1], find_min=True)
                phis.append(phi_star)
        if self._exact_terms:
            s_prev = self._eval_s(self.phi_grid[0])
            for i in range(n - 1):
                s_next = self._eval_s(self.phi_grid[i + 1])
                if s_prev >= 0.0 >= s_next and (s_prev - s_next) > 1e-15:
                    lo, hi = self.phi_grid[i], self.phi_grid[i + 1]
                    for _ in range(200):
                        mid = 0.5 * (lo + hi)
                        if not (lo < mid < hi):
                            break
                        if self._eval_s(mid) >= 0.0:
                            lo = mid
                        else:
                            hi = mid
                        if hi - lo <= 1e-15 * hi:
                            break
                    phis.append(0.5 * (lo + hi))
                s_prev = s_next
        return phis

    def extrema(self, *, scale=None):
        """Return (point, k_min, k_max, point_is_convention, minimizers) over [0, pi/2].

        On a unique global minimum, `point` is that mass (`point_is_convention=False`) and
        `minimizers` is `(point,)`. On an exact tie (e.g. symmetric anti-aligned `{0, inf}`) or
        flat curve, `point_is_convention=True`, `point` is `scale` (default: the chart's scale, the
        declared scale of the readings, which is the L4 reciprocal fixed point in noise units and
        follows a change of units), and `minimizers` carries all distinct minimizing masses.
        """
        if scale is None and self._extrema_cache is not None:
            return self._extrema_cache

        # Each half of the arc is searched on the chart in which it lies next to zero: masses up to the
        # scale on this chart, masses above it on the swapped one (angle psi, mass = scale / tan psi).
        # A minimum at a very large mass is then placed to as many digits as one at a very small mass.
        quarter = 0.25 * math.pi + 1e-9
        mirror = self.swapped()
        cands = [(self.mass_at(phi), self.eval_k(phi)) for phi in self._local_minima_phis() if phi <= quarter]
        cands += [(self._mass_above(psi), mirror.eval_k(psi)) for psi in mirror._local_minima_phis() if psi <= quarter]
        best_k = min(kv for _, kv in cands)

        n = len(self.phi_grid)
        max_idx = self.K.index(max(self.K))
        lo_m = self.phi_grid[max(0, max_idx - 1)]
        hi_m = self.phi_grid[min(n - 1, max_idx + 1)]
        _, best_max = self._polish_extremum(lo_m, hi_m, find_min=False)
        best_max = max(best_max, self.K[max_idx], self.eval_k(0.0), self.eval_k(0.5 * math.pi))

        if best_max - best_k <= 1e-12 * max(1.0, best_max):
            pt = self.scale if scale is None else float(scale)
            res = (pt, best_k, best_max, True, (0.0, math.inf))
            if scale is None:
                self._extrema_cache = res
            return res

        # Collect all distinct global minimizer angles (handles symmetric ties like {0, inf})
        # A tie is two least values equal to rounding. The tolerance is set by the least itself: one set by
        # the greatest value would call K = 3 at infinite mass a tie with K = 0 at a finite one once the
        # push is strong (measured against an 80-digit reference, K keeps its digits to sizes of 1e16).
        tol_k = 1e-9 * max(1.0, best_k)
        masses = sorted(m for m, kv in cands if kv <= best_k + tol_k)
        distinct = []
        for m in masses:
            last = distinct[-1] if distinct else None
            same = last is not None and (m == last or (math.isfinite(m) and m - last <= 1e-6 * m))
            if not same:
                distinct.append(m)
        minimizers = tuple(distinct)

        if len(minimizers) == 1:
            res = (minimizers[0], best_k, best_max, False, minimizers)
        else:
            pt = self.scale if scale is None else float(scale)
            res = (pt, best_k, best_max, True, minimizers)
        if scale is None:
            self._extrema_cache = res
        return res


# Backwards-friendly alias matching ours36's naming
State = Evidence


# =============================================================================
# Layer-1 Two-Body Composition: (K_1 □ K_2, df_1 + df_2)
# =============================================================================

def _extract_evidence(obj, *, grid=361, count_mode="chi2"):
    if isinstance(obj, Evidence):
        return obj
    if isinstance(obj, dict) and "state" in obj and isinstance(obj["state"], Evidence):
        return obj["state"]
    if isinstance(obj, dict) and "evidence" in obj and isinstance(obj["evidence"], Evidence):
        return obj["evidence"]
    return Evidence.from_readings(obj, grid=grid, count_mode=count_mode)


def _inf_conv_mass(e1, e2, M, m1_cands, m2_cands, u1, u2):
    """Exact infimal convolution inf_{m1 + m2 = M} (K1(m1) + K2(m2)) on [0, inf]."""
    if u1 and u2:
        return 0.0
    if M <= 0.0:
        return (0.0 if u1 else e1.eval_k(0.0)) + (0.0 if u2 else e2.eval_k(0.0))
    if math.isinf(M):
        k1_min = 0.0 if u1 else e1.extrema()[1]
        k2_min = 0.0 if u2 else e2.extrema()[1]
        k1_inf = 0.0 if u1 else e1.eval_k(0.5 * math.pi)
        k2_inf = 0.0 if u2 else e2.eval_k(0.5 * math.pi)
        return min(k1_inf + k2_min, k1_min + k2_inf)

    def f(m1):
        v1 = 0.0 if u1 else e1.k_at_mass(m1)
        v2 = 0.0 if u2 else e2.k_at_mass(M - m1)
        return v1 + v2

    cands = [M * j / 40.0 for j in range(41)]
    for c in m1_cands:
        if math.isfinite(c) and 0.0 <= c <= M:
            cands.append(c)
    for c in m2_cands:
        if math.isfinite(c) and 0.0 <= M - c <= M:
            cands.append(M - c)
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
        if b - a <= 1e-11 * M:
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


def lump_evidence(first, second, *, grid=361, count_mode="chi2"):
    """Layer-1 two-body lumping (L5: M = m1 + m2) -> Evidence(K1 □ K2, df_1 + df_2)."""
    e1 = _extract_evidence(first, grid=grid, count_mode=count_mode)
    e2 = _extract_evidence(second, grid=grid, count_mode=count_mode)
    u1 = e1.M_eff <= 1.0 + 1e-9
    u2 = e2.M_eff <= 1.0 + 1e-9
    phi_grid = tuple(0.5 * math.pi * i / (grid - 1) for i in range(grid))
    # Masses add, so the composite's chart is set by the sum of the parts' best masses: its own least then
    # sits near the middle of the arc, where the grid can see it (a composite has no score to search with).
    def _chart_mass(e):
        point = e.extrema()[0]
        return point if 0.0 < point < math.inf else e.scale

    chart = _chart_mass(e1) + _chart_mass(e2)
    if u1 and u2:
        return Evidence(phi_grid, tuple(0.0 for _ in phi_grid), 0.0, scale=chart)
    m1_mins = e1.extrema()[4]
    m2_mins = e2.extrema()[4]
    df1 = 0.0 if u1 else e1.df_res
    df2 = 0.0 if u2 else e2.df_res
    m_eff_comb = 1.0 + df1 + df2
    def exact_fn(phi):
        total = _phi_to_mass(phi)
        if 0.0 < total < math.inf:
            total *= chart
        return _inf_conv_mass(e1, e2, total, m1_mins, m2_mins, u1, u2)

    Ks = tuple(exact_fn(phi) for phi in phi_grid)
    return Evidence(phi_grid, Ks, m_eff_comb, (), exact_fn, scale=chart)


def common_force_evidence(first, second, *, grid=361, count_mode="chi2"):
    """Layer-1 two-body common-force composition (L14) via exact L4 swap duality."""
    e1 = _extract_evidence(first, grid=grid, count_mode=count_mode)
    e2 = _extract_evidence(second, grid=grid, count_mode=count_mode)
    return lump_evidence(e1.swapped(), e2.swapped(), grid=grid, count_mode=count_mode).swapped()


# =============================================================================
# Layer 2 — Lossy Reporting Cut: quote(evidence, level=0.95)
# =============================================================================

def _bisect_edge(pred, lo, hi, lo_kept, *, tol=1e-13, max_iter=200):
    """`tol` is relative to the angle, so an end near zero mass is found to the same number of digits."""
    for _ in range(max_iter):
        if hi - lo <= tol * hi:
            break
        mid = 0.5 * (lo + hi)
        if not (lo < mid < hi):
            break
        if pred(mid) == lo_kept:
            lo = mid
        else:
            hi = mid
    return lo if lo_kept else hi


def _extract_sublevel_intervals(evidence, k_cut):
    """Kept intervals {m in [0, inf] : K(m) <= k_cut}. Masses up to the chart's scale are found on the
    chart itself and masses above it on the swapped chart, so both ends of the arc lie next to zero
    where an angle keeps its digits (E22's export audit; tests/test_ours37_units.py)."""
    if not math.isfinite(k_cut):
        return [(0.0, math.inf)]
    quarter = 0.25 * math.pi
    lower = [(evidence.mass_at(lo), evidence.mass_at(min(hi, quarter)))
             for lo, hi in _kept_angle_intervals(evidence, k_cut) if lo <= quarter]
    upper = sorted((evidence._mass_above(min(hi, quarter)), evidence._mass_above(lo))
                   for lo, hi in _kept_angle_intervals(evidence.swapped(), k_cut) if lo <= quarter)
    s = evidence.scale
    if lower and upper and lower[-1][1] >= s * (1.0 - 1e-9) and upper[0][0] <= s * (1.0 + 1e-9):
        lower[-1] = (lower[-1][0], upper[0][1])
        upper = upper[1:]
    return lower + upper


def _kept_angle_intervals(evidence, k_cut):
    """Merged chart-angle intervals where K <= k_cut, with adaptive refinement round each local least."""
    half_pi = 0.5 * math.pi
    coarse_step = evidence.phi_grid[1] - evidence.phi_grid[0] if len(evidence.phi_grid) > 1 else half_pi
    phi_set = set(evidence.phi_grid)
    for phi_star in evidence._local_minima_phis():
        phi_set.add(phi_star)
        eps = min(1e-5, 0.25 * coarse_step)
        k0 = evidence.eval_k(phi_star)
        kl = evidence.eval_k(max(0.0, phi_star - eps))
        kr = evidence.eval_k(min(half_pi, phi_star + eps))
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
        return evidence.eval_k(phi) <= k_cut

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

    return merged


def quote(evidence, *, level=0.95, scale=None):
    """Layer-2 lossy reporting cut of a Layer-1 `Evidence` object at confidence `level`."""
    alpha = 1.0 - level
    point, k_min, k_max, is_conv, minimizers = evidence.extrema(scale=scale)
    d = evidence.M_eff - 1.0
    is_flat = (k_max - k_min) <= 1e-12 * max(1.0, k_max)

    if d <= 1e-9 or is_flat or alpha <= 0.0:
        k_cut = math.inf
        gamma_plus = 1.0
    else:
        gamma_plus = k_max / max(1e-30, k_min)
        u, b, w = closed_form_u_b_w(evidence.M_eff, alpha)
        q_chi = chi2_1_ppf(level)
        if not math.isfinite(u) or not math.isfinite(b) or w <= 0.0:
            k_cut = math.inf
        else:
            d_gauss = q_chi / w
            d_sf = u * k_min + b * (k_min * k_min) / max(1e-30, k_max - k_min)
            d_star = max(d_gauss, d_sf)
            k_cut = min(k_max, k_min + d_star)
            if k_cut >= k_max - 1e-12 * max(1.0, k_max):
                k_cut = math.inf

    intervals = _extract_sublevel_intervals(evidence, k_cut)
    is_full_ray = len(intervals) == 1 and intervals[0][0] == 0.0 and math.isinf(intervals[0][1])
    return {
        "evidence": evidence,
        "state": evidence,
        "point": point,
        "point_is_convention": is_conv,
        "minimizers": minimizers,
        "k_min": k_min,
        "k_max": k_max,
        "gamma_plus": gamma_plus,
        "k_cut": k_cut,
        "intervals": intervals,
        "shape": classify_shape(intervals),
        "is_full_ray": is_full_ray,
        "is_empty": len(intervals) == 0,
        "level": level,
        "m_eff": evidence.M_eff,
        "df_res": evidence.df_res,
    }


def ours37(readings, *, level=0.95, scale=None, count_mode="chi2", grid=361):
    """Evaluate the two-layer `ours37` probe on readings or an `Evidence` object."""
    ev = readings if isinstance(readings, Evidence) else Evidence.from_readings(
        readings, grid=grid, count_mode=count_mode
    )
    return quote(ev, level=level, scale=scale)


def lump(first, second, *, level=0.95, count_mode="chi2", grid=361):
    """Two-body lumping (L5: M = m1 + m2): Layer-1 `lump_evidence` + Layer-2 `quote`."""
    e1 = _extract_evidence(first, grid=grid, count_mode=count_mode)
    e2 = _extract_evidence(second, grid=grid, count_mode=count_mode)
    comp = lump_evidence(e1, e2, grid=grid, count_mode=count_mode)
    return quote(comp, level=level)


def common_force(first, second, *, level=0.95, count_mode="chi2", grid=361):
    """Two-body common-force (L14: 1/M = 1/m1 + 1/m2): exact L4 swap dual."""
    e1 = _extract_evidence(first, grid=grid, count_mode=count_mode)
    e2 = _extract_evidence(second, grid=grid, count_mode=count_mode)
    comp = common_force_evidence(e1, e2, grid=grid, count_mode=count_mode)
    return quote(comp, level=level)


def lump_known(body, m_known, *, level=0.95, count_mode="chi2"):
    """Lump a measured body with a known positive mass m_known (L5: M = m + m_known)."""
    if m_known < 0.0 or not math.isfinite(m_known):
        raise ValueError("m_known must be finite and >= 0")
    res = ours37(body, level=level, count_mode=count_mode)
    shifted = [(lo + m_known, hi + m_known) for lo, hi in res["intervals"]]
    return {
        "point": res["point"] + m_known,
        "point_is_convention": res["point_is_convention"],
        "minimizers": tuple(m + m_known for m in res["minimizers"]),
        "intervals": shifted,
        "shape": classify_shape(shifted),
        "is_full_ray": False,
        "is_empty": len(shifted) == 0,
        "level": level,
    }


def common_force_known(body, m_known, *, level=0.95, count_mode="chi2"):
    """Common-force composition with a known positive mass m_known (L14: 1/M = 1/m + 1/m_known)."""
    if m_known <= 0.0 or not math.isfinite(m_known):
        raise ValueError("m_known must be finite and > 0")
    ev = _extract_evidence(body, count_mode=count_mode)
    dual = lump_known(ev.swapped(), 1.0 / m_known, level=level, count_mode=count_mode)
    inv_intervals = [(_invert_mass(hi), _invert_mass(lo)) for lo, hi in reversed(dual["intervals"])]
    return {
        "point": _invert_mass(dual["point"]),
        "point_is_convention": dual["point_is_convention"],
        "minimizers": tuple(_invert_mass(m) for m in reversed(dual["minimizers"])),
        "intervals": inv_intervals,
        "shape": classify_shape(inv_intervals),
        "is_full_ray": False,
        "is_empty": len(inv_intervals) == 0,
        "level": level,
    }
