"""One fluke size shared by the whole series (T82 (9) to (12); problems/O14.md, 29 Nov).

Measurements for the harvest of exploration E19 (`explore/e19-door-b-shared-fluke`, Antigravity with Can,
28 Nov; its E19-1 and E19-2), written from main's own curve and score and not from the branch's code.

    python tools/shared_fluke_size.py            # the tables quoted in T82 (9) to (12)

Four things are computed (the fourth, `kept_by_fluke_size`, with every sigma right: R-2026-11-29-1).

1. `coverage`: how often Student's test (T82 (3)) and the bell (T45) keep the true mass when the errors, in
   noise units, are spherical across the whole series (one size shared by every reading), and when each
   reading has a size of its own.
2. `floor_bound`: for direct scalar readings, the least width any rule can give to some pair that agrees at
   least as well as a stated one, if it keeps the true mass at its level under every common inflation of
   the noise of 1 or more.
3. `lr_under_a_floor`: the likelihood-ratio rule when the common inflation is known to be 1 or more, its
   exact cut, and its width beside the joined rule of T82 (4).
"""
import math
import sys
from pathlib import Path

import numpy as np
from scipy import optimize, stats

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from met.conditional_score import gaussian_score_test    # noqa: E402
from met.evidence import Curve                           # noqa: E402
from met.full import Reading                             # noqa: E402

SHARED = ("gaussian", "shared_cauchy", "shared_t3", "shared_ball")
OWN = ("own_cauchy", "own_t3")
LAWS = SHARED + OWN


def _sizes(rng, law, n, dim):
    """The factor on each reading's Gaussian draw. Shared laws give every reading the same factor; the ball
    is handled by the caller (it fixes the length of the whole stacked draw)."""
    if law == "gaussian" or law == "shared_ball":
        return np.ones(n)
    if law == "shared_cauchy":
        return np.full(n, 1.0 / math.sqrt(rng.chisquare(1)))
    if law == "shared_t3":
        return np.full(n, math.sqrt(3.0 / rng.chisquare(3)))
    if law == "own_cauchy":
        return 1.0 / np.sqrt(rng.chisquare(1, size=n))
    if law == "own_t3":
        return np.sqrt(3.0 / rng.chisquare(3, size=n))
    raise ValueError(law)


def series(rng, mass, law, sizes=(3, 2, 3, 1, 2), d=3, signal=1.5):
    """Readings on the full type (correlated covariances, declared subspaces), as in
    tests/test_common_scale_discount.py, with the error law chosen. `signal` is the length of each true
    acceleration; 0 gives readings that are noise alone."""
    n = len(sizes)
    draws = rng.normal(size=(n, 2 * d))
    if law == "shared_ball":                              # uniform in a ball of the whole series' dimension
        dim = draws.size
        draws *= math.sqrt(dim + 2.0) * rng.uniform() ** (1.0 / dim) / np.linalg.norm(draws)
    factors = _sizes(rng, law, n, draws.size)
    out = []
    for k, g, f in zip(sizes, draws, factors):
        q, _ = np.linalg.qr(rng.normal(size=(d, d)))
        sub = q[:, :k]
        a = sub @ rng.normal(size=k)
        a *= signal / np.linalg.norm(a)
        mix = rng.normal(size=(2 * d, 2 * d))
        cov = 0.3 * (mix @ mix.T) / (2 * d) + np.diag([0.04] * d + [0.01] * d)
        cov = 0.5 * (cov + cov.T)
        y = np.concatenate([mass * a, a]) + f * np.linalg.cholesky(cov) @ g
        out.append(Reading(y[:d], y[d:], cov, subspace=sub))
    return out


def student(readings, mass):
    """T82 (3) from main's curve and score: t = Z sqrt((M - 1) / (K - Z^2)), with its degrees and Z."""
    k = float(Curve(readings)(mass))
    z = gaussian_score_test(readings, mass)["normal_score"]
    dof = sum(r.subspace.shape[1] for r in readings) - 1
    return z * math.sqrt(dof / max(k - z * z, 1e-300)), dof, z


def coverage(law, n=4000, seed=1, mass=2.0, sizes=(3, 2, 3, 1, 2), signal=1.5):
    """Fractions of series in which Student's test and the bell keep the true mass at 95%."""
    rng = np.random.default_rng(seed)
    kept_t = kept_z = 0
    for _ in range(n):
        t, dof, z = student(series(rng, mass, law, sizes=sizes, signal=signal), mass)
        kept_t += abs(t) <= stats.t.ppf(0.975, dof)
        kept_z += abs(z) <= 1.959963984540054
    return kept_t / n, kept_z / n


# --- every sigma right: the level by the size of the fluke that happened ------------------------------------

BANDS = (0.0, 0.5, 0.85, 0.95, 0.99, 1.0)


def kept_by_fluke_size(m=2, n=2_000_000, seed=5):
    """Every declared sigma exactly right. Direct readings with m leftover directions: at the true mass the
    score Z ~ N(0, 1) and the rest of the leftover W^2 ~ chi2(m - 1), independent; the whole fluke that
    happened is R^2 = Z^2 + W^2, the curve's height at the true mass. Returns, overall and in bands of R^2
    (BANDS, as quantiles), the fraction of series in which the bell (|Z| <= 1.96) and Student's test
    (T82 (3)) keep the true mass, and the share of series holding all the bell's misses."""
    rng = np.random.default_rng(seed)
    z = rng.normal(size=n)
    w2 = rng.chisquare(m - 1, size=n)
    r2 = z * z + w2
    bell = np.abs(z) <= 1.959963984540054
    student_ = np.abs(z * np.sqrt((m - 1) / w2)) <= stats.t.ppf(0.975, m - 1)
    edges = np.quantile(r2, BANDS)
    edges[-1] = np.inf
    rows = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        sel = (r2 >= lo) & (r2 < hi)
        rows.append((float(bell[sel].mean()), float(student_[sel].mean())))
    large = r2 > 1.959963984540054 ** 2
    return {"overall": (float(bell.mean()), float(student_.mean())), "bands": rows,
            "share_large": float(large.mean()), "bell_misses_in_large": float(1.0 - bell[large].mean())}


def bell_given_fluke_size(r):
    """Two direct readings, exactly: given a fluke of size r the direction is uniform on the circle."""
    return 1.0 - 2.0 / math.pi * math.acos(min(1.0, 1.959963984540054 / r))


# --- the floor on the width of an agreeing pair -----------------------------------------------------------

def floor_bound(w0, m=2, alpha=0.05):
    """Direct scalar readings; X the normal score at the true mass, W the leftover's root (m - 1 degrees).
    Under a common inflation v they are independent, X ~ N(0, v) and W^2 ~ v chi2(m - 1). A rule keeps a
    mass when |X| <= B(W). If it rejects the true mass with probability at most alpha for every v >= 1 then

        alpha >= P_v(|X| > B(W), W <= w0) >= P_v(W <= w0) * P_v(|X| > sup_{w <= w0} B(w)),

    so sup_{w <= w0} B(w) >= sqrt(v) * z(1 - alpha / (2 F(w0^2 / v))) for every v >= 1 with F(w0^2 / v) > alpha,
    F the chi-square distribution function with m - 1 degrees. Returns the largest such bound and its v."""
    def bound(v):
        share = stats.chi2.cdf(w0 * w0 / v, m - 1)
        if share <= alpha:
            return 0.0
        return math.sqrt(v) * stats.norm.ppf(1.0 - alpha / (2.0 * share))
    grid = np.exp(np.linspace(0.0, math.log(1e6), 4001))
    values = np.array([bound(v) for v in grid])
    i = int(values.argmax())
    lo, hi = grid[max(i - 1, 0)], grid[min(i + 1, len(grid) - 1)]
    if hi > lo:
        best = optimize.minimize_scalar(lambda v: -bound(v), bounds=(lo, hi), method="bounded")
        if -best.fun > values[i]:
            return -best.fun, float(best.x)
    return float(values[i]), float(grid[i])


def joined_bound(w0, m=2, alpha=0.05):
    """The joined rule of T82 (4) in the same terms: |X| <= max(z, t_{m-1} w0 / sqrt(m - 1))."""
    return max(stats.norm.ppf(1 - alpha / 2), stats.t.ppf(1 - alpha / 2, m - 1) * w0 / math.sqrt(m - 1))


# --- the likelihood-ratio rule when the inflation is known to be 1 or more --------------------------------

def lr_statistic(x, w, m):
    """Twice the log likelihood ratio for the true mass, the inflation restricted to v >= 1."""
    full = np.maximum(1.0, (x * x + w * w) / m)
    free = np.maximum(1.0, w * w / m)
    return m * np.log(full / free) + (x * x + w * w) / full - w * w / free


def lr_cut(m, alpha=0.05):
    """Its value in the limit of a large inflation, where it is Student's test."""
    return m * math.log1p(stats.t.ppf(1 - alpha / 2, m - 1) ** 2 / (m - 1))


def lr_rejection(v, m, n=400_000, seed=3, alpha=0.05):
    rng = np.random.default_rng(seed)
    x = math.sqrt(v) * rng.normal(size=n)
    w = np.sqrt(v * rng.chisquare(m - 1, size=n))
    return float(np.mean(lr_statistic(x, w, m) > lr_cut(m, alpha)))


def lr_bound(w0, m=2, alpha=0.05):
    cut = lr_cut(m, alpha)
    return optimize.brentq(lambda x: float(lr_statistic(x, w0, m)) - cut, 0.0, 1e4)


if __name__ == "__main__":
    print("Student's test and the bell: fraction of series keeping the true mass (4000 series)")
    for sizes in ((3, 2, 3, 1, 2), (1, 2, 2)):
        for signal in (1.5, 0.0):
            print(f"  subspaces {sizes}, signal {signal}")
            for law in LAWS:
                t, z = coverage(law, n=4000, seed=7, sizes=sizes, signal=signal)
                print(f"    {law:14s} student {t:.4f}   bell {z:.4f}")
    print("\nEvery sigma right: kept by band of fluke size (bell, Student), 2,000,000 series")
    for m in (2, 5):
        out = kept_by_fluke_size(m)
        print(f"  m {m}: overall {out['overall'][0]:.4f} {out['overall'][1]:.4f}; bands "
              + " ".join(f"({b:.3f}, {s:.3f})" for b, s in out["bands"])
              + f"; large flukes {out['share_large']:.3f} of series, the bell misses {out['bell_misses_in_large']:.3f} there")
    print("\nThe floor for two direct readings, by how far apart they are (in sigma of one reading)")
    for gap in (0.01, 0.1, 0.2, 0.3, 0.5, 1.0, 2.0, 3.0):
        w0 = gap / math.sqrt(2.0)
        b, v = floor_bound(w0)
        print(f"  gap {gap:4.2f}: floor {b:6.3f} (at inflation {v:7.2f}); joined rule {joined_bound(w0):7.3f}; "
              f"likelihood ratio {lr_bound(w0):7.3f}; half-width floor {b / math.sqrt(2):.3f} sigma")
    print("\nMore readings, the leftover at its expected size (w0^2 = (m - 1) / 2)")
    for m in (2, 3, 4, 6, 10, 20):
        w0 = math.sqrt(0.5 * (m - 1))
        b, v = floor_bound(w0, m)
        print(f"  m {m:2d}: floor {b:.3f} (v {v:.2f}); joined {joined_bound(w0, m):.3f}; "
              f"likelihood ratio {lr_bound(w0, m):.3f} (cut {lr_cut(m):.3f})")
    print("\nThe likelihood-ratio rule's rejection of the true mass at its cut, by inflation (m = 2, 3)")
    for m in (2, 3):
        print("  m", m, " ".join(f"v={v:g}: {lr_rejection(v, m):.4f}" for v in (1, 2, 5, 25, 1e3, 1e6)))
