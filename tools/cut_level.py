"""The level of the cut of the curve over positive masses, with readings that share one noise shape (T85).

Measurements for the check of exploration E22's coverage theorem (`explore/e22-ours37-proof`, Codex, 30 Nov;
`explore/e22_common_signal.md` there) and of the rule in `met/ours37.py`. Written from the statement of the rule
and not from the branch's code or from `met/ours37.py`; `tests/test_cut_level.py` compares this file's rule with
`met/ours37.py` decision by decision.

    python tools/cut_level.py --pin      # the tables quoted in T85 (about thirteen minutes)
    python tools/cut_level.py            # the same without the cells at eight million series each

The setting. One body. Each reading is a pair of d-vectors with unit noise on every component (one noise shape).
The stacked errors of the series, in noise units, have one size R and a direction uniform on the sphere; the push
(the true signal's length in noise units) is fixed. The true mass is tan(phi0), phi0 in [0, pi/2].

The curve is K(phi) = A cos^2 - 2 C sin cos + B sin^2 with A = sum |F|^2, B = sum |a|^2, C = sum F.a; k and l are
its least and greatest over the masses from 0 to infinity; c is the count, sum of d * P(chi2_{2d} <= E_i).

Four things are computed.

1. `kept_truth`: the rule of `met/ours37.py`, in closed form. Keep the true mass when K(phi0) - k is at most
   max(q / w, u k + b k^2 / (l - k)), with q the 95% point of chi-square on one component, u, b, w from the count
   (`closed_form`), and every mass kept when the count is at most one or the curve is flat.
2. `calibrated_second_coefficient`: the A(M, alpha) of exploration E21, the root of the one-dimensional integral
   that makes the whole-line rule miss with probability exactly alpha at zero push.
3. `level_calibrated`: the rule with that coefficient and the count set to the physical M (what E22's theorem is
   about), on the whole line without the floor or on the positive masses with it.
4. `fitted_over_leftover`: draws of H / K at the true mass with and without a push, for the one step of E22's
   proof that is measured here and not re-derived (the ratio of the two densities does not decrease).

Every random draw comes from a generator seeded in `main` or in the test that calls it.
"""
import argparse
import math
import time

import numpy as np
from scipy import integrate, optimize, special, stats

ALPHA = 0.05


def closed_form(count, alpha=ALPHA):
    """u, b, w of met/ours37.py at a count above one (arrays allowed)."""
    dd = np.asarray(count, dtype=float) - 1.0
    bq = special.betaincinv(0.5, 0.5 * dd, 1.0 - alpha)        # Beta(1/2, dd/2) quantile
    with np.errstate(divide="ignore", over="ignore", invalid="ignore"):
        u = bq / (1.0 - bq)                                    # the F(1, dd) quantile over dd
        p = np.sqrt(-np.expm1((2.0 / dd) * math.log(alpha)))
        b = (2.0 * p / (1.0 - p)) ** 2
    return u, b, np.minimum(1.0, dd)


def curve_state(F, a, d):
    """A, B, C, least and greatest over the positive masses, and the count. F, a: (nsim, N, d)."""
    A = np.einsum("nij,nij->n", F, F)
    B = np.einsum("nij,nij->n", a, a)
    C = np.einsum("nij,nij->n", F, a)
    mid = 0.5 * (A + B)
    rho = np.sqrt((0.5 * (A - B)) ** 2 + C ** 2)
    least = np.maximum(np.where(C >= 0, mid - rho, np.minimum(A, B)), 0.0)
    greatest = np.where(C <= 0, mid + rho, np.maximum(A, B))
    energy = np.einsum("nij,nij->ni", F, F) + np.einsum("nij,nij->ni", a, a)
    count = (d * stats.chi2.cdf(energy, 2 * d)).sum(axis=1)
    return A, B, C, least, greatest, count


def kept_truth(F, a, phi0, d, alpha=ALPHA):
    """Whether the rule keeps the mass tan(phi0); also the height of the cut (inf where every mass is kept)."""
    A, B, C, k, l, count = curve_state(F, a, d)
    s0, c0 = math.sin(phi0), math.cos(phi0)
    at_truth = A * c0 * c0 - 2.0 * C * s0 * c0 + B * s0 * s0
    flat = (l - k) <= 1e-12 * np.maximum(1.0, l)
    cuts = (count - 1.0 > 1e-9) & ~flat
    u, b, w = closed_form(np.where(cuts, count, 2.0), alpha)
    q = stats.chi2.ppf(1.0 - alpha, 1)
    with np.errstate(divide="ignore", over="ignore", invalid="ignore"):
        allowance = np.maximum(q / w, u * k + b * k * k / np.where(l > k, l - k, 1.0))
    cut = np.minimum(l, k + allowance)
    whole = ~cuts | ~np.isfinite(allowance) | (cut >= l - 1e-12 * np.maximum(1.0, l))
    return whole | (at_truth <= cut), np.where(whole, np.inf, cut), count, k, l


def draw(rng, nsim, N, d, phi0, pushes, R):
    """Series of N readings: pushes (N,) are signal lengths in noise units, along directions drawn once; the
    stacked error has length R and a uniform direction."""
    dirs = rng.normal(size=(N, d))
    dirs /= np.linalg.norm(dirs, axis=1, keepdims=True)
    e = rng.normal(size=(nsim, 2 * N * d))
    e *= R / np.linalg.norm(e, axis=1, keepdims=True)
    e = e.reshape(nsim, 2, N, d)
    pushes = np.asarray(pushes, dtype=float)
    return (math.sin(phi0) * pushes[:, None] * dirs)[None] + e[:, 0], (math.cos(phi0) * pushes[:, None] * dirs)[None] + e[:, 1]


def level(rng, N, d, phi0, pushes, R, nsim, alpha=ALPHA, block=200_000):
    kept = total = 0
    while total < nsim:
        n = min(block, nsim - total)
        F, a = draw(rng, n, N, d, phi0, pushes, R)
        kept += int(kept_truth(F, a, phi0, d, alpha)[0].sum())
        total += n
    return kept / total


def central_miss(second, M, alpha=ALPHA):
    """P(the whole-line rule rejects the true mass) at zero push, with second coefficient A = second."""
    dd = M - 1.0
    q = stats.f.ppf(1.0 - alpha, 1, dd)

    def at(theta):
        z = math.sin(theta) ** 2
        y = (q + math.sqrt(q * q + 4.0 * dd * second * z)) / (2.0 * dd * z)     # the spread at which it rejects
        return (2.0 / math.pi) * (4.0 * (1.0 + y) / (2.0 + y) ** 2) ** (0.5 * dd)

    return integrate.quad(at, 0.0, 0.5 * math.pi, limit=400, epsabs=1e-13, epsrel=1e-11)[0]


def calibrated_second_coefficient(M, alpha=ALPHA):
    """A(M, alpha) and the F(1, M - 1) quantile q. The rule's coefficients are u = q / (M - 1), a = A / (M - 1)."""
    A = optimize.brentq(lambda s: central_miss(s, M, alpha) - alpha, 1e-6, 1e9, xtol=1e-9, rtol=1e-12)
    return A, float(stats.f.ppf(1.0 - alpha, 1, M - 1.0))


def level_calibrated(rng, M, phi0, push, R, nsim, physical, alpha=ALPHA, coefficient=None):
    """The rule with the calibrated second coefficient and the count M, on M scalar pairs with the push split
    equally. physical=False: least and greatest over the whole line, no floor (the statement E22 proves first)."""
    A, q = calibrated_second_coefficient(M, alpha) if coefficient is None else coefficient
    dd = M - 1.0
    F, a = draw(rng, nsim, M, 1, phi0, np.full(M, push / math.sqrt(M)), R)
    Aa, B, C, k, l, _ = curve_state(F, a, 1)
    if not physical:
        mid = 0.5 * (Aa + B)
        rho = np.sqrt((0.5 * (Aa - B)) ** 2 + C ** 2)
        k, l = mid - rho, mid + rho
    k = np.maximum(k, 1e-300)
    s0, c0 = math.sin(phi0), math.cos(phi0)
    at_truth = Aa * c0 * c0 - 2.0 * C * s0 * c0 + B * s0 * s0
    allowance = (q / dd) * k + (A / dd) * k * k / np.maximum(l - k, 1e-300)
    if physical:
        allowance = np.maximum(allowance, stats.chi2.ppf(1.0 - alpha, 1))
    return float((at_truth - k <= allowance).mean())


def crossing(dd, q, x):
    """On the curve where the angle between fitted and leftover sits at its upper alpha point, z = q / (dd + q):
    the ratio h = H / K at which the rise is x (in units of the least over dd), and the product
    (x - q)(g - 1) the rule compares with A, computed from the 2x2 matrix [[h, s], [s, 1]] itself."""
    least = dd / (dd + x)                                       # K scaled to one
    h = x * (dd + q) / ((dd + x) * (x - q))
    s2 = (q / (dd + q)) * h
    mid, rho = 0.5 * (h + 1.0), math.sqrt((0.5 * (h - 1.0)) ** 2 + s2)
    low, high = mid - rho, mid + rho
    return h, low, least, (dd * (1.0 / low - 1.0) - q) * (high / low - 1.0)


def fitted_over_leftover(rng, M, push_over_radius, n):
    """H / K at the true mass: fitted over leftover energy, for errors of length one and a push along the line."""
    e = rng.normal(size=(n, 2 * M))
    e /= np.linalg.norm(e, axis=1, keepdims=True)
    fitted = e[:, :M].copy()
    fitted[:, 0] += push_over_radius
    return (fitted * fitted).sum(1) / (e[:, M:] * e[:, M:]).sum(1)


def density_ratio_drops(rng, M, push_over_radius, n, bins=30):
    """Ratio of the pushed to the unpushed density of H / K in equal-probability bins, and the largest decrease
    between neighbouring bins in units of its standard error (0 when the ratio never decreases)."""
    base = fitted_over_leftover(rng, M, 0.0, n)
    edges = np.quantile(base, np.linspace(0.0, 1.0, bins + 1))
    edges[0], edges[-1] = 0.0, np.inf
    c0 = np.histogram(base, edges)[0]
    c1 = np.histogram(fitted_over_leftover(rng, M, push_over_radius, n), edges)[0]
    ratio = c1 / c0
    se = np.sqrt(c1 + 1.0) / c0 + ratio * np.sqrt(1.0 / c0)
    worst = max(((ratio[i] - ratio[i + 1]) / math.hypot(se[i], se[i + 1]) for i in range(bins - 1) if ratio[i + 1] < ratio[i]),
                default=0.0)
    return ratio, worst


SHAPES = [(2, 1), (3, 1), (6, 1), (12, 1), (1, 2), (1, 3), (2, 3), (4, 3)]
ANGLES = [("0", 0.0), ("0.1", 0.1), ("pi/4", math.pi / 4), ("pi/2-0.1", math.pi / 2 - 0.1), ("pi/2", math.pi / 2)]
PUSHES = [0.0, 0.5, 1.0, 2.0, 4.0, 8.0, 32.0, 200.0]
RADII = [0.3, 1.0, 3.0, 10.0, 30.0, 100.0, 1000.0]


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--pin", action="store_true", help="also the tightest cells at eight million series each")
    args = parser.parse_args()
    start = time.time()

    print("1. The second coefficient: calibrated (a = A / (M - 1)) and the closed form b of met/ours37.py")
    print("   M        A          a          b     b / a    u + u^2")
    table = {}
    for M in (2, 3, 6, 12, 50, 100):
        A, q = calibrated_second_coefficient(M)
        table[M] = (A, q)
        u, b, _ = closed_form(float(M))
        print(f"  {M:3d} {A:12.4f} {A / (M - 1):10.4f} {float(b):12.4f} {float(b) / (A / (M - 1)):6.2f} {q / (M - 1) + (q / (M - 1)) ** 2:10.4f}")

    rng = np.random.default_rng(20261202)
    print("2. The rule of met/ours37.py (measured count, closed form): 40,000 series a cell")
    cells = []
    for N, d in SHAPES:
        for name, phi0 in ANGLES:
            for push in PUSHES:
                for split, pushes in (("equal", np.full(N, push / math.sqrt(N))), ("one", np.array([push] + [0.0] * (N - 1)))):
                    if N == 1 and split == "one":
                        continue
                    for R in RADII:
                        cells.append((level(rng, N, d, phi0, pushes, R, 40_000), N, d, name, push, split, R))
    cells.sort()
    covers = np.array([c[0] for c in cells])
    print(f"   cells {len(cells)}; lowest {covers.min():.4f}; below 0.955: {int((covers < 0.955).sum())}; "
          f"every mass kept in all series: {int((covers >= 0.99999).sum())}; median {np.median(covers):.4f}")
    for c in cells[:6]:
        print("   %.4f  N=%d d=%d angle=%s push=%g split=%s R=%g" % c)

    rng = np.random.default_rng(777)
    print("3. The same rule where it is tightest: 400,000 series a cell (s.e. 0.00034)")
    fine = []
    for N, d in [(2, 1), (3, 1), (12, 1), (1, 3), (4, 3)]:
        for name, phi0 in [("0.1", 0.1), ("pi/4", math.pi / 4), ("pi/2", math.pi / 2), ("0", 0.0)]:
            for push in (20.0, 60.0, 200.0, 1000.0):
                for R in (1.0, 3.0, 10.0, 30.0):
                    fine.append((level(rng, N, d, phi0, np.full(N, push / math.sqrt(N)), R, 400_000), N, d, name, push, R))
    fine.sort()
    print(f"   cells {len(fine)}; below 0.95: {sum(1 for f in fine if f[0] < 0.95)}")
    for f in fine[:5]:
        print("   %.5f  N=%d d=%d angle=%s push=%g R=%g" % f)
    if args.pin:
        rng = np.random.default_rng(424242)
        for N, d, phi0, push, R in [(12, 1, 0.1, 1000.0, 10.0), (12, 1, 0.1, 5000.0, 10.0), (4, 3, 0.1, 1000.0, 10.0)]:
            p = level(rng, N, d, phi0, np.full(N, push / math.sqrt(N)), R, 8_000_000)
            print(f"   pinned: N={N} d={d} angle={phi0} push={push:g} R={R:g}: {p:.5f} +- {math.sqrt(p * (1 - p) / 8e6):.5f}")

    rng = np.random.default_rng(31337)
    print("4. E22's theorem: calibrated coefficient, count M. Whole line, no floor, zero push (exactly 0.95): 2,000,000 series")
    for M in (2, 3, 6, 12):
        print(f"   M={M}: {level_calibrated(rng, M, 0.7, 0.0, 5.0, 2_000_000, False, coefficient=table[M]):.5f}")
    rows = []
    for M in (2, 3, 6, 12):
        for phi0 in (0.0, 0.1, math.pi / 4, 1.4, math.pi / 2):
            for ratio in (0.1, 0.3, 0.6, 1.0, 1.5, 2.5, 4.0, 8.0, 20.0, 100.0):
                rows.append((level_calibrated(rng, M, phi0, ratio * 5.0, 5.0, 1_000_000, False, coefficient=table[M]), M, round(phi0, 3), ratio))
    rows.sort()
    print(f"   with a push, whole line: cells {len(rows)}; lowest {rows[0][0]:.5f} (M={rows[0][1]}, angle={rows[0][2]}, push/R={rows[0][3]:g}); "
          f"below 0.9495: {sum(1 for r in rows if r[0] < 0.9495)}")
    rows = []
    for M in (2, 3, 6, 12):
        for phi0 in (0.0, 0.1, math.pi / 4, 1.4, math.pi / 2):
            for R in (1.0, 5.0, 50.0):
                for ratio in (0.0, 0.3, 1.0, 2.5, 8.0, 100.0):
                    rows.append((level_calibrated(rng, M, phi0, ratio * R, R, 1_000_000, True, coefficient=table[M]), M, round(phi0, 3), R, ratio))
    rows.sort()
    print(f"   positive masses with the floor: cells {len(rows)}; lowest {rows[0][0]:.5f}; below 0.9495: {sum(1 for r in rows if r[0] < 0.9495)}")

    rng = np.random.default_rng(99)
    print("5. The density of fitted over leftover energy with a push, over the one without: largest decrease between bins, in s.e.")
    for M in (2, 3, 6):
        for v in (0.3, 0.9, 1.0, 1.5, 3.0):
            ratio, worst = density_ratio_drops(rng, M, v, 3_000_000)
            print(f"   M={M} push/R={v}: from {ratio[0]:.4f} to {ratio[-1]:.3f}; {worst:.2f}")
    print(f"done in {time.time() - start:.0f}s")


if __name__ == "__main__":
    main()
