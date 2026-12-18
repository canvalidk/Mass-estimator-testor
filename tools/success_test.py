"""What success means, as a measurement (R-2026-12-02-3, R-2026-12-02-4; T88).

Can's test of a method, 2 Dec 2026: pick a true mass, simulate the forces and accelerations that give rise to it,
add errors dictated by the sigmas, and ask one question of the series: is the true mass in the kept set? One
count per series, however many readings it has. Success is that share equal to the stated level, neither under
nor over, at every true mass and every push, by one rule, with as little else kept as possible.

    python tools/success_test.py            # the tables quoted in T88 (about three minutes)
    python tools/success_test.py --quick    # the same cells with a tenth of the series

The world. One body. Each reading is a pair of d-vectors with unit noise on every component (one noise shape), so
masses are in noise units, m = tan(phi), phi in [0, pi/2]. The errors are independent standard normals: the
declared sigmas, exactly. The push is the length of the true signal in noise units, split equally between the
readings, along directions drawn once per cell.

Two numbers per rule and cell.

    kept   the share of series whose set holds the true mass. The target is the stated level.
    else   the share of the arc of positive masses (in the angle phi, the chart in noise units) that the set
           holds, averaged over series. Smaller is closer to "only the true mass".

The rules, each written here from its statement and decided at one candidate mass from A = sum |F|^2,
B = sum |a|^2, C = sum F.a. K is the curve at the candidate, k and l its least and greatest over the positive
masses, n = N d the number of components.

    fixed        K - k <= q, q the 95% point of chi-square on one component (the declared-sigma cut of the rise)
    student      K - k <= F(1, n - 1) k / (n - 1) (the rise against the leftover per component)
    conditional  K - k against its own law given the energy along the candidate's line, with the leftover
                 standard normal (T75 (1); `met/conditional_lr.py` with the Gaussian null and no weights)
    scale_free   the score against the leftover per component, s^2 <= F(1, n - 1) (K - s^2) / (n - 1), with s
                 the component of the leftover along the fitted direction. Its law is the same at every push
                 and at every common size of the errors
    ours37c      `met/ours37.py`: K - k <= max(q / w, u k + b k^2 / (l - k)), with its smooth count
    ours37d      `met/ours37d.py`: K - k <= u k + b k^2 / (l - k), the same without the larger-of-two step

`tests/test_success_test.py` compares `ours37c`, `ours37d` and `conditional` here with the code in `met/`,
decision by decision. Every random draw comes from a generator seeded in `main` or in the test that calls it.
"""
import argparse
import math
import sys
import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cut_level import closed_form, curve_state            # noqa: E402

ALPHA = 0.05
RULES = ("fixed", "student", "conditional", "scale_free", "ours37c", "ours37d")
DRAWS = 399          # the conditional law is sampled; with 399 draws the test rejects at exactly 20 in 400


@dataclass
class Series:
    """What the rules read of a block of series: the three sums, the curve's ends, the counts."""
    A: np.ndarray
    B: np.ndarray
    C: np.ndarray
    least: np.ndarray
    greatest: np.ndarray
    count: np.ndarray      # ours37's smooth count
    n: int                 # the number of components, N d

    def curve(self, phi):
        s, c = math.sin(phi), math.cos(phi)
        return self.A * c * c - 2.0 * self.C * s * c + self.B * s * s


def draw(rng, nsim, N, d, phi0, push, dirs=None):
    """nsim series of N readings of the mass tan(phi0); the push is split equally. Gaussian errors, unit noise."""
    if dirs is None:
        dirs = rng.normal(size=(N, d))
        dirs /= np.linalg.norm(dirs, axis=1, keepdims=True)
    signal = (push / math.sqrt(N)) * dirs
    F = math.sin(phi0) * signal[None] + rng.normal(size=(nsim, N, d))
    a = math.cos(phi0) * signal[None] + rng.normal(size=(nsim, N, d))
    return F, a


def read(F, a):
    d = F.shape[2]
    A, B, C, least, greatest, count = curve_state(F, a, d)
    return Series(A, B, C, least, greatest, count, F.shape[1] * d)


def _ours37(st, K, floor, alpha):
    k, l = st.least, st.greatest
    flat = (l - k) <= 1e-12 * np.maximum(1.0, l)
    cuts = (st.count - 1.0 > 1e-9) & ~flat
    u, b, w = closed_form(np.where(cuts, st.count, 2.0), alpha)
    with np.errstate(divide="ignore", over="ignore", invalid="ignore"):
        allowance = u * k + b * k * k / np.where(l > k, l - k, 1.0)
        if floor:
            allowance = np.maximum(stats.chi2.ppf(1.0 - alpha, 1) / w, allowance)
    cut = np.minimum(l, k + allowance)
    whole = ~cuts | ~np.isfinite(allowance) | (cut >= l - 1e-12 * np.maximum(1.0, l))
    return whole | (K <= cut)


def _least_positive(A, B, C):
    mid = 0.5 * (A + B)
    rho = np.sqrt((0.5 * (A - B)) ** 2 + C ** 2)
    return np.maximum(np.where(C >= 0, mid - rho, np.minimum(A, B)), 0.0)


def conditional_p(st, phi, rng, draws=DRAWS):
    """The p-value of the rise K - k at the candidate, given the energy along the candidate's line.

    At the candidate the readings split into the part along its line, T, and the leftover, S. If the candidate is
    the true mass, S is standard normal given T whatever the pushes were, so its component along T is a standard
    normal s and the rest has a chi-square law on n - 1 components. The three sums are rebuilt from each draw and
    the rise is taken by the same rule as for the readings."""
    sn, cs = math.sin(phi), math.cos(phi)
    K = st.curve(phi)
    tau = np.maximum(st.A + st.B - K, 0.0)
    observed = K - st.least
    s = rng.normal(size=(K.size, draws))
    SS = s * s + rng.chisquare(st.n - 1, size=(K.size, draws))
    ST = s * np.sqrt(tau)[:, None]
    TT = tau[:, None]
    A = cs * cs * SS + 2.0 * cs * sn * ST + sn * sn * TT
    B = sn * sn * SS - 2.0 * sn * cs * ST + cs * cs * TT
    C = -cs * sn * SS + (cs * cs - sn * sn) * ST + sn * cs * TT
    rise = SS - _least_positive(A, B, C)
    tol = 1e-9 * np.maximum(1.0, observed)
    p = (1.0 + (rise >= (observed - tol)[:, None]).sum(axis=1)) / (draws + 1.0)
    return np.where(observed <= 1e-13 * np.maximum(1.0, K), 1.0, p)


def keeps(rule, st, phi, rng=None, alpha=ALPHA, draws=DRAWS):
    """Whether each series' set holds the mass tan(phi), under the named rule."""
    K = st.curve(phi)
    rise = K - st.least
    if rule == "fixed":
        return rise <= stats.chi2.ppf(1.0 - alpha, 1)
    if rule == "student":
        return rise <= stats.f.ppf(1.0 - alpha, 1, st.n - 1) * st.least / (st.n - 1)
    if rule == "ours37e":
        # Opt-in via presets/ours37e_success.yaml. Preserve T88's six-rule replay.
        from met.ours37e_clr import clr_keeps_arc_many
        tau = np.maximum(st.A + st.B - K, 0.)
        return clr_keeps_arc_many(rise, tau, phi, math.pi/2, st.n, alpha)
    if rule == "leftover_held":
        # Opt-in, a probe (T116): ours37e's comparison among the redraws with the leftover the series had.
        from met.cut_given_leftover import tail_given_leftover
        sn, cs = math.sin(phi), math.cos(phi)
        tau = np.maximum(st.A + st.B - K, 0.)
        cross = sn * cs * (st.A - st.B) + (cs * cs - sn * sn) * st.C
        return np.concatenate([tail_given_leftover(tau[i:i + 1000], cross[i:i + 1000], K[i:i + 1000], phi, st.n)
                               for i in range(0, K.size, 1000)]) > alpha
    if rule == "conditional":
        return conditional_p(st, phi, rng, draws) > alpha
    if rule == "scale_free":
        sn, cs = math.sin(phi), math.cos(phi)
        along = st.A + st.B - K
        cross = sn * cs * (st.A - st.B) + (cs * cs - sn * sn) * st.C
        with np.errstate(divide="ignore", invalid="ignore"):
            s2 = np.where(along > 0, cross * cross / along, 0.0)
        return s2 * (st.n - 1) <= stats.f.ppf(1.0 - alpha, 1, st.n - 1) * np.maximum(K - s2, 0.0)
    if rule == "ours37c":
        return _ours37(st, K, True, alpha)
    if rule == "ours37d":
        return _ours37(st, K, False, alpha)
    raise ValueError(f"unknown rule {rule!r}")


def arc_grid(phi0, push, coarse=61, fine=81, reach=8.0):
    """Angles on [0, pi/2] and trapezoid weights that add to one: a coarse grid over the whole arc and a fine one
    within `reach` noise units of the true mass, where a strong push puts the set's edges."""
    near = phi0 + np.linspace(-reach, reach, fine) / max(push, 1.0)
    angles = np.unique(np.clip(np.concatenate([np.linspace(0.0, 0.5 * math.pi, coarse), near]), 0.0, 0.5 * math.pi))
    gaps = np.diff(angles)
    weights = 0.5 * (np.concatenate([[0.0], gaps]) + np.concatenate([gaps, [0.0]]))
    return angles, weights / weights.sum()


def score(rng, rules, N, d, phi0, push, nsim, *, arc=0, block=4000, alpha=ALPHA, draws=DRAWS):
    """kept (and, with arc > 0 series, else) for each rule in one cell.

    The same series are shown to every rule. `else` is measured on `arc` further series of the cell, on
    `arc_grid`."""
    dirs = rng.normal(size=(N, d))
    dirs /= np.linalg.norm(dirs, axis=1, keepdims=True)
    kept = {r: 0 for r in rules}
    done = 0
    while done < nsim:
        m = min(block, nsim - done)
        st = read(*draw(rng, m, N, d, phi0, push, dirs))
        for r in rules:
            kept[r] += int(keeps(r, st, phi0, rng, alpha, draws).sum())
        done += m
    other = {r: math.nan for r in rules}
    if arc:
        st = read(*draw(rng, arc, N, d, phi0, push, dirs))
        angles, weights = arc_grid(phi0, push)
        for r in rules:
            other[r] = float(sum(w * keeps(r, st, t, rng, alpha, draws).mean() for t, w in zip(angles, weights)))
    return {r: kept[r] / nsim for r in rules}, other


def by_leftover(rng, rules, N, d, phi0, push, nsim, *, parts=5, alpha=ALPHA, draws=DRAWS):
    """kept for each rule within each of `parts` equal groups of series, ordered by the curve's least (the
    leftover): the series that agree best first."""
    st = read(*draw(rng, nsim, N, d, phi0, push))
    group = np.minimum((np.argsort(np.argsort(st.least)) * parts) // nsim, parts - 1)
    out = {}
    for r in rules:
        k = keeps(r, st, phi0, rng, alpha, draws)
        out[r] = [float(k[group == g].mean()) for g in range(parts)]
    return out


def verdict(share, nsim, level=1.0 - ALPHA, sds=3.0):
    """"under", "at" or "over" the level, a share counting as at the level within `sds` sampling errors."""
    slack = sds * math.sqrt(level * (1.0 - level) / nsim)
    return "under" if share < level - slack else "over" if share > level + slack else "at"


CELLS_N = (2, 10)
CELLS_PHI = (0.2, math.pi / 4, 1.3)
CELLS_PUSH = (0.0, 0.5, 2.0, 5.0, 10.0, 30.0, 100.0, 300.0, 1000.0)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--quick", action="store_true", help="a tenth of the series")
    args = parser.parse_args()
    nsim = 4_000 if args.quick else 40_000
    d = 3
    rng = np.random.default_rng(2026120217)
    started = time.time()
    table = {}
    for N in CELLS_N:
        for phi0 in CELLS_PHI:
            for push in CELLS_PUSH:
                table[N, phi0, push] = score(rng, RULES, N, d, phi0, push, nsim,
                                             arc=(200 if args.quick else 1500) if phi0 == CELLS_PHI[1] else 0)
    slack = 3.0 * math.sqrt(0.95 * 0.05 / nsim)
    print(f"Kept the true mass, {nsim} series a cell, 3D readings; a share is at the level within {slack:.4f}.\n")
    for N in CELLS_N:
        print(f"N = {N} readings, true mass tan(pi/4) = 1 noise unit")
        print("  push   " + "".join(f"{r:>13}" for r in RULES))
        for push in CELLS_PUSH:
            kept, _ = table[N, CELLS_PHI[1], push]
            print(f"  {push:5g}  " + "".join(f"{kept[r]:13.4f}" for r in RULES))
        print()
    print("Every cell (2 counts of readings, 3 true masses, 9 pushes): the lowest and highest share, and how many")
    print("cells are under, at and over the level.")
    for r in RULES:
        shares = {key: table[key][0][r] for key in table}
        lo, hi = min(shares, key=shares.get), max(shares, key=shares.get)
        marks = [verdict(v, nsim) for v in shares.values()]
        print(f"  {r:>12}  lowest {shares[lo]:.4f} (N {lo[0]}, phi {lo[1]:.2f}, push {lo[2]:g})"
              f"  highest {shares[hi]:.4f} (N {hi[0]}, phi {hi[1]:.2f}, push {hi[2]:g})"
              f"  under {marks.count('under'):2d}  at {marks.count('at'):2d}  over {marks.count('over'):2d}")
    print("\nThe share of the arc of positive masses kept (true mass 1 noise unit; 1500 further series a cell).")
    for N in CELLS_N:
        print(f"N = {N}")
        print("  push   " + "".join(f"{r:>13}" for r in RULES))
        for push in CELLS_PUSH:
            _, other = table[N, CELLS_PHI[1], push]
            print(f"  {push:5g}  " + "".join(f"{other[r]:13.4f}" for r in RULES))
    print("\nKept the true mass by fifths of the leftover, the series that agree best first (push 30, true mass 1).")
    for N in CELLS_N:
        fifths = by_leftover(rng, ("conditional", "scale_free", "ours37d", "ours37c"), N, d, CELLS_PHI[1], 30.0, nsim)
        for r, shares in fifths.items():
            print(f"  N = {N:2d}  {r:>12}  " + "  ".join(f"{x:.3f}" for x in shares))
    print(f"\n{time.time() - started:.0f} s")


if __name__ == "__main__":
    main()
