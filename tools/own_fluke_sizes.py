"""A fluke size for each reading (T75 (8) to (10); problems/O14.md, 29 Nov).

Measurements for the harvest of exploration E18 (`explore/e18-door-b-spherical`, 24 Nov; its E18-1 and
E18-2), written from main's own curve and score geometry and not from the branch's code.

    python tools/own_fluke_sizes.py              # the tables quoted in T75 (8) to (10)

1. `least_rejection`, `bell_under_three_point`: counting arguments, exact.
2. `closest_rule`, `farthest_rule`, `sum_rule`: three rules for two direct readings, each of which keeps the
   true mass in 95% of series whatever the shape of the errors, the declared variances being exact.
3. `turned_score`: the score with a weight on each reading's leftover length, judged by turning each
   reading's leftover on its own sphere; `level` and `example` measure it.
"""
import math
import random
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from met.evidence import Curve, angle_of, declared_scale, span_of    # noqa: E402
from met.full import Reading                               # noqa: E402
from shared_fluke_size import series                       # noqa: E402

Z95 = 1.959963984540054


# --- counting ---------------------------------------------------------------------------------------------

def least_rejection(n, two_sided=False):
    """Direct scalar readings, each error symmetric about zero with a law of its own. Given the errors'
    sizes the 2^n sign patterns are equally likely (take the law that puts each error at plus or minus its
    size). A test that rejects any one set of readings rejects with at least this probability under that
    law; a test that treats the two signs alike, with twice it."""
    return (2.0 if two_sided else 1.0) / 2.0 ** n


def bell_under_three_point(n, z=Z95):
    """n direct readings; each error is 0 with probability 1 - p and plus or minus 1/sqrt(p) otherwise, so
    its variance is exactly 1 for every p. With p = 0.99 / (n z^2) the mean is inside the bell's interval
    only when the plus and minus draws cancel. Returns the exact fraction of series in which the bell keeps
    the true mass."""
    p = 0.99 / (n * z * z)
    total = 0.0
    for j in range(0, n + 1, 2):                          # j non-zero draws, half of each sign
        total += math.comb(n, j) * p ** j * (1 - p) ** (n - j) * math.comb(j, j // 2) / 2.0 ** j
    return total


# --- two direct readings, variances exact, shape free ---------------------------------------------------------

def closest_rule(x, sd, level=0.95):
    """Keep a mass within t sd of at least one reading: P(both errors beyond t sd) <= t^-4 (Chebyshev and
    independence). Returns the kept intervals."""
    t = (1.0 - level) ** -0.25
    lo, hi = sorted(x)
    if lo + t * sd >= hi - t * sd:
        return [(lo - t * sd, hi + t * sd)]
    return [(lo - t * sd, lo + t * sd), (hi - t * sd, hi + t * sd)]


def farthest_rule(x, sd, level=0.95):
    """Keep a mass within t sd of both readings: P(either error beyond t sd) <= 2 t^-2."""
    t = math.sqrt(2.0 / (1.0 - level))
    lo, hi = sorted(x)
    return [(hi - t * sd, lo + t * sd)] if hi - t * sd <= lo + t * sd else []


def sum_rule(x, sd, level=0.95):
    """Keep a mass whose two squared errors add to at most c sd^2: P(sum beyond c) <= 2 / c (Markov)."""
    c = 2.0 / (1.0 - level)
    mid, half = 0.5 * (x[0] + x[1]), 0.5 * abs(x[0] - x[1])
    rest = 0.5 * c * sd * sd - half * half
    return [(mid - math.sqrt(rest), mid + math.sqrt(rest))] if rest >= 0 else []


# --- the score with a weight on each reading's leftover length -------------------------------------------------

WEIGHTS = {
    "none": lambda r: 1.0,
    "falling": lambda r: 1.0 / (1.0 + r * r),
    "direction_only": lambda r: 1.0 / r if r > 1e-12 else 0.0,
}


def turned_score(readings, mass, weight, draws=999, seed=0):
    """sum_i w(|V_i|) V_i . t_i, with V_i the reading's leftover at the candidate mass and t_i the score's
    direction there (fixed by the reading's part along the line). If each reading's error is spherical in
    its own noise units, then given that part and |V_i| the direction of V_i is uniform on its sphere,
    independently between readings; the p-value compares the observed sum with the sums over such turns.
    Exact for every weight, by construction."""
    rng = np.random.default_rng(seed)
    scale = declared_scale(readings)
    u = float(angle_of(mass, scale))
    pieces = []
    for r in readings:
        span = span_of(r)                                 # the reading in its own whitened span (2k)
        b = scale * math.sin(u) * span.bf + math.cos(u) * span.ba
        db = scale * math.cos(u) * span.bf - math.sin(u) * span.ba
        along = np.linalg.lstsq(b, span.z, rcond=None)[0]
        rest = span.z - b @ along                         # the leftover, inside the span (k directions)
        moved = db @ along
        tangent = moved - b @ np.linalg.lstsq(b, moved, rcond=None)[0]
        length = float(np.linalg.norm(rest))
        pieces.append((weight(length) * float(rest @ tangent), weight(length) * length * float(np.linalg.norm(tangent)), span.k))
    observed = abs(sum(p[0] for p in pieces))
    total = np.zeros(draws)
    for _, size, k in pieces:
        g = rng.normal(size=(draws, k))
        total += size * g[:, 0] / np.linalg.norm(g, axis=1)
    return float((1 + np.sum(np.abs(total) >= observed * (1 - 1e-12))) / (draws + 1))


def level(weight, law="own_cauchy", n=600, seed=3, mass=2.0, sizes=(2, 2, 3, 2, 2), signal=1.5, draws=199):
    """Fraction of series in which the turned score keeps the true mass at 95%."""
    rng = np.random.default_rng(seed)
    kept = 0
    for i in range(n):
        kept += turned_score(series(rng, mass, law, sizes=sizes, signal=signal), mass, weight, draws=draws, seed=i) > 0.05
    return kept / n


def example():
    """The branch's example, rebuilt from its seed: ten 2D readings that agree on a mass of 5 and one that
    says 50, unit declared noise on every component."""
    rng = random.Random(182)
    cov = np.eye(4)
    out = []
    for i in range(10):
        ax, ay = 2.0, 0.5 * math.cos(i)
        force = (5.0 * ax + rng.gauss(0.0, 0.3), 5.0 * ay + rng.gauss(0.0, 0.3))
        out.append(Reading(force, (ax + rng.gauss(0.0, 0.1), ay + rng.gauss(0.0, 0.1)), cov))
    out.append(Reading((50.0, 0.0), (1.0, 0.0), cov))
    return out


def least_of(readings):
    curve = Curve(readings)
    value, angle = curve.least()
    return curve.mass_at(angle), float(value)


if __name__ == "__main__":
    print("Least chance of rejecting, n direct scalar readings (one-sided, two-sided):")
    print("  " + "  ".join(f"n={n}: {least_rejection(n):.4f}, {least_rejection(n, True):.4f}" for n in (2, 4, 5, 6)))
    print("The bell under a three-point law of exactly the declared variance:")
    print("  " + "  ".join(f"n={n}: {bell_under_three_point(n):.4f}" for n in (1, 2, 10, 50)))
    print("Two direct readings, each +- 0.1, variances exact, shape free:")
    for name, x in (("5.5 and 5.6", (5.5, 5.6)), ("5 and 6", (5.0, 6.0))):
        fmt = lambda runs: "; ".join(f"{a:.3f} to {b:.3f}" for a, b in runs) or "nothing"
        print(f"  {name}: closest {fmt(closest_rule(x, 0.1))} | farthest {fmt(farthest_rule(x, 0.1))} | sum {fmt(sum_rule(x, 0.1))}")
    print("The turned score at the true mass, a Cauchy size for each reading (600 series):")
    for name, w in WEIGHTS.items():
        print(f"  weight {name:14s}: with a signal {level(w):.4f}, on noise alone {level(w, signal=0.0):.4f}")
    data = example()
    point, least = least_of(data)
    print(f"The example: the curve's least is {least:.2f} at {point:.2f}")
    for mass in (5.0, 6.5, point, 25.0):
        print(f"  mass {mass:6.2f}: " + "  ".join(f"{name} {turned_score(data, mass, w, draws=3999, seed=18):.4f}" for name, w in WEIGHTS.items()))
