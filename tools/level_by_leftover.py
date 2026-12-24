"""Is the level kept in the series of each size of fluke? ours37e, and the same comparison with the leftover held (T116).

ours37e keeps the true mass in the stated share of series at every push (T89). This asks the same of the series
sorted two ways: by the leftover (the curve's least, the fluke that happened whichever mass is true), and by the
curve's height at the true mass (the whole fluke, T82 (13)). It asks it of ours37e and of the probe that judges a
mass among the redraws with the leftover the series had (`met/cut_given_leftover.py`).

    python tools/level_by_leftover.py                # the three tables quoted in T116 (about a minute on two cores)
    python tools/level_by_leftover.py --quick        # the same cells with a fifth of the series
    python tools/level_by_leftover.py --workers 1    # one cell at a time
    python tools/level_by_leftover.py --levels       # Table 4 alone: four levels, by fifths of the leftover (B29)

The world is `tools/success_test.py`'s: one body, N readings of 3D vectors, unit noise on every component, errors
independent standard normals (the declared sigmas, exactly), the push the length of the true signal in noise units,
split equally between the readings along directions drawn once per cell. Seeds: 20261218 + the cell's row.

Table 1, per cell and rule, in percent: the share of series whose set holds the true mass, over all series and in
the low, middle and high third by leftover; the same thirds by the whole fluke at the true mass; and the share of
series that drop twice the true mass and half the true mass. Table 2: the rise at which a mass at 45 degrees stops
being kept. Table 3: the kept sets of seven given scenes (illustration; a scene has no true mass and scores nothing).
Table 4 (B29, `--levels`): the share of series in which the rule with the leftover held drops the true mass, at
alpha 0.5, 0.1, 0.05 and 0.01, over all series and in each fifth by leftover. Seeds: 2026122400 + the cell's row.
"""
import argparse
import math
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from met.cut_given_leftover import quote_given_leftover, tail_given_leftover     # noqa: E402
from met.ours37e import isotropic, ours37e                                        # noqa: E402
from met.ours37e_clr import exact_clr_p_arc                                       # noqa: E402
from success_test import ALPHA, draw, keeps, read                                 # noqa: E402

RULES = ("ours37e", "leftover_held")
CELLS = [(N, phi0, push) for N in (1, 3) for phi0 in (math.pi / 4, 0.2) for push in (0.0, 1.5, 3.0, 6.0, 30.0)]
SCENES = [
    ("one reading, aligned, strong", [((1.8, 0, 0), (10, 0, 0))]),
    ("one reading, aligned", [((2, 0, 0), (4, 0, 0))]),
    ("one reading, misaligned", [((2, 2.5, 0), (4, 0, -1.5))]),
    ("two readings that agree", [((2, 0, 0), (4, 0, 0)), ((2, 0, 0), (4, 0, 0))]),
    ("two readings that disagree", [((4, 0, 0), (4, 0, 0)), ((0, 0, 0), (4, 0, 0))]),
    ("two strong readings that agree", [((50, 0, 0), (10, 0, 0)), ((50, 0, 0), (10, 0, 0))]),
    ("two strong readings that disagree", [((50, 0, 0), (10, 0, 0)), ((80, 0, 0), (10, 0, 0))]),
]


def thirds(kept, size):
    part = np.digitize(size, np.quantile(size, [1 / 3, 2 / 3]))
    return [100 * kept[part == t].mean() for t in range(3)]


def cell(job):
    row, N, phi0, push, series = job
    rng = np.random.default_rng(20261218 + row)
    st = read(*draw(rng, series, N, 3, phi0, push))
    out, true = {}, {}
    for rule in RULES:
        true[rule] = keeps(rule, st, phi0)
        out[rule] = ([100 * true[rule].mean()] + thirds(true[rule], st.least) + thirds(true[rule], st.curve(phi0))
                     + [100 * (~keeps(rule, st, math.atan(f * math.tan(phi0)))).mean() for f in (2.0, 0.5)])
    return N, phi0, push, out, 100 * (true["ours37e"] != true["leftover_held"]).mean()


LEVELS = (0.5, 0.1, 0.05, 0.01)
LEVEL_CELLS = [(N, mass, push) for N in (1, 5) for mass in (0.05, 1.0, 20.0) for push in (0.0, 1.5, 3.0)]


def level_cell(job):
    """One cell of Table 4: counts of dropped true masses, one row per level, one column per fifth by leftover."""
    row, N, mass, push, series = job
    phi0 = math.atan(mass)
    st = read(*draw(np.random.default_rng(2026122400 + row), series, N, 3, phi0, push))
    K, sn, cs = st.curve(phi0), math.sin(phi0), math.cos(phi0)
    tau = np.maximum(st.A + st.B - K, 0.0)
    cross = sn * cs * (st.A - st.B) + (cs * cs - sn * sn) * st.C
    p = np.concatenate([tail_given_leftover(tau[i:i + 1000], cross[i:i + 1000], K[i:i + 1000], phi0, st.n)
                        for i in range(0, series, 1000)])
    fifth = (np.argsort(np.argsort(st.least)) * 5) // series
    dropped = np.array([[(p[fifth == g] <= a).sum() for g in range(5)] for a in LEVELS])
    return N, mass, push, dropped, np.bincount(fifth, minlength=5)


def level_table(series, workers):
    print(f"Table 4. The true mass dropped, percent, leftover held; {series} series per cell: all (fifths by leftover).")
    print("Sampling error of a fifth, in points: " + ", ".join(
        f"{100 * math.sqrt(a * (1 - a) / (series / 5)):.2f} at {100 * a:g}" for a in LEVELS))
    print(" N   mass  push | " + " | ".join(f"{100 * a:>4g}%" + " " * 34 for a in LEVELS))
    z = {a: [] for a in LEVELS}
    jobs = [(row, N, mass, push, series) for row, (N, mass, push) in enumerate(LEVEL_CELLS)]
    with ProcessPoolExecutor(max(1, workers)) as pool:
        for N, mass, push, dropped, size in pool.map(level_cell, jobs):
            text = []
            for a, d in zip(LEVELS, dropped):
                z[a] += list((d - a * size) / np.sqrt(a * (1 - a) * size))
                text.append(f"{100 * d.sum() / size.sum():5.2f} (" + " ".join(f"{100 * v:5.2f}" for v in d / size) + ")")
            print(f"{N:2d}  {mass:5.2f}  {push:4.1f} | " + " | ".join(text), flush=True)
    for a in LEVELS:
        v = np.array(z[a])
        print(f"level {100 * a:g}%: chi-square {np.sum(v * v):.1f} on {v.size} fifths (5% point "
              f"{stats.chi2.isf(0.05, v.size):.1f}), largest departure {np.abs(v).max():.2f} sampling errors")


def pass_mark(tail):
    lo, hi = 0.5, 60.0
    for _ in range(50):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if tail(mid) > ALPHA else (lo, mid)
    return 0.5 * (lo + hi)


def held_mark(tau, ell, n):
    """The mark with the leftover held at ell; None where no reading at 45 degrees has that rise with its least inside."""
    mark = pass_mark(lambda D: float(tail_given_leftover(tau, math.sqrt(max(tau - ell, 0.0) * D), D + ell, math.pi / 4,
                                                         n, nodes=400)))
    return mark if ell + mark <= tau else None


def show(v):
    return f"{v[0]:5.1f} ({v[1]:5.1f} {v[2]:5.1f} {v[3]:5.1f}) [{v[4]:5.1f} {v[5]:5.1f} {v[6]:5.1f}]"


def sets(intervals):
    return ", ".join(f"{lo:.3f} to {hi:.3f}" for lo, hi in intervals)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--quick", action="store_true", help="a fifth of the series")
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--levels", action="store_true", help="Table 4 alone: four levels, by fifths of the leftover")
    args = ap.parse_args()
    if args.levels:
        return level_table(20000 if args.quick else 100000, args.workers)
    series = 2000 if args.quick else 10000

    print(f"Table 1. Kept, percent; {series} series per cell. all (thirds by leftover) [thirds by whole fluke at the true mass]")
    print(" N  mass  push | ours37e                                        | leftover held                                  "
          "| drops 2x    | drops half  | differ")
    jobs = [(row, N, phi0, push, series) for row, (N, phi0, push) in enumerate(CELLS)]
    with ProcessPoolExecutor(max(1, args.workers)) as pool:
        for N, phi0, push, out, differ in pool.map(cell, jobs):
            a, b = out["ours37e"], out["leftover_held"]
            print(f"{N:2d}  {math.tan(phi0):4.2f}  {push:4.1f} | {show(a)} | {show(b)} | {a[7]:5.1f} {b[7]:5.1f} "
                  f"| {a[8]:5.1f} {b[8]:5.1f} | {differ:4.1f}", flush=True)

    print("\nTable 2. The rise at which a mass at 45 degrees stops being kept (the flat mark is "
          f"{stats.chi2.isf(ALPHA, 1):.2f}). Leftover held at the 10th, 50th and 90th percentile of its strong-push law.")
    print(" n   tau | ours37e | held: low  middle  high")
    for n in (3, 9):
        for tau in (10.0, 25.0, 100.0):
            plain = pass_mark(lambda D: exact_clr_p_arc(D, tau, math.pi / 4, math.pi / 2, n))
            held = [held_mark(tau, float(stats.chi2.ppf(q, n - 1)), n) for q in (0.1, 0.5, 0.9)]
            print(f"{n:2d}  {tau:4.0f} | {plain:7.2f} |      " + "  ".join("    -" if h is None else f"{h:5.2f}" for h in held))

    print("\nTable 3. Scenes, unit noise, 95%: best mass, leftover, ours37e's set, the set with the leftover held.")
    for name, readings in SCENES:
        q = quote_given_leftover(readings, scan=721)
        code = ours37e([isotropic(np.array(F, float), np.array(a, float), 1.0, 1.0) for F, a in readings])["intervals"]
        print(f"{name:34s} {q['best_mass']:6.3f}  {q['leftover']:5.2f} | {sets(code):16s} | {sets(q['intervals'])}")


if __name__ == "__main__":
    main()
