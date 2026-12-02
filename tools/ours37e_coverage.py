"""Score the one-body Gaussian ours37e cut at the true mass in common unit noise.

    python tools/ours37e_coverage.py --readings 1 10 1000 --push 0 10 1000 --mass 0 1 inf

Push is total noiseless signal length in whitened space. Each trial counts once.
Only the true-mass decision is needed, so the simulation draws its four scalar
sufficient statistics directly. This checks the statistical rule; regression
tests separately compare it with interval extraction on actual readings.
"""
import argparse
import itertools
import math
from pathlib import Path
import sys
import time

import numpy as np

if __package__ in ("", None):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from met.ours37e_clr import clr_keeps_arc_many


def physical_rise(tau, residual_energy, cross, phi):
    """Best cost reduction from a candidate on the physical [0, pi/2] arc.

    In candidate coordinates delta, the gain is
    (|S|²-|T|²) sin²(delta) + 2 (S.T) sin(delta) cos(delta).
    Check the stationary maximum if it lies on the arc, else both endpoints.
    """
    difference = residual_energy - tau
    twice_cross = 2.0 * cross
    angle = 0.5 * np.arctan2(twice_cross, -difference)
    length = np.hypot(difference, twice_cross)
    # Rationalize the small gain where the along-line energy dominates.
    ratio = np.divide(twice_cross, length - difference, out=np.zeros_like(length),
                      where=difference < 0)
    interior = np.where(difference < 0, cross * ratio, 0.5 * length + 0.5 * difference)
    s, c = (1.0, 0.0) if phi == math.pi / 2 else (math.sin(phi), math.cos(phi))
    at_zero = difference * s*s - twice_cross * s*c
    at_infinity = difference * c*c + twice_cross * c*s
    inside = (-phi <= angle) & (angle <= math.pi / 2 - phi)
    return np.maximum(0.0, np.where(inside, interior, np.maximum(at_zero, at_infinity)))


def count_kept(readings, dimension, push, mass, series, seed, level=0.95, batch_size=512):
    """Count independent series whose true mass passes the conditional test."""
    n = readings * dimension
    phi = math.atan(mass)
    # Independent streams allow chunking without changing a run's draws.
    along_z, along_chi, perp_z, perp_chi = (
        np.random.default_rng(s) for s in np.random.SeedSequence(seed).spawn(4)
    )
    kept = 0
    for start in range(0, series, batch_size):
        count = min(batch_size, series - start)
        # By rotational symmetry put the entire fixed signal along one axis.
        tau = (push + along_z.standard_normal(count))**2
        if n > 1:
            tau += along_chi.chisquare(n - 1, size=count)
        # Conditional on T, the residual S has one normal component along T
        # and independent chi-square energy in the remaining n-1 components.
        z = perp_z.standard_normal(count)
        residual = z*z
        if n > 1:
            residual += perp_chi.chisquare(n - 1, size=count)
        rise = physical_rise(tau, residual, z * np.sqrt(tau), phi)
        kept += int(np.count_nonzero(clr_keeps_arc_many(rise, tau, phi, math.pi / 2, n, 1.0 - level)))
    return kept


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--readings", nargs="+", type=int, default=[1, 10])
    parser.add_argument("--dimension", type=int, choices=(1, 2, 3), default=3)
    parser.add_argument("--push", nargs="+", type=float, default=[0.0, 10.0, 1000.0])
    parser.add_argument("--mass", nargs="+", type=float, default=[1.0], help="mass in noise units, including 0 or inf")
    parser.add_argument("--series", type=int, default=500, help="trials per cell")
    parser.add_argument("--level", type=float, default=0.95)
    parser.add_argument("--seed", type=int, default=20261202)
    args = parser.parse_args(argv)
    if min(args.readings) < 1 or args.series < 1 or args.seed < 0:
        parser.error("readings and series must be positive; seed must be nonnegative")
    if any(not (0 <= m <= math.inf) for m in args.mass):
        parser.error("mass must be nonnegative")
    if any(not (0 <= p < math.sqrt(sys.float_info.max)) for p in args.push):
        parser.error("push must have finite, representable squared length")
    if not 0 < args.level < 1:
        parser.error("level must lie strictly between 0 and 1")
    se = math.sqrt(args.level * (1 - args.level) / args.series)
    print(f"One body, unit Gaussian noise, dimension={args.dimension}, level={args.level:g}, "
          f"seed={args.seed}, Monte Carlo SE at target={se:.5f}")
    print("readings  push  mass  kept  series  coverage  seconds")
    for n, push, mass in itertools.product(args.readings, args.push, args.mass):
        start = time.perf_counter()
        kept = count_kept(n, args.dimension, push, mass, args.series, args.seed, args.level)
        print(f"{n}  {push:g}  {mass:g}  {kept}  {args.series}  {kept/args.series:.5f}  "
              f"{time.perf_counter() - start:.3f}", flush=True)


if __name__ == "__main__":
    main()
