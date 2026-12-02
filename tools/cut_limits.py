"""What the cut of the curve leaves open and where it fails (T87): the least last coefficient on one fixed
instrument, two instruments of different noise shapes, and the one coefficient that is forced.

Reproduction of two results of exploration E22 (`explore/e22-ours37-proof`, Codex, 30 Nov;
`explore/e22_fixed_arc_forcing.md` and `explore/e22_heterogeneous_certificate.md` there) and one of exploration
E20 (`explore/e20-ours36-nonemptiness`, Codex, 30 Nov; `explore/e20_repeat_selection.md`, "What sets the width
near a strongly measured mass"), written from their statements and not from the branches' code.

    python tools/cut_limits.py              # the tables quoted in T87 (about three minutes)

**The last coefficient.** T85's calibrated coefficient a(M) protects every shared noise shape. On the one
instrument whose two channels have uncorrelated unit noise, the positive masses are a quarter of the circle of
lines, and a smaller coefficient is enough. `fixed_instrument_table` measures the level of the rule
"rise <= u k + a k^2 / (l - k)" over the positive masses, three pairs, at coefficients round E22's 299.104.

**Two noise shapes.** Two scalar instruments j = 1, 2 with whitening B_j (F, a) = (F - t_j a, eps a), t = (1, 2),
eps = 1e-6; declared covariance B_j^-1 B_j^-T. A body of mass 3; both readings have true (F, a) = (3 L, L),
L = 1e4; the stacked whitened error has length R = 100 and a uniform direction. In whitened coordinates the mass
m is the line through (m - t_j, eps) on instrument j, so a mass within about eps of t_j can fit any reading of
instrument j exactly. `two_shapes` computes the curve's least and greatest over the positive masses and applies
the rule of `met/ours37.py`.

**The forced coefficient.** N full 3D readings on the unit instrument, every one pushed hard, an interior true
mass, a stacked error of length R and uniform direction. `strong_push_law` measures how often the rise of the
curve at the true mass is at most a given multiple of the curve's least, beside the F law with 1 and 3N - 1
degrees that the limit gives.
"""
import math
import sys
from pathlib import Path

import numpy as np
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cut_level import closed_form, curve_state, draw, level_calibrated      # noqa: E402

Q = float(stats.chi2.ppf(0.95, 1))
E22_FIXED_INSTRUMENT = 299.104                            # E22's least coefficient, three pairs, unit instrument
E22_EVERY_SHAPE = 1692.1327                               # T85's calibrated a(3) = A(3) / 2

# cells: (true angle, push over the size of the fluke)
FIXED_CELLS = ((0.0, 0.0), (0.0, 0.3), (0.0, 1.0), (math.pi / 32, 0.0), (math.pi / 8, 0.0), (math.pi / 4, 0.0),
               (math.pi / 4, 0.7), (math.pi / 2, 0.0))


def fixed_instrument_level(rng, coefficient, phi0, ratio, nsim, size=1e4):
    """Level over the positive masses with last coefficient `coefficient`, three pairs; the fluke is large enough
    (size 1e4 noise units) for the first term of the allowance to play no part."""
    q3 = float(stats.f.ppf(0.95, 1, 2))
    return level_calibrated(rng, 3, phi0, ratio * size, size, nsim, True, coefficient=(2.0 * coefficient, q3))


def fixed_instrument_table(rng, coefficients, nsim):
    return {a: [fixed_instrument_level(rng, a, phi0, ratio, nsim) for phi0, ratio in FIXED_CELLS] for a in coefficients}


T = np.array([1.0, 2.0])
EPS, LENGTH, TRUE_MASS = 1e-6, 1e4, 3.0


def two_shapes_draw(rng, n, size=100.0):
    """Whitened readings Y: (n, 2 instruments, 2 coordinates)."""
    e = rng.normal(size=(n, 4))
    e *= size / np.linalg.norm(e, axis=1, keepdims=True)
    Y = np.empty((n, 2, 2))
    Y[:, :, 0] = (TRUE_MASS - T)[None] * LENGTH + e[:, [0, 2]]
    Y[:, :, 1] = LENGTH * EPS + e[:, [1, 3]]
    return Y


def two_shapes_curve(Y, m):
    """K(m): the summed squared distance from each Y_j to the line through (m - t_j, eps). m: (n,)."""
    dx = np.asarray(m, dtype=float)[:, None] - T
    return ((Y[..., 0] * EPS - Y[..., 1] * dx) ** 2 / (dx * dx + EPS * EPS)).sum(-1)


def two_shapes(Y):
    """The rule of met/ours37.py on these readings. Returns kept (the true mass), least, greatest, cost at truth."""
    n = Y.shape[0]
    own_fit = T[None] + EPS * Y[..., 0] / Y[..., 1]                 # the mass that fits reading j exactly
    grid = np.concatenate([[0.0, TRUE_MASS], np.geomspace(1e-3, 1e3, 121), T])
    values = np.stack([two_shapes_curve(Y, np.full(n, g)) for g in grid] + [(Y[..., 1] ** 2).sum(-1)], 0)   # last: infinite mass
    least, greatest = values.min(0), values.max(0)
    for j in range(2):                                              # the narrow dip round each reading's own fit
        centre = np.where(own_fit[:, j] > 0, own_fit[:, j], 0.0)
        width = 50.0 * np.abs(EPS * Y[:, j, 0] / Y[:, j, 1] ** 2) + 1e-12
        for step in np.linspace(-1.0, 1.0, 41):
            least = np.minimum(least, two_shapes_curve(Y, np.maximum(centre + step * width, 0.0)))
    count = (1.0 - np.exp(-0.5 * (Y ** 2).sum(-1))).sum(-1)        # 2 * P(chi2_2 <= E) summed: one pair each
    u, b, w = closed_form(count)
    allowance = np.maximum(Q / w, u * least + b * least * least / (greatest - least))
    at_truth = two_shapes_curve(Y, np.full(n, TRUE_MASS))
    return at_truth <= np.minimum(greatest, least + allowance), least, greatest, at_truth


def two_shapes_readings(Y_row):
    """One series as (force, acceleration, covariance) in the declared units, for met/ours37.py."""
    out = []
    for j in range(2):
        inverse = np.array([[1.0, T[j] / EPS], [0.0, 1.0 / EPS]])
        Fa = inverse @ Y_row[j]
        out.append((float(Fa[0]), float(Fa[1]), inverse @ inverse.T))
    return out


STRONG_FACTORS = (0.5, 0.8, 1.0, 1.25)
STRONG_TRUE_ANGLE = math.atan(1.7)


def strong_push_law(rng, N, factors, R, nsim, push=1e5):
    """[(measured, limit)] for each factor x: P(rise at the true mass <= x u(3N) least), every reading pushed by
    `push` noise units; the limit is P(F(1, 3N - 1) <= (3N - 1) x u(3N))."""
    M = 3 * N
    u = float(closed_form(float(M))[0])
    F, a = draw(rng, nsim, N, 3, STRONG_TRUE_ANGLE, [push] * N, R)
    A, B, C, least, _, _ = curve_state(F, a, 3)
    s0, c0 = math.sin(STRONG_TRUE_ANGLE), math.cos(STRONG_TRUE_ANGLE)
    rise = A * c0 * c0 - 2.0 * C * s0 * c0 + B * s0 * s0 - least
    return [(float(np.mean(rise <= x * u * least)), float(stats.f.cdf((M - 1) * x * u, 1, M - 1))) for x in factors]


def ours36_coefficient(M, alpha=0.05):
    """The coefficient on the least that met/ours36.py's split of its level gives at a strong push."""
    h = min(alpha / 2.0, alpha / M ** 2)
    w = (alpha - h) / (1.0 - h)
    return float(stats.t.ppf(1.0 - w / 2.0, M - 1)) ** 2 / (M - 1)


def main():
    rng = np.random.default_rng(20261202)
    print("0. Every reading pushed hard (1e5 noise units): P(rise at the true mass <= x u least), measured / the F law; 400,000 series a cell")
    print("   readings, u at their count, size of the fluke | x = " + ", ".join(f"{x:g}" for x in STRONG_FACTORS))
    for N in (1, 2, 6):
        for R in (1.0, 40.0):
            row = strong_push_law(rng, N, STRONG_FACTORS, R, 400_000)
            print(f"   {N}, {float(closed_form(3.0 * N)[0]):.4f}, {R:g} | " + " ".join(f"{m:.4f}/{e:.4f}" for m, e in row))
    print(f"   ours36 at three leftover directions: {ours36_coefficient(3):.4f} against {float(closed_form(3.0)[0]):.4f}; "
          f"widths in the ratio {math.sqrt(ours36_coefficient(3) / float(closed_form(3.0)[0])):.4f}")
    rng = np.random.default_rng(299104)
    print("1. One fixed instrument, three pairs: the level over the positive masses by last coefficient (2,000,000 series a cell)")
    print("   cells: truth at mass 0 with push/size 0, 0.3, 1; truth at angle pi/32, pi/8, pi/4 with no push; pi/4 with 0.7; truth at infinite mass, no push")
    for a, row in fixed_instrument_table(rng, (150.0, 250.0, E22_FIXED_INSTRUMENT, 350.0, E22_EVERY_SHAPE), 2_000_000).items():
        print(f"   a = {a:9.3f}: " + " ".join(f"{c:.4f}" for c in row))
    rng = np.random.default_rng(92847)
    Y = two_shapes_draw(rng, 400_000)
    kept, least, greatest, at_truth = two_shapes(Y)
    leftover = np.abs(Y[:, :, 1] - LENGTH * EPS)
    larger, smaller = leftover.max(1), leftover.min(1)
    event = ((leftover ** 2).sum(1) >= 1000.0) & (larger > 16.0 * smaller)
    u2 = float(closed_form(2.0)[0])
    print(f"2. Two noise shapes: the true mass is kept in {kept.mean():.4f} of 400,000 series at a stated 0.95")
    print(f"   E22's event has frequency {event.mean():.4f} (exact 0.0715) and the true mass is rejected on {1 - kept[event].mean():.4f} of it")
    print(f"   rejected {1 - kept.mean():.4f}; (4 / pi) atan(1 / sqrt(u)) = {(4 / math.pi) * math.atan(1 / math.sqrt(u2)):.4f}: one leftover more than {math.sqrt(u2):.1f} times the other")
    print(f"   median of least / (smaller leftover)^2: {np.median(least / smaller ** 2):.3f}; of cost at the true mass / (sum of squared leftovers): {np.median(at_truth / (leftover ** 2).sum(1)):.3f}")


if __name__ == "__main__":
    main()
