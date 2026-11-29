"""A lumped body's set made by projecting a joint region of its two parts (T74 (7)).

Measurements for the harvest of exploration E14's E14-4 (`explore/e14-ours34-walls`), the `ours35` probe's
`lump` (on main since 24 Nov) and exploration E19's probe (`explore/e19-door-b-shared-fluke`).

    python tools/two_body_projection.py          # the figures quoted in T74 (7)

A total M is kept when some split (m1, M - m1) lies in a joint region of the two parts' masses. If the
region holds the true pair with probability at least the level, the set holds the true total at least as
often: the true split is one of the splits. Two regions are measured: the sum of the two squared normal
scores against chi-square with 2 degrees (E14-4, `ours35`), and Fisher's combination of the two parts'
p-values against chi-square with 4 (E19's probe).
"""
import math
import sys
from pathlib import Path

import numpy as np
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from met import ours35 as probe                           # noqa: E402

Z95 = 1.959963984540054


def width_factor_squares(level=0.95):
    """Strong signal, two parts of equal precision: the half-width of the projected set over that of a
    direct interval for the sum, with the region z1^2 + z2^2 <= chi2_2's point."""
    return math.sqrt(stats.chi2.ppf(level, 2)) / stats.norm.ppf(0.5 + level / 2)


def width_factor_fisher(level=0.95, steps=4000):
    """The same with the region -2 ln p1 - 2 ln p2 <= chi2_4's point, p = 2 * (1 - Phi(|z|))."""
    cut = stats.chi2.ppf(level, 4)
    best = 0.0
    for i in range(steps + 1):
        z1 = 4.0 * i / steps
        rest = cut + 2.0 * math.log(2.0 * stats.norm.sf(z1))
        if rest < 0.0:
            continue
        z2 = stats.norm.isf(0.5 * math.exp(-0.5 * rest))
        best = max(best, (z1 + z2) / math.sqrt(2.0))
    return best / stats.norm.ppf(0.5 + level / 2)


def body(rng, mass, readings, signal):
    out = []
    for _ in range(readings):
        a = signal * rng.choice([-1.0, 1.0])
        out.append(probe.scalar(mass * a + rng.normal(), a + rng.normal(), 1.0, 1.0))
    return probe.ours35(out)


def lumped(signal, readings=6, n=150, seed=4, masses=(2.0, 3.0), grid=41):
    """Fraction of series in which `ours35`'s lumped set keeps the true total, and the median of its width
    over the two parts' widths added in quadrature (finite sets only)."""
    rng = np.random.default_rng(seed)
    kept, ratios = 0, []
    for _ in range(n):
        first, second = body(rng, masses[0], readings, signal), body(rng, masses[1], readings, signal)
        result = probe.lump(first, second, grid=grid)
        kept += result["p_value"](sum(masses)) > 0.05
        sets = [result["set"], first["set"], second["set"]]
        if all(len(s) == 1 and math.isfinite(s[0][1]) for s in sets):
            widths = [s[0][1] - s[0][0] for s in sets]
            ratios.append(widths[0] / math.hypot(widths[1], widths[2]))
    return kept / n, (float(np.median(ratios)) if ratios else float("nan")), len(ratios)


if __name__ == "__main__":
    print(f"width over a direct interval, strong signal: squares {width_factor_squares():.4f}, Fisher {width_factor_fisher():.4f}")
    print(f"true total kept in the Gaussian limit: squares {1 - 2 * stats.norm.sf(width_factor_squares() * Z95):.4f}, "
          f"Fisher {1 - 2 * stats.norm.sf(width_factor_fisher() * Z95):.4f}")
    for signal in (8.0, 2.0, 0.5):
        kept, ratio, finite = lumped(signal)
        print(f"ours35's lumped set, signal {signal}: true total kept {kept:.3f}; width over the parts' in quadrature {ratio:.3f} ({finite} finite sets of 150)")
