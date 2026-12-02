"""What the curve and the count do not carry (T86): two experiments they cannot tell apart, and a comparison
that needs each reading's own two lengths.

Reproduction of results in exploration E22 (`explore/e22-ours37-proof`, Codex, 1 Dec;
`explore/e22_full_3d_readings.md`, `explore/e22_persistent_push.md` and `explore/e22_zero_compatibility_measure.md`
there), written from their statements and not from the branch's code.

    python tools/what_is_carried.py         # the tables quoted in T86 (about four minutes)

**First part: two experiments.**

One body of mass 1 on the unit instrument, full 3D readings, unit noise declared on all six components.

- **A.** A block is four readings; one is pushed with energy 96 (in noise units), three are not pushed. The
  errors are as declared.
- **B.** A block is three readings, with the same total push 96 shared out so that the count comes out the
  same; the errors are 4/3 of the declared variance: a series with a fluke, which a rule that keeps its level at
  every size of fluke has to cover.

Per block both have mean fitted energy 108, mean leftover 12 and mean count 7.50, so the curve and the count
agree in the mean. What differs is how many component pairs there were: 12 against 9.

What is computed, over n blocks: the rise of the curve from its least to the true mass, whose 95% point is the
allowance a rule needs there (E22's limit: variance * (1 + 1/s) * q, with s the push energy per pair in units of
the error variance, 8 in both); how often a rule that cuts at A's 95% point keeps the true mass in B; and what
the allowance of `met/ours37.py` is in each, with the measured count and with every pair counted.

**Second part: the comparison of E22's last commit.** At a candidate mass, write each reading as a fitted vector
U_i (along the candidate line) and a leftover V_i. If the candidate is true, then given every U_i and every
length |V_i| the leftover directions are independent and uniform, whatever the size of the fluke, shared or one
for each reading. The summed cross term is then sum_i w_i B_i with w_i = |U_i| |V_i| and B_i uniform on [-1, 1]
(the cosine of a uniform direction in three dimensions). `conditional_p` ranks the observed excess cost of the
candidate over the best positive mass against redraws of that sum. A zero reading has w_i = 0 and changes nothing.
"""
import math
import sys
from pathlib import Path

import numpy as np
from scipy import integrate, optimize, stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cut_level import closed_form                         # noqa: E402

Q = float(stats.chi2.ppf(0.95, 1))
PUSH = 96.0
A_BLOCK = (PUSH, 0.0, 0.0, 0.0)
B_VARIANCE = 4.0 / 3.0


def expected_count(push_energy, variance):
    """E[3 P(chi2_6 <= E)] for one 3D reading on the unit instrument: E is its energy in declared noise units."""
    if push_energy > 0:
        at = lambda x: stats.chi2.cdf(variance * x, 6) * stats.ncx2.pdf(x, 6, push_energy / variance)
    else:
        at = lambda x: stats.chi2.cdf(variance * x, 6) * stats.chi2.pdf(x, 6)
    return 3.0 * integrate.quad(at, 0.0, np.inf, limit=400)[0]


def matched_b_block():
    """B's three pushes (96 - 64 t, 32 t, 32 t) with t chosen so that the block's expected count is A's."""
    target = expected_count(PUSH, 1.0) + 3.0 * expected_count(0.0, 1.0)
    per_block = lambda t: expected_count(PUSH - 64.0 * t, B_VARIANCE) + 2.0 * expected_count(32.0 * t, B_VARIANCE)
    t = optimize.brentq(lambda t: per_block(t) - target, 0.0, 1.0)
    return (PUSH - 64.0 * t, 32.0 * t, 32.0 * t), target, (per_block(0.0), per_block(1.0))


def simulate(rng, pushes, variance, n_blocks, nsim, chunk=2000):
    """Series of n_blocks blocks at the true mass 1 (angle pi/4). Returns per-series arrays and the number of pairs."""
    N = len(pushes) * n_blocks
    amp = np.tile(np.sqrt(np.asarray(pushes, dtype=float)), n_blocks)
    along = amp[:, None] * np.full((N, 3), 1.0 / math.sqrt(3.0)) * math.sqrt(0.5)      # F* = a* at mass 1
    out = dict(rise=[], least=[], greatest=[], count=[], fitted=[])
    for _ in range(nsim // chunk):
        e = rng.normal(scale=math.sqrt(variance), size=(chunk, 2, N, 3))
        F, a = along[None] + e[:, 0], along[None] + e[:, 1]
        A = np.einsum("nij,nij->n", F, F)
        B = np.einsum("nij,nij->n", a, a)
        C = np.einsum("nij,nij->n", F, a)
        mid, rho = 0.5 * (A + B), np.sqrt((0.5 * (A - B)) ** 2 + C ** 2)
        least = np.where(C >= 0, mid - rho, np.minimum(A, B))
        greatest = np.where(C <= 0, mid + rho, np.maximum(A, B))
        at_truth = mid - C
        energy = np.einsum("nij,nij->ni", F, F) + np.einsum("nij,nij->ni", a, a)
        out["rise"].append(at_truth - least)
        out["least"].append(least)
        out["greatest"].append(greatest)
        out["count"].append((3.0 * stats.chi2.cdf(energy, 6)).sum(axis=1))
        out["fitted"].append(A + B - at_truth)
    return {key: np.concatenate(v) for key, v in out.items()}, 3 * N


def ours37_allowance(least, greatest, count):
    """The allowance of met/ours37.py and its two parts (Student's, and the last)."""
    u, b, w = closed_form(count)
    student, last = u * least, b * least * least / (greatest - least)
    return np.maximum(Q / w, student + last), student, last


def excess_cost(H, K, S):
    """K(candidate) minus the least of K over the positive masses, for a candidate at mass 1 on the unit
    instrument. At a line at angle d from the candidate the curve is K cos^2 d + H sin^2 d - S sin 2d, so the
    excess is the max over |d| <= pi/4 of (K - H) sin^2 d + S sin 2d = c - c cos 2d + S sin 2d, c = (K - H) / 2."""
    c = 0.5 * (K - H)
    return np.where(H >= K, c + np.sqrt(c * c + S * S), c + np.abs(S))


def conditional_p(rng, U, V, redraws=999, block=111):
    """U, V: (nsim, N, 3) fitted and leftover vectors at the candidate mass 1. The p-value of each series, given
    every U_i and |V_i|: (1 + redraws at least as costly) / (1 + redraws)."""
    Hi, Ki, Si = (U * U).sum(-1), (V * V).sum(-1), (U * V).sum(-1)
    H, K, S = Hi.sum(1), Ki.sum(1), Si.sum(1)
    w = np.sqrt(Hi * Ki)
    observed = excess_cost(H, K, S)
    count = np.zeros(len(H))
    done = 0
    while done < redraws:
        n = min(block, redraws - done)
        B = rng.uniform(-1.0, 1.0, size=(n,) + w.shape)
        count += (excess_cost(H[None], K[None], (w[None] * B).sum(-1)) >= observed[None]).sum(0)
        done += n
    return (1.0 + count) / (1.0 + redraws)


ERROR_LAWS = ("as declared", "one size for the series", "a size for each reading", "each reading 1 or 10")


def errors(rng, law, nsim, N):
    """Errors of N 3D readings in noise units, (nsim, 2, N, 3). The sizes are heavy-tailed (absolute Cauchy)."""
    e = rng.normal(size=(nsim, 2, N, 3))
    if law == "one size for the series":
        e *= np.abs(rng.standard_cauchy(size=(nsim, 1, 1, 1)))
    elif law == "a size for each reading":
        e *= np.abs(rng.standard_cauchy(size=(nsim, 1, N, 1)))
    elif law == "each reading 1 or 10":
        e *= rng.choice([1.0, 10.0], size=(nsim, 1, N, 1))
    elif law != "as declared":
        raise ValueError(law)
    return e


def rejection_rate(rng, law, N, push, nsim, level=0.05):
    """How often the comparison rejects the true mass (1) at the stated level; each reading pushed by `push`."""
    e = errors(rng, law, nsim, N)
    fitted = e[:, 0].copy()                               # at mass 1: U = (F + a) / sqrt 2 carries the push
    fitted[:, :, 0] += push
    return float(np.mean(conditional_p(rng, fitted, e[:, 1]) <= level))


def three_uniforms_tail(z):
    """P(|B1 + B2 + B3| >= z) for independent uniforms on [-1, 1], 0 <= z <= 1."""
    return ((3.0 - z) ** 3 - 3.0 * (1.0 - z) ** 3) / 24.0


def main():
    pushes_b, count_a, (count_lo, count_hi) = matched_b_block()
    print(f"expected count a block: A {count_a:.4f}; B from {count_lo:.4f} at (96, 0, 0) to {count_hi:.4f} at (32, 32, 32); "
          f"matched at pushes ({pushes_b[0]:.3f}, {pushes_b[1]:.3f}, {pushes_b[2]:.3f})")
    rng = np.random.default_rng(2026120203)
    for n in (10, 40, 160):
        print(f"{n} blocks, 40,000 series each")
        sharp = None
        for name, pushes, variance in (("A", A_BLOCK, 1.0), ("B", pushes_b, B_VARIANCE)):
            r, pairs = simulate(rng, pushes, variance, n, 40_000)
            need = float(np.quantile(r["rise"], 0.95))
            s = PUSH * n / (pairs * variance)
            print(f"  {name}: pairs {pairs}; a block's mean fitted {r['fitted'].mean() / n:.2f}, leftover {r['least'].mean() / n:.3f}, "
                  f"count {r['count'].mean() / n:.4f}; 95% point of the rise {need:.3f} (limit {variance * (1 + 1 / s) * Q:.3f})")
            for label, count in (("measured count", r["count"]), ("every pair counted", np.full_like(r["least"], float(pairs)))):
                total, student, last = ours37_allowance(r["least"], r["greatest"], count)
                print(f"     ours37, {label}: allowance {np.median(total):.2f} = Student's {np.median(student):.2f} + last part "
                      f"{np.median(last):.2f}; keeps the true mass in {np.mean(r['rise'] <= total):.4f}; "
                      f"width over the width needed {math.sqrt(np.median(total) / need):.2f}")
            if name == "A":
                sharp = need
            else:
                print(f"     a rule that cuts at A's 95% point ({sharp:.3f}) keeps the true mass in B in "
                      f"{np.mean(r['rise'] <= sharp):.4f} (E22's limit: {stats.chi2.cdf(0.75 * Q, 1):.4f})")


if __name__ == "__main__":
    main()

    print("the comparison given each reading's two lengths: true mass rejected at 5%, 20,000 series a cell")
    rng = np.random.default_rng(5150)
    print("   readings, push | " + " | ".join(ERROR_LAWS))
    for N, push in ((1, 0.0), (2, 2.0), (4, 0.0), (4, 8.0), (8, 2.0)):
        print(f"   {N}, {push:g} | " + " | ".join(f"{rejection_rate(rng, law, N, push, 20_000):.4f}" for law in ERROR_LAWS))
    print(f"E22's matched pair: p = {three_uniforms_tail(0.98):.4f} in one series and 0.0200 in the other")
