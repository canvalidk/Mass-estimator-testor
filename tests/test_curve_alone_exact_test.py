"""With nothing carried beside the curve, the unweighted score is the only best exact test (T83 (5)).

Harvested 29 Nov 2026 from the exploration branch `explore/e15-door-a-uniqueness` (Antigravity, 24 Nov; its
E15-1). The proof is read line by line (T83 (5)); these are the checks beside it, on main's curve and score
and on the one-instrument model itself. The count example is Claude's. Nothing is imported from the branch.
"""
import math
import sys
from pathlib import Path

import numpy as np
import pytest
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from shared_fluke_size import at                          # noqa: E402

from met.full import Reading                              # noqa: E402

Z = 1.959963984540054


def _series(rng, mass, m, signal):
    """m direct scalar-pair readings on one isotropic instrument (unit noise on force and acceleration)."""
    out = []
    for _ in range(m):
        a = signal * rng.choice([-1.0, 1.0])
        out.append(Reading((mass * a + rng.normal(),), (a + rng.normal(),), ((1.0, 0.0), (0.0, 1.0))))
    return out


def test_at_the_true_mass_the_curves_three_numbers_are_what_the_theorem_says():
    """On main's code: the score is standard normal, the leftover less the score's share has mean M - 1 and
    is uncorrelated with the score."""
    rng = np.random.default_rng(15)
    m, rows = 5, []
    for _ in range(3000):
        k, _, z, count = at(_series(rng, 2.0, m, 1.0), 2.0)
        rows.append((z, k - z * z))
        assert count == m and k - z * z > -1e-9
    z, w = np.array(rows).T
    assert z.std() == pytest.approx(1.0, abs=0.04) and w.mean() == pytest.approx(m - 1, abs=0.15)
    assert abs(np.corrcoef(z * z, w)[0, 1]) < 0.05


def test_a_weighted_test_needs_the_count():
    """Claude's. Student's test (T82 (3)) reads the leftover and is exact when told the count. Assuming three
    leftover directions, it rejects the true mass in 0.145, 0.050 and 0.008 of series at two, three and six."""
    cut = stats.t.ppf(0.975, 2)
    got = [2 * stats.t.sf(cut, true - 1) for true in (2, 3, 6)]
    assert got == pytest.approx([0.1454, 0.05, 0.0077], abs=2e-4)


def test_without_exactness_the_leftover_can_be_read():
    """Rejecting when the leftover less the score's share is between 10 and 10.5 never rejects the true mass
    in more than 4.43% of series, at any count (the most is at twelve leftover directions)."""
    band = [stats.chi2.cdf(10.5, k) - stats.chi2.cdf(10.0, k) for k in range(1, 400)]
    assert max(band) == pytest.approx(0.04434, abs=1e-5) and int(np.argmax(band)) + 1 == 11
    assert max(band) < 0.05


@pytest.mark.parametrize("m", [2, 5])
def test_the_rule_that_switches_where_the_mass_explains_little_is_exact_and_weaker(m):
    """The branch's rule: where the mass explains less than the leftover less the score's share, reject a
    score near zero in place of a large one. One instrument, the model itself: U ~ N(cos d mu, I),
    V ~ N(sin d mu, I). It rejects the true mass in 5% of series, and at an alternative it rejects less
    often than the unweighted score."""
    rng = np.random.default_rng(100 + m)
    n, near = 400_000, stats.norm.ppf(0.525)              # P(|X| < near) = 0.05
    mu = np.zeros(m)
    mu[0] = 2.0

    def rates(delta):
        u = math.cos(delta) * mu + rng.normal(size=(n, m))
        v = math.sin(delta) * mu + rng.normal(size=(n, m))
        q = np.einsum("ij,ij->i", u, u)
        x = np.einsum("ij,ij->i", u, v) / np.sqrt(q)
        w = np.einsum("ij,ij->i", v, v) - x * x
        plain = np.abs(x) > Z
        switched = np.where(q >= w, plain, np.abs(x) < near)
        return plain.mean(), switched.mean()

    plain0, switched0 = rates(0.0)
    assert plain0 == pytest.approx(0.05, abs=0.002) and switched0 == pytest.approx(0.05, abs=0.002)
    plain1, switched1 = rates(0.4)
    assert plain1 > switched1 + 0.003
