"""T97. Experimental cost cutoff for repeats on a common unit instrument.

Each input row consists of a whitened force and acceleration, with either
one component each or three components each. The physical arc in these
coordinates is the unit quadrant. No physical mass conversion is performed.
This is a separate check of the E22 proposal, not part of ours37e.
"""
from dataclasses import dataclass
import math

import numpy as np
from scipy.special import betaincinv, chdtr
from scipy.stats import chi2


@dataclass(frozen=True)
class RepeatMoments:
    """Additive quadratic and quartic coefficients plus the smooth count."""
    dimension: int
    gram: tuple
    count: float
    quartic: tuple

    @classmethod
    def from_whitened(cls, force, acceleration):
        """Arrays of shape (number of readings, 1 or 3), in the same frame."""
        x, y = np.asarray(force, dtype=float), np.asarray(acceleration, dtype=float)
        if x.shape != y.shape or x.ndim != 2 or x.shape[1] not in (1, 3):
            raise ValueError("expected matched (N,1) or (N,3) channels")
        if not np.isfinite(x).all() or not np.isfinite(y).all():
            raise ValueError("expected finite readings")
        r = x.shape[1]
        # The normal (p,q) gives per-row cost A p² + 2 B pq + C q².
        a, b, c = (np.einsum('ij,ij->i', u, v) for u, v in ((x, x), (x, y), (y, y)))
        gram = tuple(map(math.fsum, (a, b, c)))
        fourth = tuple(map(math.fsum, (a*a, 4*a*b, 2*a*c+4*b*b, 4*b*c, c*c)))
        return cls(r, gram, r*math.fsum(chdtr(2*r, a+c)), fourth)

    def __add__(self, other):
        if not isinstance(other, RepeatMoments):
            return NotImplemented
        if self.dimension != other.dimension:
            raise ValueError("different reading dimensions")
        return RepeatMoments(self.dimension,
                             tuple(a+b for a, b in zip(self.gram, other.gram)),
                             self.count + other.count,
                             tuple(a+b for a, b in zip(self.quartic, other.quartic)))

    def at_normal(self, p, q):
        """Return K and Q4 for a supplied unit normal (p,q)."""
        a, b, c = self.gram
        k = math.fsum((a*p*p, 2*b*p*q, c*q*q))
        fourth = math.fsum(v*p**(4-i)*q**i for i, v in enumerate(self.quartic))
        return max(0., k), max(0., fourth)


def _known_cut(m, x, least, greatest, floor, beta):
    """E22's conservative bound for m scalar component pairs, fixed beta."""
    if m <= 1:
        return greatest
    d = m-1
    # u = F.isf(beta, 1, d)/d. Use the small beta tail directly.
    z = float(betaincinv(.5*d, .5, beta))
    if z == 0. or beta**(2/d) == 0.:
        return greatest
    u = (1-z)/z
    rho = math.sqrt(-math.expm1(2*math.log(beta)/d))
    a = 4*rho*(1+rho)/beta**(2/d)
    transition = 2*(u + math.sqrt(u*u+u))
    if x <= transition:
        b = transition/2
    else:
        # Lower root, divided through by x for very large spreads.
        inv = 1/x
        b = 2*u*(1+inv)/(1+math.sqrt(max(0., 1-4*u*(1+inv)*inv)))
    return min(greatest, least + max(floor, least*(b + max(0., a-x))))


@dataclass(frozen=True)
class RepeatCut:
    cost: float
    first_cost: float
    min_rows: int


def repeat_cut(summary, *, alpha=.05):
    """Return the T97 cost limit. Keep angles with K <= cost.

    The analytic bound uses a conservative enlargement of the E22
    candidate test. These floating-point evaluations are not enclosures.
    """
    if not 0 < alpha <= .1 or alpha/2 == 0:
        raise ValueError("require 0 < alpha <= .1 with representable half-tail")
    r = summary.dimension
    a, b, c = summary.gram
    eigen, axes = np.linalg.eigh([[a, b], [b, c]])
    low, high = max(0., float(eigen[0])), float(eigen[1])
    least = low if b > 0 else min(a, c)
    greatest = high if b < 0 else max(a, c)
    floor = float(chi2.isf(alpha, 1))
    first = max(1, math.ceil(summary.count / r))
    if greatest <= least + floor:
        return RepeatCut(greatest, greatest, first)
    gap = high-low
    spread = gap/low if low else math.inf

    def cut(j):
        delta = .5*alpha*j**(-.25)
        return _known_cut(r*j, spread, least, greatest, floor, alpha-delta)

    initial = cut(first)
    if least <= 0 or initial <= least+floor:
        return RepeatCut(initial, initial, first)
    # Every angle surviving the first cut is close to the low eigenline
    # when the gap is large. Bound its fourth norm by the triangle inequality.
    _, q4 = summary.at_normal(*axes[:, 0])
    _, high_q4 = summary.at_normal(*axes[:, 1])
    sine = math.sqrt(max(0., (initial-low)/gap))
    bound = (q4**.25 + sine*high_q4**.25)/math.sqrt(least)
    if bound >= 1 or bound <= 0:
        return RepeatCut(initial, initial, first)
    upper = bound**4
    # The exact directional ratio is at least 1/N, and near (r+2)/(rN+2)
    # with high probability at truth. Use the first count in the error bound.
    relative = math.sqrt(16/(alpha*r*(r+2))) * first**(-.375)
    inferred = max(first, math.ceil(1/upper),
                   math.ceil(((r+2)*(1-relative)/upper-2)/r))
    return RepeatCut(cut(inferred), initial, inferred)
