"""Exact additive state for the E20 comparison on up to three nonzero scalar rows.

At each of thirteen masses store the first three power sums of the individual
physical costs. One additional sum detects unsupported row counts. Arithmetic
is rational on the supplied declarations, so storage in bits is not bounded.
The nodes identify the rational curves; accepted mass sets are never gridded.
"""
from dataclasses import dataclass
from fractions import Fraction
from itertools import product

from explore.e20_heterogeneous_cost import _fraction, _interior_roots, _primitive, _value
from explore.e20_transverse_rise import three_scalar_rise_set, transverse_rise_set


_MASSES = tuple(range(13))
_ZERO = (Fraction(0),) * 3


def _add_entries(left, right):
    return tuple(tuple(x+y for x, y in zip(a, b)) for a, b in zip(left, right))


@dataclass(frozen=True)
class ScalarMomentState:
    """Lossless up to row sign, row scaling, permutation and empty observations."""

    moments: tuple
    fourth_trace: Fraction

    @classmethod
    def empty(cls):
        return cls((_ZERO,) * len(_MASSES), Fraction(0))

    @classmethod
    def reading(cls, force, acceleration, covariance):
        f, a = _fraction(force), _fraction(acceleration)
        (ff, fa), (af, aa) = (tuple(map(_fraction, row)) for row in covariance)
        if fa != af or ff <= 0 or ff*aa <= fa*fa:
            raise ValueError("expected a symmetric positive-definite row covariance")
        costs = [(f-m*a)**2 / (ff-2*m*fa+m*m*aa) for m in _MASSES]
        return cls(tuple((k, k*k, k**3) for k in costs), sum(k**4 for k in costs[:5]))

    def __add__(self, other):
        if not isinstance(other, ScalarMomentState):
            return NotImplemented
        return ScalarMomentState(_add_entries(self.moments, other.moments),
                                 self.fourth_trace + other.fourth_trace)

    def mass_set(self, *, alpha=.05, tau=.5):
        """Read the experimental mass set from an exact merged state."""
        if not 0 < alpha < 1 or not 0 < tau < 1:
            raise ValueError("alpha and tau must lie in (0, 1)")
        rows = tuple(_scale_for_evaluation(row) for row in self.decode())
        if len(rows) == 3:
            return three_scalar_rise_set(*zip(*rows), alpha=alpha, tau=tau)
        zero = (0, 0, ((1, 0), (0, 1)))
        padded = rows + (zero,) * (2-len(rows))
        return transverse_rise_set(*zip(*padded), alpha=alpha,
                                   reading_dimensions=(1, 1), precision="conditional-rise")

    def decode(self):
        """Return canonical nonzero (force, acceleration, covariance) rows.

        Reject a series containing more than three nonzero readings.
        Each reconstructed row has the same cost as an entire original row,
        including repeated instruments and identical readings.
        """
        # This is 24 times the sum of the fourth elementary symmetric
        # polynomials at our first five masses. Any four occupied rows are
        # all positive at one of those nodes, since each can vanish at most once.
        fourth = sum(p1**4 - 6*p1*p1*p2 + 3*p2*p2 + 8*p1*p3
                     for p1, p2, p3 in self.moments[:5]) - 6*self.fourth_trace
        if fourth:
            raise ValueError("state does not describe at most three nonzero scalar rows")
        remaining = self.moments
        rows = []
        while any(entry[0] for entry in remaining):
            if len(rows) == 3:
                raise ValueError("state does not describe at most three scalar rows")
            cubics = [_newton(entry) for entry in remaining]
            roots = [_node_costs(poly) for poly in cubics[:5]]
            for values in product(*roots):
                coefficients = _interpolate(values)
                if coefficients is None:
                    continue
                n0, n1, n2, d0, d1 = coefficients
                if (n0 < 0 or n2 < 0 or n0+n2 == 0 or n1*n1 != 4*n0*n2
                        or 4*d0 <= d1*d1):
                    continue
                costs = [(n0+n1*m+n2*m*m)/(d0+d1*m+m*m) for m in _MASSES]
                if not all(_value(poly, k) == 0 for poly, k in zip(cubics, costs)):
                    continue
                # With fewer than three occupied rows the Newton cubic has
                # padded zero roots. A nonzero squared linear numerator has
                # at most one physical zero, so the same degree-12 argument
                # still identifies a genuine row (see proof).
                if n0:
                    f, a, scale = n0, -n1/2, n0
                else:
                    f, a, scale = Fraction(0), n2, n2
                cov = ((scale*d0, -scale*d1/2), (-scale*d1/2, scale))
                rows.append((f, a, cov))
                remaining = tuple((p1-k, p2-k*k, p3-k**3)
                                  for (p1, p2, p3), k in zip(remaining, costs))
                break
            else:
                raise ValueError("cannot reconstruct scalar rows from these moments")
        return tuple(sorted(rows))


def _newton(entry):
    """Monic cubic with the three individual costs as roots, including zeros."""
    p1, p2, p3 = entry
    e2 = (p1*p1-p2)/2
    e3 = (p3-p1*p2+e2*p1)/3
    return [-e3, e2, -p1, Fraction(1)]


def _scale_for_evaluation(row):
    """Choose a binary row scale before the existing floating-point readout."""
    f, a, ((ff, fa), (_, aa)) = row
    def exponent(x):
        x = abs(x)
        hi = x.numerator.bit_length() - x.denominator.bit_length()
        return hi if x >= Fraction(2)**hi else hi-1

    # Center the two diagonal variances around one, subject to retaining
    # every nonzero component within the floating-point range, if possible.
    # Data scale linearly and covariance entries quadratically.
    shift = -(exponent(ff) + exponent(aa)) // 4
    powers = [(exponent(x), d) for x, d in ((f, 1), (a, 1), (ff, 2), (fa, 2), (aa, 2)) if x]
    for bottom in (-1022, -1074):
        lo = max(-((e-bottom)//d) for e, d in powers)
        hi = min((1022-e)//d for e, d in powers)
        if lo <= hi:
            shift = max(lo, min(hi, shift))
            break
    scale = Fraction(2)**shift
    square = scale*scale
    return (scale*f, scale*a, ((square*ff, square*fa), (square*fa, square*aa)))


def _node_costs(poly):
    # For rational declarations every root is rational. Scale by the sum of
    # the roots to use the bounded Sturm routine, then recover each rational
    # exactly using the rational-root theorem and a gap of less than 1/Q².
    total = -poly[2]
    if total == 0:
        return (Fraction(0),)
    scaled = _primitive([coefficient*total**i for i, coefficient in enumerate(poly)])
    bound = abs(scaled[-1])
    roots = {x for x in (Fraction(0), Fraction(1)) if _value(scaled, x) == 0}
    for lo, hi in _interior_roots(scaled, lambda l, r: (r-l)*2*bound**2 < 1):
        root = ((lo+hi)/2).limit_denominator(bound)
        if _value(scaled, root) != 0:
            raise ValueError("cost moments have a nonrational root")
        roots.add(root)
    return tuple(total*x for x in sorted(roots))


def _interpolate(values):
    # Five evaluations uniquely specify a nonzero squared-linear numerator
    # over a monic SPD denominator: two such curves can meet at most four
    # times. Solve also for invalid assignments and discard the singular ones.
    matrix = [[1, m, m*m, -y, -m*y, m*m*y] for m, y in zip(_MASSES, values)]
    for col in range(5):
        pivot = next((r for r in range(col, 5) if matrix[r][col]), None)
        if pivot is None:
            return None
        matrix[col], matrix[pivot] = matrix[pivot], matrix[col]
        lead = Fraction(matrix[col][col])
        matrix[col] = [x / lead for x in matrix[col]]
        for r, row in enumerate(matrix):
            if r != col and row[col]:
                factor = row[col]
                matrix[r] = [x-factor*y for x, y in zip(row, matrix[col])]
    return tuple(row[-1] for row in matrix)
