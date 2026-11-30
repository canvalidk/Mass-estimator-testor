"""Exact-rational physical cost and outward enclosures on one common instrument."""

from dataclasses import dataclass
from fractions import Fraction
from math import inf, isqrt


def exact_rational(value):
    """Copy numerators into unbounded Python integers, including NumPy inputs."""
    if hasattr(value, "as_integer_ratio"):
        n, d = value.as_integer_ratio()
    else:
        rational = Fraction(value)
        n, d = rational.numerator, rational.denominator
    return Fraction(int(n), int(d))


def _sqrt_bounds(value, bits):
    """Adjacent dyadics enclosing the square root at relative precision bits."""
    if type(bits) is not int or bits < 1:
        raise ValueError("bits must be a positive integer")
    if value == 0:
        return Fraction(0), Fraction(0)
    n, d = value.as_integer_ratio()
    rn, rd = isqrt(n), isqrt(d)
    if rn*rn == n and rd*rd == d:
        exact = Fraction(rn, rd)
        return exact, exact
    exponent = (n.bit_length() - d.bit_length()) // 2
    step = Fraction(2) ** (exponent - bits)
    scaled = value / (step * step)
    lower = isqrt(scaled.numerator // scaled.denominator) * step
    return lower, lower if lower * lower == value else lower + step


def _quadratic_roots(a, b, c, bits):
    """Ascending root enclosures of a true quadratic, retaining multiplicity."""
    disc = b*b - 4*a*c
    if disc < 0:
        return ()
    if disc == 0:
        root = -b / (2*a)
        return ((root, root), (root, root))
    # Both evaluations avoid subtracting close terms. One root is q/a,
    # the other c/q. The sign of q also fixes their exact ordering.
    dl, du = _sqrt_bounds(disc, bits)
    if b >= 0:
        ql, qu = (-b-du)/2, (-b-dl)/2
    else:
        ql, qu = (-b+dl)/2, (-b+du)/2
    direct = tuple(sorted((ql/a, qu/a)))
    product = tuple(sorted((c/ql, c/qu)))
    return (direct, product) if (b >= 0) == (a > 0) else (product, direct)


@dataclass(frozen=True)
class CommonArc:
    """K(m)=N(m)/D(m), coefficient tuples in increasing degree order."""

    denominator: tuple
    numerator: tuple

    def __post_init__(self):
        d, e, f = map(exact_rational, self.denominator)
        a, b, c = map(exact_rational, self.numerator)
        if d <= 0 or f <= 0 or e*e >= 4*d*f:
            raise ValueError("denominator must be positive definite")
        if a < 0 or c < 0 or b*b > 4*a*c:
            raise ValueError("numerator must be positive semidefinite")
        object.__setattr__(self, "denominator", (Fraction(1), e/d, f/d))
        object.__setattr__(self, "numerator", (a/d, b/d, c/d))

    @classmethod
    def from_rows(cls, rows, covariance=(1, 0, 1)):
        """(F,a) or (F,a,scale) rows sharing covariance scale * covariance."""
        vf, cross, va = map(exact_rational, covariance)
        ff = fa = aa = Fraction(0)
        for row in rows:
            force, acceleration, *scales = map(exact_rational, row)
            if len(scales) > 1:
                raise ValueError("each row has two coordinates and an optional scale")
            scale = scales[0] if scales else Fraction(1)
            if scale <= 0:
                raise ValueError("covariance scale must be positive")
            ff += force*force/scale
            fa += force*acceleration/scale
            aa += acceleration*acceleration/scale
        return cls((vf, -2*cross, va), (ff, -2*fa, aa))

    def __add__(self, other):
        if not isinstance(other, CommonArc):
            return NotImplemented
        if self.denominator != other.denominator:
            raise ValueError("common normalized instrument shapes must agree")
        return CommonArc(self.denominator, tuple(x+y for x, y in zip(self.numerator, other.numerator)))

    def cost(self, mass):
        a, b, c = self.numerator
        d, e, f = self.denominator
        if mass == inf:
            return c/f
        m = exact_rational(mass)
        if m < 0:
            raise ValueError("physical mass must be nonnegative")
        return (a + m*(b+m*c)) / (d + m*(e+m*f))

    def _stationary(self, bits):
        """Interior stationary-mass enclosures in (minimum, maximum) order."""
        a, b, c = self.numerator
        d, e, f = self.denominator
        u, v, w = c*e-b*f, 2*(c*d-a*f), b*d-a*e
        result = [None, None]
        if u:
            roots = _quadratic_roots(u, v, w, bits)
            if u > 0:
                roots = tuple(reversed(roots))
            for i, root in enumerate(roots):
                if root[0] > 0:
                    result[i] = root
        elif v:
            root = -w/v
            if root > 0:
                result[0 if v > 0 else 1] = (root, root)
        return result

    def extrema(self, bits=96):
        """((lower, upper) for physical minimum, (lower, upper) for maximum)."""
        zero, infinity = self.cost(0), self.cost(inf)
        low, high = sorted((zero, infinity))
        least, greatest = (low, low), (high, high)
        inside_min, inside_max = self._stationary(bits)
        if inside_min is None and inside_max is None:
            return least, greatest
        a, b, c = self.numerator
        d, e, f = self.denominator
        # det(N-lambda D) times four, avoiding half-coefficients.
        roots = _quadratic_roots(4*d*f-e*e, 2*b*e-4*(a*f+c*d), 4*a*c-b*b, bits)
        if inside_min is not None:
            least = roots[0]
        if inside_max is not None:
            greatest = roots[1]
        return least, greatest

    def minimizers(self, bits=96):
        """Enclose every minimizer, including endpoint ties and flat curves."""
        a, b, c = self.numerator
        _, e, f = self.denominator
        if b == a*e and c == a*f:
            return ((Fraction(0), inf),)
        interior, _ = self._stationary(bits)
        if interior is not None:
            return (interior,)
        zero, infinity = self.cost(0), self.cost(inf)
        return tuple((m, m) for m, v in ((Fraction(0), zero), (inf, infinity)) if v == min(zero, infinity))

    def intervals(self, cutoff, bits=96):
        """Closed physical sublevel with outward-enclosed finite endpoints."""
        if cutoff == inf:
            return ((Fraction(0), inf),)
        cutoff = exact_rational(cutoff)
        n0, n1, n2 = self.numerator
        d0, d1, d2 = self.denominator
        a, b, c = n2-cutoff*d2, n1-cutoff*d1, n0-cutoff*d0
        zero = Fraction(0)
        if a == 0:
            # Infinity is a separate equality point whenever the leading
            # coefficient vanishes, even if the finite ray has no members.
            if b > 0:
                finite = ((zero, -c/b),) if c <= 0 else ()
                return finite + ((inf, inf),)
            if b < 0:
                return ((max(zero, -c/b), inf),)
            return ((zero, inf),) if c <= 0 else ((inf, inf),)
        roots = _quadratic_roots(a, b, c, bits)
        if not roots:
            return ((zero, inf),) if a < 0 else ()
        left, right = roots
        if a > 0:
            return ((max(zero, left[0]), right[1]),) if right[1] >= 0 else ()
        if right[0] <= max(zero, left[1]):
            return ((zero, inf),)
        first = ((zero, left[1]),) if left[1] >= 0 else ()
        return first + ((right[0], inf),)
