"""A cost-ordered conditional angular comparison on unit scalar instruments.

Coordinates are force, acceleration. Exactly zero observed pairs are omitted.
The code evaluates membership without an angle grid. Gram arithmetic
uses rational inputs and the normal and F cutoffs are evaluated numerically.
"""
from dataclasses import dataclass
from fractions import Fraction
import math

from scipy.special import ndtri_exp
from scipy.stats import f

from explore.e20_heterogeneous_cost import _fraction


@dataclass(frozen=True)
class OrderedAngularComparison:
    ff: Fraction
    fa: Fraction
    aa: Fraction
    dimension: int
    floor: Fraction
    upper: Fraction | float
    lower_bad: Fraction | float
    upper_bad: Fraction | float

    @classmethod
    def from_rows(cls, rows, *, alpha=.05, lower_tail_share=.5):
        """Predeclare the share of rejection probability in the low angular tail
        when the candidate leaves more energy unexplained than it explains.
        """
        if not 0 < alpha < 1 or not 0 < lower_tail_share < 1:
            raise ValueError("alpha and lower_tail_share must be in (0,1)")
        ff = fa = aa = Fraction(0)
        count = 0
        for force, acceleration in rows:
            force, acceleration = _fraction(force), _fraction(acceleration)
            if not force and not acceleration:
                continue
            ff += force*force
            fa += force*acceleration
            aa += acceleration*acceleration
            count += 1
        floor = _fraction((-ndtri_exp(math.log(alpha)-math.log(2)))**2)
        if count < 2:
            return cls(ff, fa, aa, count, floor, 0, 0, 0)
        df = count-1
        def odds(value):
            return math.inf if value == math.inf else _fraction(value)/df
        # If V is uniform in direction, squared-cosine odds have law F(1,df)/df.
        # Invert the lower CDF of the reciprocal F for small upper-tail sizes.
        def upper_odds(size):
            reciprocal = f.ppf(size, df, 1)
            return math.inf if reciprocal == 0 else 1/(_fraction(reciprocal)*df)
        return cls(ff, fa, aa, count, floor, upper_odds(alpha),
                   odds(f.ppf(alpha*lower_tail_share, 1, df)),
                   upper_odds(alpha*(1-lower_tail_share)))

    def accepts(self, mass):
        """Does this candidate belong to the closed physical-cost sublevel?"""
        if mass == math.inf:
            k = self.aa
        else:
            mass = _fraction(mass)
            if mass < 0:
                raise ValueError("mass must be nonnegative")
            k = (self.ff-2*mass*self.fa+mass*mass*self.aa)/(1+mass*mass)
        if self.dimension < 2:
            return True
        energy = self.ff+self.aa
        determinant = self.ff*self.aa-self.fa**2
        if self.fa <= 0:
            floor_pass = k-min(self.ff, self.aa) <= self.floor
        else:
            # Physical minimum is the smaller eigenvalue. Compare without
            # subtracting two nearly equal numbers or rounding the eigenvalue.
            gap = energy-2*(k-self.floor)
            floor_pass = gap >= 0 and gap*gap >= energy**2-4*determinant
        if floor_pass or determinant == 0:
            return floor_pass

        # P(k)=k(E-k)-det(G) is the squared inner product of the fitted
        # and residual vectors in candidate coordinates.
        # It increases on the better half, so the first possible higher-cost
        # pass there is at this candidate's cost.
        middle = _fraction(energy)/2
        if k <= middle and (self.upper == math.inf
                            or k*(energy-k)-determinant <= self.upper*determinant):
            return True

        # On the worse half P decreases, so test if its attainable range
        # at costs >= k meets the allowed closed interval of P values.
        start = max(k, middle)
        p_start = start*(energy-start)-determinant
        # A physical interior worst line has P=0. At an endpoint P=fa².
        p_end = 0 if self.fa <= 0 else self.fa**2
        return (self.lower_bad != math.inf and p_start >= self.lower_bad*determinant
                and (self.upper_bad == math.inf or p_end <= self.upper_bad*determinant))
