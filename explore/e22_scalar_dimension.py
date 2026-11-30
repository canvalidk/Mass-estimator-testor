"""Scalar-only E22 reporting comparison using the energy in the carried curve."""

from decimal import Context, Decimal, ROUND_FLOOR
from fractions import Fraction
from itertools import chain
from math import ceil

from explore.e22_calibration_export import CHI2_UPPER_95
from explore.e22_common_arc import exact_rational
from explore.e22_common_export import CommonEvidence, CommonQuote, common_quote_95

# Verified upper bracket for the unique central-endpoint root on the quadrant.
ORTHOGONAL_THREE_UPPER_95 = Fraction("299.16")


def scalar_dimension_bounds(energy, count_lower, *, rank, bits=64):
    """Lower bounds for the real Jensen dimension and the integer row count.

    Inputs refer to one scalar series. Rank is the exact rank of its channel
    Gram. The second bound includes rank and can jump as the observations vary.
    """
    energy, count_lower = map(exact_rational, (energy, count_lower))
    if type(bits) is not int or bits < 1:
        raise ValueError("bits must be a positive integer")
    if energy == count_lower == rank == 0:
        return Fraction(0), 0
    if energy <= 0 or not 0 <= count_lower < energy/2 or rank not in (1, 2):
        raise ValueError("invalid energy, scalar count bound, or Gram rank")
    down = Context(prec=64, rounding=ROUND_FLOOR)

    def certifies(dimension):
        # H_E(dimension) <= count_lower proves dimension <= nu. An
        # inconclusive upper bound can only cost precision in the result.
        x = energy/(2*dimension)
        if x >= 256:
            return dimension <= count_lower
        exponent = down.divide(Decimal(-x.numerator), Decimal(x.denominator))
        lower_exp = max(Decimal(0), down.next_minus(down.exp(exponent)))
        upper_count = dimension*(1-Fraction(lower_exp))
        return upper_count <= count_lower

    low = max(Fraction(1), count_lower)
    high = 2*low
    while certifies(high):
        low, high = high, 2*high
    for _ in range(bits):
        mid = (low+high)/2
        if certifies(mid):
            low = mid
        else:
            high = mid
    return low, max(rank, ceil(low))


def scalar_dimension_quote_95(readings, *, integer=False, bits=96, cells=256, fixed_arc=True):
    """Outward scalar quote at the inferred dimension, with the fading floor.

    The default encloses the real-dimension comparison. integer=True encloses
    the integer comparison, whose ideal cutoff can be discontinuous.
    On orthogonal channel endpoints, fixed_arc also applies the proved
    three-dimensional bound as the inferred dimension rises from two to three.
    The comparison count is applied only after pooling the original evidence.
    """
    def checked_rows():
        for row in readings:
            if len(row.force) != 1 or len(row.acceleration) != 1:
                raise ValueError("dimension inference requires scalar readings")
            yield row

    rows = checked_rows()
    try:
        first = next(rows)
    except StopIteration:
        return common_quote_95([], bits=bits, cells=cells)
    state = CommonEvidence.from_readings(chain((first,), rows))
    return quote_scalar_evidence_95(state, integer=integer, bits=bits,
                                    cells=cells, fixed_arc=fixed_arc)


def quote_scalar_evidence_95(state, *, integer=False, bits=96, cells=256, fixed_arc=True):
    """Quote pooled CommonEvidence that the caller declares came from scalar readings.

    A CommonEvidence value alone cannot identify how its coordinates were
    grouped into vector observations. Use scalar_dimension_quote_95 on raw
    readings to check the scalar declaration when assembling the evidence.
    """
    a, b, c = state.arc.numerator
    _, e, f = state.arc.denominator
    energy = (4*(f*a+c)-2*e*b)/(4*f-e*e)
    rank = 0 if energy == 0 else (2 if 4*a*c > b*b else 1)
    real, whole = scalar_dimension_bounds(energy, state.count_lower, rank=rank, bits=bits)
    dimension = Fraction(whole) if integer else real
    reporting = CommonEvidence(state.arc, dimension)
    baseline = common_quote_95(reporting, continuous_floor=True, bits=bits, cells=cells)
    if not fixed_arc or e != 0 or dimension <= 2:
        return baseline
    (_, k_hi), (ell_lo, ell_hi) = state.arc.extrema(bits=bits)
    if ell_lo <= k_hi:
        return baseline
    cap_three = max(k_hi + CHI2_UPPER_95,
                    k_hi*(1+Fraction(361, 39)) +
                    ORTHOGONAL_THREE_UPPER_95*k_hi**2/(ell_lo-k_hi))
    old = min(ell_hi, baseline.cutoff_upper)
    if cap_three >= old:
        return baseline
    weight = min(Fraction(1), dimension-2)
    cutoff = old-weight*(old-cap_three)
    return CommonQuote(cutoff, state.arc.intervals(cutoff, bits=bits),
                       baseline.minimizers, "orthogonal physical arc bound")
