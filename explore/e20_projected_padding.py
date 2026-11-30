"""Cost-ordered confidence set with candidate-selected fitted coordinates.

A row is active when its absolute standardized projection along the trial
mass reaches a declared positive threshold. At a threshold tie either
selection can keep the mass. On a shared error sphere the projected rows
are fixed under residual-direction redraw. The selected angular test thus
retains its full conditional error share. The normal floor uses total
positive-arc rise. Both tests are enlarged to a closed sublevel of total
physical cost.

The mass ray is covered by two compact rational charts. Sturm signs locate
the extrema on each admissible angular branch, including isolated ties.
The absolute cutoff encloses the real-arithmetic one for the numerical
quantiles used here, with excess at most 2^-60 times min(1, floor).
Runtime depends on the number of subsets meeting the projection gates.
"""
from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache
import math

from explore.e20_grouping_cost import outward_mass_intervals
from explore.e20_heterogeneous_cost import (
    _add, _fraction, _interior_roots, _merge, _multiply, _primitive, _sign,
    _sturm, _sublevel, _trim, _value,
)
from explore.e20_ordered_angle import OrderedAngularComparison


@dataclass(frozen=True)
class ProjectedPaddingSet:
    intervals: tuple
    cutoff: Fraction


_UNIT = (Fraction(0), Fraction(1))
_DEN = [1, 0, 1]
_DEN2 = [1, 0, 2, 0, 1]


def _quadratic_range(poly):
    points = list(_UNIT)
    if len(poly) == 3 and poly[2]:
        vertex = -Fraction(poly[1], 2*poly[2])
        if 0 < vertex < 1:
            points.append(vertex)
    values = [_value(poly, x) for x in points]
    return min(values), max(values)


def _intersect(a, b):
    return _merge((max(l, u), min(r, v)) for l, r in a for u, v in b
                  if max(l, u) <= min(r, v))


def _gate_patterns(rows, threshold2):
    patterns = [((), (), [_UNIT])]
    for i, (f, a) in enumerate(rows):
        # Nonpositive polynomial constraints; omit those true on the chart.
        gate = _trim([a*a-threshold2, 2*f*a, f*f-threshold2])
        neg = [-v for v in gate]
        low, high = _quadratic_range(gate)
        choices = []
        if low <= 0:
            choices.append(((), gate if high > 0 else []))
        if high >= 0:
            choices.append(((i,), neg if low < 0 else []))
        next_patterns = []
        for indices, constraint in choices:
            possible = _sublevel(constraint, outward=True) if constraint else [_UNIT]
            for chosen, tests, region in patterns:
                overlap = _intersect(region, possible)
                if overlap:
                    conditions = tests + (tuple(constraint),) if constraint else tests
                    next_patterns.append((chosen+indices, conditions, overlap))
        patterns = next_patterns
    return patterns


def _angular_branches(comparison, reverse):
    ff, fa, aa = comparison.ff, comparison.fa, comparison.aa
    if reverse:
        ff, aa = aa, ff
    if comparison.dimension < 2:
        return [()]
    det = ff*aa-fa*fa
    if not det:
        # All selected pairs lie on one line. Each selected projection
        # is nonzero, so only perfect residual fit passes the raw angular test.
        return [([ff, -2*fa, aa],)]
    h_minus_k = _trim([aa-ff, 4*fa, ff-aa])
    cross = [fa, ff-aa, -fa]
    cross2 = _multiply(cross, cross)

    def upper(odds):
        return [] if odds == math.inf else _add(cross2, _DEN2, -odds*det)

    good = ([-v for v in h_minus_k], upper(comparison.upper))
    if comparison.lower_bad == math.inf:
        return [good]
    bad = (h_minus_k, [-v for v in upper(comparison.lower_bad)], upper(comparison.upper_bad))
    return [good, bad]


def _variations(seq, x):
    signs = [v for piece in seq if (v := _sign(piece, x))]
    return sum(i != j for i, j in zip(signs, signs[1:]))


def _extrema(chart_cost, derivative, inequalities, tolerance, energy):
    """Upper enclosures of values at every feasible stationary point and boundary."""
    constraints = []
    for poly in inequalities:
        p = _primitive(_trim(list(poly)))
        if len(p) <= 1:
            if p and p[0] > 0:
                return []
        else:
            constraints.append(p)
    def cost(x):
        return _value(chart_cost, x)/(1+x*x)

    result = [cost(x) for x in _UNIT if all(_value(p, x) <= 0 for p in constraints)]
    polys = {}
    for p in [*constraints, _primitive(derivative)]:
        if len(p) > 1:
            key = tuple(p) if p[-1] > 0 else tuple(-v for v in p)
            polys[key] = None
    product = [1]
    for p in polys:
        product = _multiply(product, list(p))
    if len(product) == 1:
        return result

    sequences = [_sturm(p) for p in constraints]
    # |dK/dx| <= E on both angular charts. Sampling a bracket midpoint
    # therefore gives an absolute cost enclosure at the actual algebraic root.
    roots = _interior_roots(product, lambda lo, hi: energy*(hi-lo) <= tolerance)
    for lo, hi in roots:
        if lo == hi:
            if all(_value(p, lo) <= 0 for p in constraints):
                result.append(cost(lo))
            continue
        # A constraint vanishing at this root is satisfied even at a
        # tangency. Endpoints are not roots of the product on this branch.
        feasible = all(_sign(p, lo) < 0 or _variations(seq, lo) != _variations(seq, hi)
                       for p, seq in zip(constraints, sequences))
        if feasible:
            mid = (lo+hi)/2
            result.append(cost(mid) + energy*(hi-lo)/2)
    return result


def projected_padding_set(rows, *, threshold=1, alpha=.05, lower_tail_share=.5):
    """Return outward mass intervals and an upper enclosure of their clipped cost cut."""
    threshold = _fraction(threshold)
    if threshold <= 0:
        raise ValueError("the fitted-coordinate threshold must be positive")
    values = []
    for force, acceleration in rows:
        f, a = _fraction(force), _fraction(acceleration)
        if f or a:
            values.append((f, a))
    full = OrderedAngularComparison.from_rows(values, alpha=alpha, lower_tail_share=lower_tail_share)
    ff, fa, aa = full.ff, full.fa, full.aa
    energy = ff+aa
    tolerance = min(full.floor, 1)/2**60
    @lru_cache(maxsize=None)
    def subset(indices):
        return OrderedAngularComparison.from_rows([values[i] for i in indices], alpha=alpha,
                                                  lower_tail_share=lower_tail_share)

    min_upper, max_upper, angular = None, 0, 0
    charts = []
    for reverse in (False, True):
        first, last = (aa, ff) if reverse else (ff, aa)
        cost = [first, -2*fa, last]
        derivative = _trim([-fa, last-first, fa])
        # A midpoint near the minimizing root is itself a feasible mass,
        # giving an upper bound on the minimum without cancellation.
        roots = _interior_roots(derivative, lambda l, r: energy*(r-l) <= tolerance)
        bounds = [(x, x) for x in _UNIT] + roots
        at_critical = [(_value(cost, (l+r)/2)/(1+((l+r)/2)**2), energy*(r-l)/2)
                       for l, r in bounds]
        chart_min = min(v for v, _ in at_critical)
        min_upper = chart_min if min_upper is None else min(min_upper, chart_min)
        max_upper = max(max_upper, *(v+err for v, err in at_critical))
        chart_rows = tuple((a, f) for f, a in values) if reverse else values
        for indices, gates, _ in _gate_patterns(chart_rows, threshold**2):
            for angular_conditions in _angular_branches(subset(indices), reverse):
                extrema = _extrema(cost, derivative, (*gates, *angular_conditions), tolerance, energy)
                if extrema:
                    angular = max(angular, max(extrema))
        charts.append((cost, reverse))
    cutoff = min(max_upper, max(min_upper+full.floor, angular))
    return ProjectedPaddingSet(_physical_intervals(charts, cutoff, max_upper), cutoff)


def _physical_intervals(charts, cutoff, max_upper):
    if cutoff == max_upper:
        return ((0., math.inf),)
    pieces = []
    for cost, reverse in charts:
        for lo, hi in _sublevel(_add(cost, _DEN, -cutoff), outward=True):
            if reverse:
                lo, hi = (1/hi if hi else math.inf), (1/lo if lo else math.inf)
            pieces.append((lo, hi))
    return outward_mass_intervals(pieces)

@dataclass(frozen=True)
class RawEnergyPaddingSet:
    intervals: tuple
    cutoff: Fraction
    retained_fraction: Fraction
    active_count: int


def _sqrt_upper(x):
    """Dyadic upper bound for sqrt(x) on [0,1], within 2^-80."""
    scale = 2**80
    sq = x*scale**2
    lower = math.isqrt(sq.numerator//sq.denominator)
    return Fraction(lower + (lower*lower != sq), scale)


def _coordinate_band_bound(x, dimension):
    """Upper bound on P(W_i² <= x) for a uniform unit vector in dimension d."""
    if x <= 0:
        return Fraction(0)
    if x >= 1:
        return Fraction(1)
    # In d>=3 the signed-coordinate density has its maximum at 0.
    # Cauchy-Schwarz on the gamma integral gives
    # 2*f(0) <= sqrt(2*(d-1)/pi) <= sqrt(d-1).
    # For d=2, (2/pi)asin(s) <= s by convexity on [0,1].
    scaled = min(1, (dimension-1)*x)
    result = _sqrt_upper(_fraction(scaled))
    if dimension == 2 and x < Fraction(1, 2):
        # asin(s) <= s/sqrt(1-s²) and pi>3.
        result = min(result, Fraction(2, 3)*_sqrt_upper(x/(1-x)))
    return result


def _raw_selection_fraction(rows, gram, threshold2):
    """Certified lower bound on the probability of the active truncation sphere."""
    if gram.dimension < 2:
        return Fraction(1)
    ff, fa, aa = gram.ff, gram.fa, gram.aa
    trace = ff+aa
    det = ff*aa-fa*fa
    cost_lower = min(ff, aa) if fa <= 0 else det/trace
    lost = Fraction(0)
    for f, a in rows:
        # U_i(m)^2 has minimum at an endpoint when f and a have
        # the same sign. Opposed signs permit its zero on the physical arc.
        min_along = min(f*f, a*a) if f*a > 0 else 0
        gap = threshold2-min_along
        if gap <= 0:
            continue
        energy = f*f+a*a
        leverage = (aa*f*f-2*fa*f*a+ff*a*a)/det if det else energy/trace
        ratio = threshold2*leverage/energy
        if cost_lower:
            ratio = min(ratio, gap/cost_lower)
        lost += _coordinate_band_bound(ratio, gram.dimension)
        if lost >= 1:
            return Fraction(0)
    return 1-lost


def raw_energy_padding_set(rows, *, threshold=1, alpha=.05, lower_tail_share=.5):
    """Select whole observed pairs exceeding a predeclared raw norm threshold.

    Given fitted coordinates, omitted residuals, and selected residual length
    at truth, the selected residual direction is uniform on a truncated sphere.
    The reported retained_fraction lower-bounds its area fraction. Angular
    error size is alpha times that fraction. The normal floor keeps its full
    alpha; its validity is only used as a pointwise enlargement.
    """
    threshold = _fraction(threshold)
    if threshold <= 0:
        raise ValueError("the raw-energy threshold must be positive")
    threshold2 = threshold**2
    values, active = [], []
    omitted_energy = Fraction(0)
    for force, acceleration in rows:
        f, a = _fraction(force), _fraction(acceleration)
        if f or a:
            values.append((f, a))
        energy = f*f+a*a
        if energy >= threshold2:
            active.append((f, a))
        else:
            omitted_energy += energy
    full = OrderedAngularComparison.from_rows(values, alpha=alpha, lower_tail_share=lower_tail_share)
    selected = OrderedAngularComparison.from_rows(active, alpha=alpha, lower_tail_share=lower_tail_share)
    fraction = _raw_selection_fraction(active, selected, threshold2)
    rank_one = selected.ff*selected.aa == selected.fa**2
    size = _fraction(alpha)*fraction
    # Round the share down if the rational value is not a float. The F and
    # normal quantiles themselves use the same numerical library as T82(48).
    angular_size = float(size)
    if _fraction(angular_size) > size:
        angular_size = math.nextafter(angular_size, 0.)
    angular = None
    if selected.dimension >= 2 and angular_size and not rank_one:
        angular = OrderedAngularComparison.from_rows(active, alpha=angular_size,
                                                     lower_tail_share=lower_tail_share)

    tolerance = min(full.floor, 1)/2**60
    charts = []
    active_min, active_max, full_max, angular_max = None, 0, 0, 0
    for reverse in (False, True):
        def chart(gram):
            first, last = (gram.aa, gram.ff) if reverse else (gram.ff, gram.aa)
            return [first, -2*gram.fa, last], _trim([-gram.fa, last-first, gram.fa])
        cost, derivative = chart(full)
        total = full.ff+full.aa
        full_max = max(full_max, *_extrema(cost, derivative, (), tolerance, total))
        charts.append((cost, reverse))
        cost, derivative = chart(selected)
        trace = selected.ff+selected.aa
        active_max = max(active_max, *_extrema(cost, derivative, (), tolerance, trace))
        roots = _interior_roots(derivative, lambda l, r: trace*(r-l) <= tolerance)
        points = [*_UNIT, *((l+r)/2 for l, r in roots)]
        chart_min = min(_value(cost, x)/(1+x*x) for x in points)
        active_min = chart_min if active_min is None else min(active_min, chart_min)
        if angular is not None:
            for conditions in _angular_branches(angular, reverse):
                extrema = _extrema(cost, derivative, conditions, tolerance, trace)
                if extrema:
                    angular_max = max(angular_max, max(extrema))
    if selected.dimension < 2 or (angular is None and not rank_one):
        active_cap = active_max
    else:
        active_cap = min(active_max, max(active_min+full.floor, angular_max))
    # Every candidate accepted on the active data remains accepted in the
    # complete physical cost ordering. Each omitted residual costs at most
    # its total row energy, for every candidate.
    cutoff = min(full_max, active_cap+omitted_energy)
    intervals = _physical_intervals(charts, cutoff, full_max)
    return RawEnergyPaddingSet(intervals, cutoff, fraction, selected.dimension)
