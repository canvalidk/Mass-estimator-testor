"""A covered scalar physical-cost bound from near-repetition of complete readings.

Use a common physical coordinate system for all rows. Each row's sign may
change independently. For a fixed sign pattern fit a single signed two-channel
vector by GLS, and minimize its squared residual T over the patterns. This
measures repetition of the entire observation, including its magnitude.

On a whitened joint error sphere, projection orthogonal to the two-dimensional
signed-repeat subspace gives a uniform ball in 2(n-1) dimensions. A shift by
the projected true pushes cannot make a radius-delta ball occupy more than
(delta/R)**(2(n-1)) of its volume. K(true)<=R², and there are 2**(n-1)
distinct sign patterns. Proportional covariance shapes admit the sharper
matched T/K calculation in e20_repeat_tail. These are unconditional bounds
on a shell: they do not promise coverage conditional on selecting repeats.

The readout defines a new two-/three-reading family. The three-row face
construction recovers this family's two-row rule at padding. The standalone
tube cap by itself lacks this property. The automatic matched/universal
calibration can change discontinuously when proportional instrument shapes
become unequal. Use calibration="universal" for the same calibration across
all shapes. Curve algebra uses the rational inputs; quantiles are numerical.
"""

from dataclasses import dataclass
from fractions import Fraction
import math

from scipy.special import ndtri_exp

from explore.e20_fractional_rise import fractional_log_odds
from explore.e20_grouping_radial import count_free_multiplier
from explore.e20_grouping_rise import GroupedScalarRise, _chart, _chart_minimum, _physical_sublevel
from explore.e20_heterogeneous_cost import _fraction
from explore.e20_heterogeneous_radius import _odds_from_log
from explore.e20_repeat_tail import matched_repeat_fraction


@dataclass(frozen=True)
class _Row:
    precision: tuple
    weighted: tuple
    energy: Fraction
    shape: tuple
    state: GroupedScalarRise


def _rows(force, acceleration, covariances):
    declared = []
    for force_i, accel_i, covariance in zip(force, acceleration, covariances, strict=True):
        f, a = _fraction(force_i), _fraction(accel_i)
        (ff, fa), (af, aa) = (tuple(map(_fraction, row)) for row in covariance)
        cov = ((ff, fa), (af, aa))
        state = GroupedScalarRise.reading(f, a, cov)
        determinant = ff*aa-fa*fa
        p, q, r = aa/determinant, -fa/determinant, ff/determinant
        u, v = p*f+q*a, q*f+r*a
        declared.append(_Row((p, q, r), (u, v), u*f+v*a, (ff/aa, fa/aa), state))
    if len(declared) < 2:
        raise ValueError("the contrast requires at least two complete scalar readings")
    return tuple(declared)


def _dispersion(rows):
    # For each sign vector the fitted part of the energy is h' P^-1 h,
    # where h=sum sign_i Σ_i^-1 x_i and P=sum Σ_i^-1. A maximizing sign
    # pattern is given by the signs of a linear functional on the weighted
    # readings. In two dimensions enumerate the open angular sectors beside
    # the perpendicular to each nonzero weighted row. Global sign is immaterial.
    p, q, r = (sum(column) for column in zip(*(row.precision for row in rows)))
    det = p*r-q*q
    energy = sum(row.energy for row in rows)
    largest = Fraction(0)
    for row in rows:
        u, v = row.weighted
        if not u and not v:
            continue
        h = k = 0
        for item in rows:
            x, y = item.weighted
            cross = u*y-v*x
            side = cross if cross else u*x+v*y
            sign = 1 if side >= 0 else -1
            h += sign*x
            k += sign*y
        largest = max(largest, (r*h*h-2*q*h*k+p*k*k)/det)
    return energy-largest


@dataclass(frozen=True)
class RepeatTube:
    dispersion: Fraction
    fraction: float
    absolute_cap: Fraction | float
    calibration: str


def _tube(rows, alpha, calibration):
    if calibration not in ("auto", "universal"):
        raise ValueError("calibration must be auto or universal")
    n = len(rows)
    share = math.ldexp(alpha, 1-n)
    matched = calibration == "auto" and all(row.shape == rows[0].shape for row in rows)
    if matched:
        fraction = matched_repeat_fraction(n, share) if share else 0.
    elif alpha:
        # (alpha/2**(n-1))**(1/(n-1)) without underflowing the share.
        fraction = .5*math.exp(math.log(alpha)/(n-1))
    else:
        fraction = 0.
    cost = _dispersion(rows)
    cap = cost/Fraction(fraction) if fraction else (math.inf if cost else Fraction(0))
    return RepeatTube(cost, fraction, cap, "matched" if matched else "universal")


def signed_repeat_tube(force, acceleration, covariances, *, alpha=.05, calibration="auto"):
    """Bound the absolute cost from signed GLS dispersion on a fixed list of rows."""
    if not 0 < alpha < 1:
        raise ValueError("alpha must lie in (0,1)")
    return _tube(_rows(force, acceleration, covariances), alpha, calibration)


def _floor_and_charts(state, alpha):
    r = 1-state.prob_zero-state.prob_one
    if not r:
        return math.inf, ()
    charts = [(_chart(state.curve, 1, reciprocal), reciprocal) for reciprocal in (False, True)]
    gaussian = Fraction(float(ndtri_exp(math.log(alpha)-math.log(2)))**2)/r
    best = min(_chart_minimum(chart, gaussian/2**48) for chart, _ in charts)
    return best+gaussian, charts


def _interior(rows, share, calibration, scatter_share, curve):
    tube = _tube(rows, share*(1-scatter_share), calibration)
    radial_alpha = share*scatter_share
    if not radial_alpha or not tube.absolute_cap:
        return tube.absolute_cap, tube
    if tube.calibration == "matched":
        multiplier = _odds_from_log(fractional_log_odds(len(rows), radial_alpha))
    else:
        multiplier = count_free_multiplier(radial_alpha)
    factor = 1+Fraction(multiplier) if math.isfinite(multiplier) else None
    # A rational evaluation gives an upper bound on the true scatter. Resolve
    # the absolute radial cap to 2^-48 cost units for finite computed factors.
    tolerance = Fraction(1, 2**48)/factor if factor else None
    scatter = min(_chart_minimum(_chart(curve, sign, reciprocal), tolerance)
                  for sign in (1, -1) for reciprocal in (False, True))
    radial = factor*scatter if factor else (math.inf if scatter else Fraction(0))
    return min(tube.absolute_cap, radial), tube


def _pair_cut(rows, alpha, calibration, scatter_share):
    state = rows[0].state+rows[1].state
    floor, charts = _floor_and_charts(state, alpha)
    interior, tube = _interior(rows, alpha, calibration, scatter_share, state.curve)
    level = min(sum(row.energy for row in rows), max(floor, interior))
    return level, tube, charts


@dataclass(frozen=True)
class RepeatRiseSet:
    intervals: tuple
    absolute_cutoff: Fraction
    tube: RepeatTube


def repeat_contrast_set(force, acceleration, covariances, *, alpha=.05, tau=.5,
                        calibration="auto", scatter_share=.5):
    """Invert a covered cutoff for a declared pair or triple, including zero rows.

    A predeclared fraction of the interior allocation goes to projective
    scatter. Setting scatter_share=0 gives the tube alone. A positive share
    also uses agreement of the mass ratio across different push magnitudes.
    """
    if not 0 < alpha < 1 or not 0 < tau < 1:
        raise ValueError("alpha and tau must lie in (0,1)")
    if not 0 <= scatter_share < 1:
        raise ValueError("scatter_share must lie in [0,1)")
    rows = _rows(force, acceleration, covariances)
    energy = sum(row.energy for row in rows)
    if len(rows) == 2:
        level, tube, charts = _pair_cut(rows, alpha, calibration, scatter_share)
    elif len(rows) == 3:
        remaining = (1-tau)*alpha
        state = sum((row.state for row in rows), GroupedScalarRise.empty())
        interior, tube = _interior(rows, remaining, calibration, scatter_share, state.curve)
        floor, charts = _floor_and_charts(state, alpha)
        # At full alpha each pair cap can fail together with its omitted
        # row falling in a radius-bR disk with probability <=alpha*tau/3.
        # Conditional on the omitted noise the pair remains spherical.
        # b² below solves 2b²-b⁴=tau/3 for the translated marginal disk.
        disk_share = tau/3
        b_squared = Fraction(disk_share/(1+math.sqrt(1-disk_share)))
        faces = []
        safeguard = Fraction(0)
        for i, row in enumerate(rows):
            pair = rows[:i]+rows[i+1:]
            pair_cut, _, _ = _pair_cut(pair, alpha, calibration, scatter_share)
            gate = row.energy/b_squared if b_squared else (math.inf if row.energy else Fraction(0))
            faces.append(max(pair_cut+row.energy, gate))
            safeguard = max(safeguard, row.state.prob_zero*pair_cut)
        inner = min(*faces, max(interior, safeguard))
        level = min(energy, max(inner, floor))
    else:
        raise ValueError("the padding-consistent readout supports two or three scalar rows")
    intervals = ((0., math.inf),) if level == energy else _physical_sublevel(charts, level)
    return RepeatRiseSet(intervals, level, tube)
