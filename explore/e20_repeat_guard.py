"""Conditional protection when a pair of scalar pushes nearly repeats.

The declared bands use signed two-channel differences. Inside a supported
pair's inner band, the readout covers conditional on its entire contrast at
each shared error radius. An optional error allocation protects the union
of the monitored bands. The continuous padding variant measures each
difference on both instrument scales and adds a finite weak-signal allowance.
"""
from dataclasses import replace
from itertools import combinations
import math

import numpy as np

from explore.e20_heterogeneous_cost import _fraction, scalar_cost_profile
from explore.e20_transverse_rise import three_scalar_rise_set, transverse_rise_set


def _pair_coordinates(x, y, cx, cy, sign):
    """Independent Gaussian coordinates, orthogonal projections on a shared sphere."""
    difference = x-sign*y
    contrast_cov = cx+cy
    ff, fa, _, aa = contrast_cov.flat
    inverse = np.array([[aa, -fa], [-fa, ff]])/(ff*aa-fa*fa)
    adjustment = cx @ inverse
    mean = x-adjustment @ difference
    mean_cov = cx-adjustment @ cx
    ratio = cy[1, 1]/cx[1, 1]
    proportional = all(b == ratio*a for a, b in zip(cx.flat, cy.flat))
    return mean, mean_cov, _energy(difference, contrast_cov), proportional


def _energy(row, covariance):
    f, a = row
    ff, fa, _, aa = covariance.flat
    return (aa*f*f-2*fa*f*a+ff*a*a)/(ff*aa-fa*fa)


def _instrument_gate(x, y, cx, cy, sign):
    difference = x-sign*y
    return max(_energy(difference, cx), _energy(difference, cy))/2


def _centroid_allowance(mean, covariance, distance_squared, alpha):
    # Conditional on all contrasts, the remaining whitened centroid noise
    # has uniform direction in its plane. Against any displacement on the
    # true line, the chance of acute angle > (1-alpha)pi/2 is at most alpha.
    f, a = mean
    least = 0 if f*a >= 0 else min(f*f/covariance[0, 0], a*a/covariance[1, 1])
    share = math.cos(alpha*math.pi/2)**2
    return max(0., share*float(_energy(mean, covariance))-float(least)) + float(distance_squared)


def _band_limits(inner, outer):
    if not (0 <= inner < outer and math.isfinite(outer)):
        raise ValueError("require finite radii with 0 <= inner_radius < outer_radius")
    return _fraction(inner)**2, _fraction(outer)**2


def _taper(base, capped, distance_squared, inner_squared, outer_squared):
    if distance_squared <= inner_squared:
        return capped
    # Interpolate in squared distance. The dimensionless weight stays
    # representable even when the supplied positive radii are subnormal.
    weight = float((outer_squared-distance_squared)/(outer_squared-inner_squared))
    return base + weight*(capped-base)


def _weak_signal_allowance(rows, cov, guarded, full_rise, outer_squared, alpha):
    # At a padding face any cross-band hit needs a surviving row of
    # energy at most 2h². The centroid-disk cap for that pair is then
    # at most 2h² (1+1/beta), with beta >= alpha/20 for at most ten
    # signed pair/joint guards. For a joint hit both survivors are weak.
    second = sorted((_energy(row, c) for row, c in zip(rows, cov)), reverse=True)[1]
    if second >= 8*outer_squared:
        return guarded
    bound = 2*outer_squared*(1+20/_fraction(alpha))
    target = max(guarded, float(min(full_rise, bound)))
    return _taper(guarded, target, second, 2*outer_squared, 8*outer_squared)


def _with_allowance(base, allowance, full_rise, force, acceleration, covariances):
    if allowance == base.rise_allowance:
        return base
    if allowance >= full_rise:
        intervals = ((0., math.inf),)
    else:
        intervals = scalar_cost_profile(force, acceleration, covariances, rise=allowance).intervals
    return replace(base, intervals=intervals, rise_allowance=allowance)


def two_scalar_repeat_guard(force, acceleration, covariances, *, inner_radius,
                            outer_radius, all_shapes=False, continuous_padding=False, alpha=.05):
    """Two-row rule whose predeclared pair guard is preserved by an outside zero.

    Inside the core it permits the full physical ray after conditioning on
    its only contrast. The pair alone is monitored in the corresponding
    three-row rule. Both routines taper the rise by the same amount.
    continuous_padding=True also guards weak signals and checks the signed
    contrast against both instrument scales, as in the three-row search.
    """
    inner_squared, outer_squared = _band_limits(inner_radius, outer_radius)
    if np.shape(covariances) != (2, 2, 2):
        raise ValueError("supply one 2x2 covariance per reading")
    base = transverse_rise_set(force, acceleration, covariances, alpha=alpha,
                               reading_dimensions=(1, 1), precision="conditional-rise")
    if base.intervals == ((0., math.inf),):
        return base
    rows = np.array([[_fraction(f), _fraction(a)] for f, a in zip(force, acceleration)])
    cov = np.array([[_fraction(v) for v in np.ravel(c)] for c in covariances]).reshape(2, 2, 2)
    profile = scalar_cost_profile(force, acceleration, covariances)
    full_rise = profile.physical_maximum-profile.physical_minimum
    allowance = base.rise_allowance
    for sign in (1, -1):
        _, _, distance_squared, proportional = _pair_coordinates(*rows, *cov, sign)
        gate = _instrument_gate(*rows, *cov, sign) if continuous_padding else distance_squared
        if gate < outer_squared and (proportional or all_shapes):
            candidate = _taper(base.rise_allowance, full_rise, gate, inner_squared, outer_squared)
            allowance = max(allowance, candidate)
    if continuous_padding:
        allowance = _weak_signal_allowance(rows, cov, allowance, full_rise, outer_squared, alpha)
    return _with_allowance(base, allowance, full_rise, force, acceleration, covariances)


def three_scalar_repeat_guard(force, acceleration, covariances, *, inner_radius,
                             outer_radius, pair=None, joint=False, all_shapes=False,
                             protect_union=False, prune_zeros=False, continuous_padding=False,
                             alpha=.05, tau=.5):
    """Enlarge the E20 three-row rule to guard close signed, proportional pairs.

    Specify the two radii before the experiment. pair=None considers all
    three pairs. A fixed tuple (i, j) considers that pair alone. Either
    relative sign is covered, so reversing a physical reading preserves
    the result. joint=True additionally protects each signed full two-contrast
    stratum when the shapes are proportional. Distance uses common physical units.
    With all_shapes=False nonproportional pairs receive only the base marginal
    guarantee. all_shapes=True uses the outside row for every pair, even at
    proportionality, and the whole ray in any enabled joint core. Its validity
    and the continuity of the mathematical cut apply across proportionality.
    Components of a sublevel can meet at a tangency. protect_union=True
    divides the conditional error share by the number of named signed guards
    and protects the union of supported inner bands. With all_shapes=False,
    bands for nonproportional pairs and nonproportional joint clusters are
    excluded from that event. The base always uses the full alpha.
    For the all-pairs search, prune_zeros=True removes exactly zero observed
    rows before comparing the survivors. This gives exact padding identity.
    At positive radius it changes a probability-zero set, so retains the
    guarantees on positive-probability bands and almost every fixed contrast.
    The limit as an observed row fades can still differ from exact padding.

    For the all-pairs search, continuous_padding=True requires each signed
    difference to be small on each instrument scale. The joint gate also
    tests all three signed pair differences. A second conditional confidence
    bound uses the GLS centroid's shifted uniform disk. Each pair divides
    its share equally between that bound and its other test. Both readouts
    allow at least 2h²(1+20/alpha) units of rise, clipped to the full range,
    when the second-largest whitened row length is at most sqrt(2)*h,
    h=outer_radius. This finite addition tapers away by twice that length.
    The clipped cut converges to the two-row cut as a row fades with fixed
    declarations. A growing strong push can still narrow the interval when
    the other row is weak and nonzero.
    """
    inner_squared, outer_squared = _band_limits(inner_radius, outer_radius)
    if (prune_zeros or continuous_padding) and pair is not None:
        raise ValueError("padding options apply to the search over all pairs")
    if pair is None:
        pairs = tuple(combinations(range(3), 2))
    else:
        pair = tuple(pair)
        if not all(isinstance(i, (int, np.integer)) and not isinstance(i, (bool, np.bool_))
                   for i in pair):
            raise ValueError("pair must contain integer row indices")
        pair = tuple(sorted(pair))
        if pair not in ((0, 1), (0, 2), (1, 2)):
            raise ValueError("pair must identify two different rows from 0, 1, 2")
        pairs = (pair,)
    # A fixed upper bound on the number of supported bands, declared before
    # observing data. P(failure | any core) <= (alpha/J) sum P(core_i)/P(any).
    names = 2*len(pairs) + (4 if joint else 0)
    guard_alpha = alpha/names if protect_union else alpha
    pair_alpha = guard_alpha/2 if continuous_padding else guard_alpha
    base = three_scalar_rise_set(force, acceleration, covariances, alpha=alpha, tau=tau)
    occupied = tuple(i for i in range(3) if force[i] != 0 or acceleration[i] != 0)
    if len(occupied) <= 1:
        return base
    if len(occupied) == 2 and (continuous_padding or prune_zeros or (pair == occupied and not joint)):
        # For the named surviving pair both conditional constructions agree
        # with its native two-row rule even at exact padding. In pruning
        # mode these are the remaining active pairs by definition.
        i, j = occupied
        return two_scalar_repeat_guard([force[i], force[j]], [acceleration[i], acceleration[j]],
                                       [covariances[i], covariances[j]], inner_radius=inner_radius,
                                       outer_radius=outer_radius, all_shapes=all_shapes,
                                       continuous_padding=continuous_padding, alpha=alpha)
    if base.intervals == ((0., math.inf),):
        return base
    rows = np.asarray([[_fraction(f), _fraction(a)] for f, a in zip(force, acceleration)])
    cov = np.array([[_fraction(entry) for entry in np.ravel(c)] for c in covariances])
    cov = cov.reshape(3, 2, 2)
    profile = scalar_cost_profile(force, acceleration, covariances)
    full_rise = profile.physical_maximum - profile.physical_minimum
    allowance = base.rise_allowance

    def tapered(lifted, distance_squared):
        return _taper(base.rise_allowance, min(full_rise, lifted), distance_squared,
                      inner_squared, outer_squared)

    for i, j in pairs:
        k = 3-i-j
        cluster = None
        for sign in (1, -1):
            mean, mean_covariance, distance_squared, proportional = _pair_coordinates(
                rows[i], rows[j], cov[i], cov[j], sign)
            gate = (_instrument_gate(rows[i], rows[j], cov[i], cov[j], sign)
                    if continuous_padding else distance_squared)
            if gate >= outer_squared or not (proportional or all_shapes):
                continue
            if (all_shapes or continuous_padding) and cluster is None:
                cluster = scalar_cost_profile(rows[[i,j], 0], rows[[i,j], 1], cov[[i,j]])
            if all_shapes:
                # Conditional on this contrast and its own error magnitude,
                # the outside row has uniform error direction in its plane.
                pair_range = cluster.physical_maximum - cluster.physical_minimum
                lifted = pair_range + _centroid_allowance(rows[k], cov[k], 0, pair_alpha)
            elif pair_alpha == 0:
                lifted = full_rise  # positive requested subnormal share underflowed
            else:
                reduced = transverse_rise_set([mean[0], rows[k, 0]], [mean[1], rows[k, 1]],
                                              [mean_covariance, cov[k]], alpha=pair_alpha,
                                              reading_dimensions=(1, 1), precision="conditional-rise")
                # K = K_reduced + K_contrast. The range of the latter is at
                # most its energy. A full reduced ray gives the full cut.
                if reduced.intervals == ((0., math.inf),):
                    lifted = full_rise
                else:
                    lifted = reduced.rise_allowance + float(distance_squared)
            if continuous_padding and pair_alpha:
                # Conditional on the observed contrast and radius, the GLS
                # centroid is a fixed translate of the 2D projection of a
                # 4D error sphere: uniform on a disk of remaining radius rho.
                # P(E_mean < beta*rho²) <= beta by area, regardless of the
                # true centroid. The outside true residual costs <= rho².
                # The original pair costs <= its physical maximum, hence the
                # following full-curve rise cap fails with probability <= beta.
                centroid_energy = float(_energy(mean, mean_covariance))
                disk_rise = max(0., cluster.physical_maximum-profile.physical_minimum
                                + centroid_energy/pair_alpha)
                lifted = min(lifted, disk_rise)
            allowance = max(allowance, tapered(lifted, gate))

    if joint:
        for sign_second in (1, -1):
            first = _pair_coordinates(rows[0], rows[1], cov[0], cov[1], sign_second)
            if first[2] >= outer_squared or not (first[3] or all_shapes):
                continue
            for sign_third in (1, -1):
                mean, covariance, last_squared, proportional = _pair_coordinates(
                    first[0], rows[2], first[1], cov[2], sign_third)
                distance_squared = first[2]+last_squared
                gate = distance_squared
                if continuous_padding:
                    # All these signed differences are functions of the two
                    # contrasts already conditioned on, and are permutation invariant.
                    signs = (1, sign_second, sign_third)
                    for i, j in combinations(range(3), 2):
                        gate = max(gate, _instrument_gate(rows[i], rows[j], cov[i], cov[j], signs[i]*signs[j]))
                if gate < outer_squared and (proportional or all_shapes):
                    lifted = (full_rise if all_shapes else
                              _centroid_allowance(mean, covariance, distance_squared, guard_alpha))
                    allowance = max(allowance, tapered(lifted, gate))

    if continuous_padding:
        allowance = _weak_signal_allowance(rows, cov, allowance, full_rise, outer_squared, alpha)
    return _with_allowance(base, allowance, full_rise, force, acceleration, covariances)
