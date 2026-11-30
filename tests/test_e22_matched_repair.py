import math

import numpy as np
import pytest
from scipy.stats import chi2, f as fisher_f

from explore.e21_positive_sublevel import Reading, e21_probe, isotropic, scalar
from explore.e22_matched_repair import covered_cutoff, matched_mass_set


def test_observed_calibration_cliff_in_original():
    def run(b):
        return e21_probe([scalar(3, 3, 1, 1), scalar(b, b, 1, 1)])

    assert run(.58622)["is_full_ray"]
    assert run(.58624)["intervals"][0] == pytest.approx((.325661938, 3.070668945))
    for b in (.58622, .58624):
        assert matched_mass_set([(3, 3), (b, b)]).intervals == ((0, math.inf),)


def test_exact_rank_one_count_boundary_and_continuous_repair():
    x = 3.0
    y = math.sqrt(-math.log1p(-math.exp(-x*x)))
    gap = x*x + y*y
    assert -math.expm1(-x*x) - math.expm1(-y*y) == pytest.approx(1)
    # On the positive side the ideal original rank-one rise is the Gaussian floor.
    assert 0 < chi2.ppf(.95, 1) < gap
    for delta in (-.001, 0, .001):
        assert matched_mass_set([(x, x), (y+delta, y+delta)]).intervals == ((0, math.inf),)


def test_two_continuous_repairs_disagree_at_mass_point_six():
    rows = [(10, 10), (.8, .8)]
    linear = matched_mass_set(rows)
    quadratic = matched_mass_set(rows, fade_power=2)
    candidate_cost = (100 + .8**2) * .4**2 / (1+.6**2)
    assert linear.cutoff < candidate_cost < quadratic.cutoff
    assert linear.intervals[0][0] > .6 > quadratic.intervals[0][0]
    assert quadratic.point == linear.point == 1


def test_reciprocal_symmetric_opposed_vectors_have_no_compatible_equivariant_point():
    row = isotropic([10, 0, 0], [-10, 0, 0], 1, 1)
    for vector in (row, row.swapped()):
        result = e21_probe([vector]*12)
        assert result["point"] == 0 and not result["point_is_convention"]
        assert len(result["intervals"]) == 2
        assert result["intervals"][0][1] < 1 < result["intervals"][1][0]
    # The repaired matched return preserves all minimizers and flags the scalar.
    result = matched_mass_set([(10., -10.)]*36)
    assert result.point_is_convention
    assert result.minimizers == ((0., 0.), (math.inf, math.inf))


@pytest.mark.parametrize("rows", [
    [(1.5, -.2), (-.1, 2), (2, .5)], [(10, -3)]*15,
    [(0, 0)], [(2, 0), (0, 2)], [(10, 10)]*4, [(6, 2), (12, 4)],
])
def test_inversion_and_zero_padding(rows):
    result = matched_mass_set(rows)
    assert matched_mass_set(rows + [(0, 0)]) == result
    angles = np.linspace(0, np.pi/2, 403)
    masses = np.tan(angles)
    masses[-1] = math.inf
    for phi, mass in zip(angles, masses):
        cost = sum((f*np.cos(phi)-a*np.sin(phi))**2 for f, a in rows)
        if abs(result.cutoff - cost) > 1e-9:
            assert any(lo <= mass <= hi for lo, hi in result.intervals) == (cost < result.cutoff)


def test_clipped_cutoff_monotone_in_count():
    counts = np.linspace(1.001, 25, 100)
    cuts = [covered_cutoff(2.1, 507.3, c) for c in counts]
    assert all(a >= b for a, b in zip(cuts, cuts[1:]))
    # At integer dimension the explicit cap dominates the ideal calibrated
    # transition: at the proposed bounding coefficient the Wishart tail <= alpha.
    from scipy.integrate import quad
    for df in (1, 2, 5, 17):
        u = .05**(2 / df)
        g = 2*math.sqrt(1-u)*(1+math.sqrt(1-u))/u
        student = fisher_f.ppf(.95, 1, df) / df
        def tail(theta):
            v = math.sin(theta)**2
            inv = 2*v / (student + math.sqrt(student**2 + 4*g*g*v))
            return (4*inv*(1+inv)/(1+2*inv)**2)**(df/2)
        assert 2*quad(tail, 0, math.pi/2)[0]/math.pi < .05


def test_fixed_design_strong_signal_local_width():
    q = np.array([1., 2., -1., 1.])
    q /= np.linalg.norm(q)
    residual = np.array([1.2, -.4, 2.1, -.7])
    z = q @ residual
    scatter = residual @ residual - z*z
    half = max(math.sqrt(chi2.ppf(.95, 1)), math.sqrt(fisher_f.ppf(.95, 1, 3)*scatter/3))
    phi = .7
    strength = 1e5
    force = strength*q*np.sin(phi) + residual*np.cos(phi)
    accel = strength*q*np.cos(phi) - residual*np.sin(phi)
    rows = list(zip(force, accel))
    edges = matched_mass_set(rows).intervals[0]
    assert strength*(np.arctan(edges)-phi) == pytest.approx((z-half,z+half),abs=.0001)
    arc_end = matched_mass_set(list(zip(residual, strength*q))).intervals[0]
    assert arc_end[0] == 0
    assert strength*math.atan(arc_end[1]) < abs(z) + half + 1


@pytest.mark.parametrize("phi", [0., .63, math.pi/2])
def test_original_strong_signal_on_three_distinct_covariances(phi):
    blocks = [np.array([[1., .35], [.35, 2.]]), np.diag([2., .7]),
              np.array([[1.4, -.25], [-.25, .8]])]
    amplitudes = (1., -1.25, 2.)
    errors = ((.1, -.6), (1.6, 1.4), (-.5, 1.3))
    scale = 200_000
    line = np.array([math.sin(phi), math.cos(phi)])
    inward = -1 if phi == math.pi/2 else 1
    derivative = inward * np.array([math.cos(phi), -math.sin(phi)])
    readings, residual, tangent = [], [], []
    for cov, q, noise in zip(blocks, amplitudes, errors):
        chol = np.linalg.cholesky(cov)
        frame = np.linalg.solve(chol, line)
        normal = np.eye(2) - np.outer(frame, frame)/(frame @ frame)
        residual.extend(normal @ noise)
        tangent.extend(q * normal @ np.linalg.solve(chol, derivative))
        force, acceleration = scale*q*line + chol @ noise
        readings.append(Reading([force], [acceleration], cov.tolist()))
    speed = np.linalg.norm(tangent)
    z = np.dot(tangent, residual)/speed
    b = np.dot(residual, residual) - z*z
    boundary = phi == 0 or phi == math.pi/2
    offset = min(z, 0)**2 if boundary else 0.
    half = math.sqrt(offset + max(chi2.ppf(.95, 1), fisher_f.ppf(.95, 1, 2)*(b+offset)/2))
    expected = (max(0., z-half) if boundary else z-half, z+half)
    result = e21_probe(readings)
    assert result["k_min"] == pytest.approx(b+offset, abs=.0001)
    assert len(result["intervals"]) == 1
    edges = np.sort(inward*scale*speed*(np.arctan(result["intervals"][0])-phi))
    assert edges == pytest.approx(expected, abs=.001)
