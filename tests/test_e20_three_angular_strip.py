"""Three-row angular-strip calibration, compact mass inversion and unit changes."""
import math

import numpy as np
import pytest
from scipy.linalg import eigvalsh
from scipy.optimize import minimize_scalar

from explore.e20_heterogeneous_cost import scalar_cost_profile
from explore.e20_three_angular_strip import three_strip_cap, three_strip_shares


IDENTITY = np.eye(2)
COV = np.array([IDENTITY, IDENTITY, np.diag([2., 1.])])
FORCE = np.array([10.05, 10., 9.95])
ACCEL = FORCE[::-1]


def test_matched_pair_recovers_finite_mass_interval():
    v = three_strip_shares(COV, .0125)
    assert v == (0., 0., .0125)
    cap = three_strip_cap(FORCE, ACCEL, COV, v)
    # For this positive pair on the identity covariance the explained energy
    # is minimized at a physical endpoint (the off-diagonal Gram entry is positive).
    hmin = min(FORCE[:2] @ FORCE[:2], ACCEL[:2] @ ACCEL[:2])
    det = FORCE[0]*ACCEL[1] - FORCE[1]*ACCEL[0]
    assert cap == pytest.approx(det**2/(v[2]**2*hmin), rel=2e-13)
    prof = scalar_cost_profile(FORCE, ACCEL, COV, level=cap)
    np.testing.assert_allclose(prof.intervals, [[.5908262494, 1.6584978081]], atol=3e-10)
    assert cap < prof.physical_maximum


def test_equal_shapes_and_far_shapes_allocate_their_actual_spend():
    assert three_strip_shares([IDENTITY]*3, .03) == pytest.approx([.01]*3)
    cov = np.array([IDENTITY, np.diag([1.04, 1.]), np.diag([40., 1.])])
    shares = three_strip_shares(cov, .0125)
    gamma = (math.sqrt(1.04)-1)/2
    assert shares == pytest.approx([0., 0., .0125-gamma])
    assert three_strip_shares(cov, 0.) == (0., 0., 0.)
    never = three_strip_shares([IDENTITY, np.diag([2,1]), np.diag([4,1])], .0125)
    assert never == (0., 0., 0.)


def test_analytic_cap_matches_independent_cost_curve_on_correlated_pair():
    common = np.array([[1., .3], [.3, 1.2]])
    cov = np.stack([common, common + [[.005,0],[0,0]], IDENTITY])
    f, a = np.array([11., 10.995, 11.]), np.array([10., 10., 10.])
    v = .04
    def explained(theta):
        line = np.array([math.sin(theta), math.cos(theta)])
        total = 0.
        for fi, ai, ci in zip(f[:2], a[:2], cov[:2]):
            w = np.linalg.solve(ci, line)
            total += (w @ [fi,ai])**2 / (w @ line)
        return total
    grid = np.linspace(0,math.pi/2,41)
    hmin = min(explained(t) for t in grid)
    for lo, hi in zip(grid[:-1],grid[1:]):
        hmin = min(hmin, minimize_scalar(explained, bounds=(lo,hi), method="bounded").fun)
    lam = eigvalsh(cov[1],cov[0])
    kappa = math.sqrt(lam[-1]/lam[0])
    energy = sum(row @ np.linalg.solve(ci,row) for row,ci in zip(np.column_stack((f,a)),cov))
    raw_det = abs(f[0]*a[1]-f[1]*a[0])
    p = raw_det*math.sqrt(kappa)/np.prod(np.linalg.det(cov[:2]))**.25
    scaled = math.sqrt(hmin) - (kappa-1)/(2*v)*math.sqrt(energy)
    strict = (p/(v*scaled))**2
    expected = strict + math.exp(-.5*scaled**2)*(energy-strict)
    assert three_strip_cap(f,a,cov,(0.,0.,v)) == pytest.approx(expected,rel=2e-10)


def test_perpendicular_limit_is_continuous_at_zero_determinant_and_zero_explained_energy():
    # At the exact limit both occupied rows are pure force. The candidate
    # mass zero has no fitted energy, so that pair cannot yield a strip bound.
    for e in (0., 1e-8, 1e-5):
        f, a = [1.,2.,1.], [e,2*e,1.]
        cap = three_strip_cap(f,a,[IDENTITY]*3,(0.,0.,.025))
        energy = 7 + 5*e**2
        assert cap == pytest.approx(energy*math.exp(-2.5*e**2),abs=3e-14)


def test_row_order_units_and_zero_shares():
    order = [2,0,1]
    s = np.diag([8.,.5])
    v = three_strip_shares(COV,.0125)
    cap = three_strip_cap(FORCE,ACCEL,COV,v)
    newcov = s @ COV[order] @ s
    nv = three_strip_shares(newcov,.0125)
    np.testing.assert_allclose(nv,np.array(v)[order])
    assert three_strip_cap(8*FORCE[order],.5*ACCEL[order],newcov,nv) == pytest.approx(cap)
    energy = np.sum(FORCE**2/[1,1,2]) + np.sum(ACCEL**2)
    assert three_strip_cap(FORCE,ACCEL,COV,[0,0,0]) == pytest.approx(energy)


def test_conditional_first_harmonic_bound_for_unequal_shapes():
    # Construct raw redraws in each instrument's own whitened frame,
    # independently of the cap implementation. Spiral points cover S².
    v, k, kappa = .08, 2., 1.01
    count = 65536
    t = np.arange(count)+.5
    z = 1-2*t/count
    phi = t*(math.pi*(3-math.sqrt(5)))
    v1, v2 = np.sqrt(k*(1-z*z))*np.array([np.cos(phi),np.sin(phi)])
    d = np.array([.8,.6])
    d2 = d/np.array([kappa,1.])
    d2 /= np.linalg.norm(d2)
    n1, n2 = [-d[1],d[0]], [-d2[1],d2[0]]
    r1 = 3*d[:,None]+np.outer(n1,v1)
    r2 = np.array([kappa,1.])[:,None]*(4*d2[:,None]+np.outer(n2,v2))
    p = abs(r1[0]*r2[1]-r1[1]*r2[0])
    lower = v*5*math.sqrt(k)-(kappa-1)/2*k
    assert np.mean(p < lower) <= v+.001


@pytest.mark.parametrize("bad", [(0.,0.,1.), (.2,.4,.5), (-.01,.1,.1)])
def test_invalid_shares(bad):
    with pytest.raises(ValueError, match="shares"):
        three_strip_cap(FORCE,ACCEL,COV,bad)
