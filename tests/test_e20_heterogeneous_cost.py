"""Independent physical-angle and exact contact checks for two instruments."""
from decimal import Decimal, localcontext
from fractions import Fraction
import math

import numpy as np
import pytest
from scipy.optimize import minimize_scalar

from explore.e20_heterogeneous_cost import heterogeneous_cost


def angle_cost(theta, force, acceleration, cov):
    normal = np.array([math.cos(theta), -math.sin(theta)])
    rows = np.column_stack((force, acceleration))
    return sum((row@normal)**2/(normal@instrument@normal) for row, instrument in zip(rows, cov))


def angular_extreme(fun, start, end, direction):
    # Independent numerical control: bracket all sampled local extrema and
    # refine in the physical angle. The production solver never uses a grid.
    theta = np.linspace(start, end, 501)
    costs = [direction*fun(x) for x in theta]
    options = [costs[0], costs[-1]]
    for i in range(1, len(theta)-1):
        if costs[i] <= min(costs[i-1], costs[i+1]):
            options.append(minimize_scalar(lambda x: direction*fun(x), bounds=(theta[i-1], theta[i+1]),
                                           method="bounded", options={"xatol": 1e-14}).fun)
    return direction*min(options)


@pytest.mark.parametrize("force,acceleration,cov", [
    ([2., -3.], [1., 1.7], [[[1., .75], [.75, 2.]], [[2., -.8], [-.8, .4]]]),
    ([8., 10.], [-4., -3.], [[[.6, -.7], [-.7, 1.]], [[4., 1.], [1., .5]]]),
    ([3., 1.], [2., -.4], [[[1., 0.], [0., 1.]], [[.3, .1], [.1, 4.]]]),
])
def test_extrema_and_sublevel_against_direct_angular_cost(force, acceleration, cov):
    cov = np.asarray(cov)
    cost = lambda t: angle_cost(t, force, acceleration, cov)
    extrema = heterogeneous_cost(force, acceleration, cov)
    assert extrema.intervals is None
    checks = [(extrema.physical_minimum, 0., 1), (extrema.line_minimum, -math.pi/2, 1),
              (extrema.physical_maximum, 0., -1), (extrema.line_maximum, -math.pi/2, -1)]
    for got, start, direction in checks:
        assert got == pytest.approx(angular_extreme(cost, start, math.pi/2, direction), rel=1e-10)
    assert cost(math.atan(extrema.best_mass)) == pytest.approx(extrema.physical_minimum, rel=1e-12)
    level = .45*extrema.physical_minimum+.55*extrema.physical_maximum
    result = heterogeneous_cost(force, acceleration, cov, level=level)
    for theta in np.linspace(0., math.pi/2, 501):
        m = math.inf if theta == math.pi/2 else math.tan(theta)
        assert any(a <= m <= b for a, b in result.intervals) == (cost(theta) <= level)
    for piece in result.intervals:
        for m in piece:
            if 0 < m < math.inf:
                assert cost(math.atan(m)) == pytest.approx(level, rel=1e-12)


def test_three_components_with_isolated_positive_tangency():
    # K(m) = 1/(.1+(m-1)^2) + 1/(.1+(m-3)^2). At the central dip the
    # threshold polynomial factors as (m-2)^2 ((m-2)^2-2.9).
    d = Fraction(1, 10)
    cov = [[[1+d, 1], [1, 1]], [[9+d, 3], [3, 1]]]
    level = Fraction(20, 11)
    result = heterogeneous_cost([1, 1], [0, 0], cov, level=level)
    assert result.physical_minimum == result.line_minimum == 0.
    assert result.best_mass == math.inf
    first, middle, last = result.intervals
    assert first == pytest.approx((0., 2-math.sqrt(2.9)))
    assert middle == (2., 2.)
    assert last == pytest.approx((2+math.sqrt(2.9), math.inf))
    tiny = Fraction(1, 10**20)
    below = heterogeneous_cost([1, 1], [0, 0], cov, level=level-tiny)
    above = heterogeneous_cost([1, 1], [0, 0], cov, level=level+tiny)
    assert len(below.intervals) == 2
    assert len(above.intervals) == 3
    assert 2-1e-8 < above.intervals[1][0] < 2 < above.intervals[1][1] < 2+1e-8


def test_both_boundary_masses_can_be_isolated():
    cov = [[[1, 0], [0, 1]], [[2, Fraction(1, 2)], [Fraction(1, 2), 2]]]
    result = heterogeneous_cost([1, 1], [-1, -1], cov, level=Fraction(3, 2))
    assert result.physical_minimum == 1.5 and result.line_minimum == 0.
    assert result.intervals == ((0., 0.), (math.inf, math.inf))


@pytest.mark.parametrize("ratio", [Fraction(0), Fraction(7, 3), Fraction(1, 10**32), Fraction(10**32)])
def test_shared_exact_fit_and_unit_and_swap_duality(ratio):
    cov = [[[2, 1], [1, 3]], [[3, -1], [-1, 1]]]
    force, acceleration = [ratio, 2*ratio], [1, 2]
    result = heterogeneous_cost(force, acceleration, cov, level=0)
    assert result.physical_minimum == result.line_minimum == 0.
    assert result.best_mass == float(ratio)
    assert result.intervals == ((float(ratio), float(ratio)),)
    swapped = heterogeneous_cost(acceleration, force, np.array(cov)[:, ::-1, ::-1], level=0)
    inverse = float(1/ratio) if ratio else math.inf
    assert swapped.intervals == ((inverse, inverse),)
    assert swapped.physical_maximum == result.physical_maximum
    # Multiply the force channel by three, including its covariance entries.
    changed_cov = np.array(cov)*np.array([[9, 3], [3, 1]])
    changed = heterogeneous_cost([3*f for f in force], acceleration, changed_cov, level=0)
    assert changed.best_mass == float(3*ratio)
    assert changed.intervals == ((float(3*ratio), float(3*ratio)),)


def test_extremely_close_rational_readings_preserve_the_small_positive_minimum():
    # At m near 1/3 the variances are (1+1/9) and (2+1/9). The least cost
    # asymptotic for readings differing by delta is delta² divided by their sum.
    delta = Fraction(1, 10**55)
    cov = [[[1, 0], [0, 1]], [[2, 0], [0, 1]]]
    out = heterogeneous_cost([Fraction(1, 3), Fraction(1, 3)+delta], [1, 1], cov, level=0)
    assert out.physical_minimum == pytest.approx(float(delta**2/Fraction(29, 9)), rel=1e-13, abs=0)
    assert out.intervals == ()


def test_flat_sets_and_signed_infinite_levels():
    cov = [[[1, 0], [0, 1]], [[2, 0], [0, 2]]]
    for level, pieces in ((-1., ()), (-math.inf, ()), (0., ((0., math.inf),)),
                          (math.inf, ((0., math.inf),))):
        result = heterogeneous_cost([0, 0], [0, 0], cov, level=level)
        assert result.physical_minimum == result.line_minimum == result.physical_maximum == 0.
        assert result.intervals == pieces
    # A nonzero constant profile has an identically vanishing derivative too.
    flat = heterogeneous_cost([1, 0], [0, 1], [[[1, 0], [0, 1]]]*2, level=1)
    assert flat.physical_minimum == flat.line_minimum == flat.physical_maximum == 1.
    assert flat.best_mass == 0.
    assert flat.intervals == ((0., math.inf),)


@pytest.mark.parametrize("f,a,c", [([1], [1], [[[1, 0], [0, 1]]]),
                                  ([1, 2], [1, 1], [[[1, 2], [2, 4]]]*2),
                                  ([math.nan, 1], [1, 1], [[[1, 0], [0, 1]]]*2)])
def test_invalid_inputs(f, a, c):
    with pytest.raises(ValueError):
        heterogeneous_cost(f, a, c)


def test_rise_below_one_ulp_above_a_downward_rounded_boundary_minimum():
    a = 2**70
    cov = [[[3, 0], [0, 3]], [[2, 0], [0, 1]]]
    baseline = Fraction(a*a, 3)
    absolute = float(baseline)+1.
    assert absolute < baseline
    assert heterogeneous_cost([a, 0], [-a, 0], cov, level=absolute).intervals == ()
    result = heterogeneous_cost([a, 0], [-a, 0], cov, rise=1.)
    lo, hi = result.intervals
    assert lo[0] == 0 and hi[1] == math.inf
    # The two finite endpoints solve m²-2*baseline*m+1=0.
    assert lo[1] == pytest.approx(float(1/(2*baseline)), rel=1e-14, abs=0)
    assert hi[0] == pytest.approx(float(2*baseline), rel=1e-14)
    assert heterogeneous_cost([a, 0], [-a, 0], cov, rise=0).intervals == ((0., 0.), (math.inf, math.inf))


def test_rise_below_one_ulp_with_an_irrational_interior_baseline():
    amplitude = 2**52
    rise = 1_000_000
    cov = [[[1, 0], [0, 1]]]*2
    with localcontext() as context:
        context.prec = 110
        a2 = Decimal(amplitude**2)
        baseline = (3-Decimal(5).sqrt())*a2/2
        assert float(baseline)+rise == float(baseline)
        level = baseline+rise
        discriminant = (a2**2 - (2*a2-level)*(a2-level)).sqrt()
        exact = [(a2-discriminant)/(2*a2-level), (a2+discriminant)/(2*a2-level)]
    result = heterogeneous_cost([amplitude, 0], [amplitude, amplitude], cov, rise=rise)
    (lo, hi), = result.intervals
    assert Decimal.from_float(lo) <= exact[0] <= exact[1] <= Decimal.from_float(hi)
    assert abs(lo-float(exact[0])) <= math.ulp(lo) and abs(hi-float(exact[1])) <= math.ulp(hi)
    assert lo < result.best_mass < hi


def test_zero_rise_encloses_an_irrational_minimizer_and_rejects_incompatible_arguments():
    cov = [[[1, 0], [0, 1]]]*2
    (lo, hi), = heterogeneous_cost([1, 0], [1, 1], cov, rise=0).intervals
    with localcontext() as context:
        context.prec = 80
        exact = (Decimal(5).sqrt()-1)/2
    assert Decimal.from_float(lo) <= exact <= Decimal.from_float(hi)
    assert hi-lo <= 2*math.ulp(lo)
    assert heterogeneous_cost([1, 0], [1, 1], cov, rise=math.inf).intervals == ((0., math.inf),)
    for options in ({"rise": -1}, {"rise": math.nan}, {"level": 1, "rise": 1}):
        with pytest.raises(ValueError):
            heterogeneous_cost([1, 0], [1, 1], cov, **options)
