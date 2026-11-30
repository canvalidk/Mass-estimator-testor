from fractions import Fraction as Q
from math import factorial, pi, sin, sqrt

import pytest
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.stats import f

from explore.e21_positive_sublevel import exact_qF_and_A
from explore.e22_calibration_export import CHI2_UPPER_95, central_tail, coefficient_bounds_95


def test_old_cache_pair_violates_calibration_and_leaves_strict_slack():
    q, shoulder = exact_qF_and_A(3)
    lo = central_tail(2, Q(q)/2, Q(shoulder)/2, cells=1024, upper=False)
    hi = central_tail(2, Q(q)/2, Q(shoulder)/2, cells=1024, upper=True)
    assert Q("0.05027305") < lo <= hi < Q("0.05035323")
    assert q < 18.514 and shoulder < 3333
    buffered = central_tail(2, Q("18.514")/2, Q(3333)/2, cells=512, upper=False)
    assert buffered > Q("0.05022605")


@pytest.mark.parametrize("count", [Q(9, 8), Q(9, 5), Q(3), Q(19, 2), Q(1025)])
def test_outward_coefficients_against_independent_angle_quadrature(count):
    bounds = coefficient_bounds_95(count)
    d = float(count-1)
    u = f.isf(.05, 1, d)/d
    assert float(bounds.u_lower) < u < float(bounds.u_upper)
    if d == 2:
        assert bounds.u_lower < Q(361,39) < bounds.u_upper

    def tail(a):
        def ordinate(theta):
            z = sin(theta)**2
            r = 2*z/(u+sqrt(u*u+4*a*z))
            return (4*r*(1+r)/(1+2*r)**2)**(d/2)
        return 2/pi*quad(ordinate, 0, pi/2, epsabs=5e-13)[0]
    top = float(bounds.a_upper)
    assert tail(top) < .05
    scaled = brentq(lambda ratio: tail(ratio*top)-.05, 0, 1)
    assert 0 < scaled < 1


def test_normal_floor_is_outward_by_exact_rational_series():
    # Machin's identity: pi = 16 atan(1/5) - 4 atan(1/239).
    def arctan(x, degree):
        return sum((-1)**i*x**(2*i+1)/(2*i+1) for i in range(degree+1))
    pi_upper = 16*arctan(Q(1,5),10)-4*arctan(Q(1,239),3)
    q = CHI2_UPPER_95
    series_lo = sum((-q/2)**i/(factorial(i)*(2*i+1)) for i in range(16))
    assert series_lo > 0
    assert 2*q*series_lo**2/pi_upper > Q(19,20)**2


def test_invalid_count_and_mesh_handled_explicitly():
    with pytest.raises(ArithmeticError):
        coefficient_bounds_95(Q(101,100))
    with pytest.raises(ValueError):
        coefficient_bounds_95(3, cells=17)
