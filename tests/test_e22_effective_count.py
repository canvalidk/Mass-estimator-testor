"""Outward-rounded certificate for the original common-instrument count theorem."""

from decimal import Context, Decimal, ROUND_CEILING, ROUND_FLOOR
import math

import pytest
from scipy.integrate import quad
from scipy.special import beta, betaincc
from scipy.stats import f


def test_uniform_count_derivative_certificate():
    # A cell covers x in [i/32,(i+1)/32] and log(G) in [j/32,(j+1)/32].
    down = Context(prec=40, rounding=ROUND_FLOOR)
    up = Context(prec=40, rounding=ROUND_CEILING)
    one, two, four = map(Decimal, (1, 2, 4))

    def exp_bounds(index):
        # Decimal.exp and Decimal.ln round to nearest even. One adjacent
        # representable value on either side encloses the transcendental.
        point = Decimal(index) / 32  # exact for all indices used here
        nearest = down.exp(point)
        return down.next_minus(nearest), up.next_plus(nearest)

    exponentials = {j: exp_bounds(j) for j in range(-32, 40*32+1)}
    lines = []
    for j in range(-32, 40*32):
        g = exponentials[j][0]
        g_next = exponentials[j+1][1]
        # lambda increases. Its value at the lower endpoint is bounded
        # using separate outward bounds for its numerator and denominator.
        g_square_lo = down.multiply(g, g)
        g_square_hi = up.multiply(g, g)
        argument = down.add(one, down.divide(g_square_lo, up.multiply(four, up.add(one, g))))
        log_lo = down.next_minus(down.ln(argument))
        numerator = down.multiply(down.add(one, g), down.add(two, g))
        lam = down.multiply(down.divide(numerator, g_square_hi), log_lo)
        lines.append((lam, down.divide(down.multiply(two, lam), g_next)))

    # Every lower bound is lambda_left + exp(x_left)*slope_left.
    # Its difference from the upper bound is positive on each closed cell.
    minimum_gap = Decimal('Infinity')
    for i in range(36*32):
        x_hi = Decimal(i+1) / 32
        b_lo = exponentials[i][0]
        b_hi = exponentials[i+1][1]
        b_next_lo = exponentials[i+1][0]
        denominator = down.subtract(one, up.divide(one, b_next_lo))
        base = up.divide(x_hi, denominator)  # x/(1-exp(-x)) is increasing
        extra = up.divide(b_hi, Decimal('2.5'))
        if i:
            denominator = down.subtract(one, up.divide(one, b_lo))
            delta = min(Decimal('1.4'), max(Decimal('0.25'), up.divide(x_hi, Decimal('2.6'))))
            extra = min(extra, up.divide(delta, denominator))
        upper = up.add(base, extra)
        lower = min(down.add(lam, down.multiply(b_lo, slope)) for lam, slope in lines)
        minimum_gap = min(minimum_gap, down.subtract(lower, upper))

    assert minimum_gap > Decimal('0.0118'), minimum_gap


@pytest.mark.parametrize("d,alpha", [(1.3, .05), (3.6, .01), (11.2, .025), (15.5, .1)])
def test_fractional_count_critical_lower_bound_in_two_coordinate_systems(d, alpha):
    # At a = u+u^2, both parameterizations of the real-count central density
    # must give the same miss probability and it must exceed the nominal tail.
    u = f.isf(alpha, 1, d)/d
    a = u*(1+u)

    def by_eigenvector_angle(theta):
        z = math.sin(theta)**2
        g = (u+math.sqrt(u*u+4*z*a))/(2*z)
        return (4*(1+g)/(2+g)**2)**(d/2)

    angle_tail = (2/math.pi)*quad(by_eigenvector_angle, 0, math.pi/2)[0]
    shape = (d+1)/2

    def by_diagonal_fraction(t):
        # Given t=H/(H+K), solve (K/l-1-u)*(g-1)=a for y=K/l.
        h = t/(1-t)
        factor = (1+u)*(1+h)
        y = (2+factor+math.sqrt((factor-2)**2+4*(1+h)*a))/(2*(1+h))
        z = max(0.0, (1-1/y)*(1-1/(h*y)))
        return (t*(1-t))**(shape-1)*betaincc(.5, d/2, z)/beta(shape, shape)

    spread_shoulder = (u+math.sqrt(u*u+4*a))/2
    diagonal_tail = quad(by_diagonal_fraction, 0, 1, points=[1/(2+spread_shoulder)],
                         epsabs=2e-11)[0]
    assert diagonal_tail == pytest.approx(angle_tail, abs=2e-9)
    assert angle_tail > alpha
