"""Directed central bounds for the attainable sharp high-spread boundary at M=3."""

from fractions import Fraction as F

from explore.e22_calibration_export import _angle_nodes, central_tail


U = F(361, 39)


def rejects(g, z, bump):
    # Compare t=zG to b_A. Above the turning point, the lower root
    # is below v exactly when v is above the midpoint or inside the roots.
    v = z*g-max(0, bump-g)
    if g <= 38:
        return v > 19
    return 2*v > g or (v >= 0 and v*(g-v) > U*(g+1))


def tail_bound(bump, upper, cells=256):
    # Rejection increases with both angle and spread. Conditional on the
    # angle, bracket the required spread and use its exact M=3 survival.
    nodes = _angle_nodes(cells)
    ticks = 0
    for pair in (nodes[1:] if upper else nodes[:-1]):
        z = pair[int(upper)]
        if not z:
            continue
        lo, hi = 0, (19+bump)/z + 1
        for _ in range(22):
            mid = (lo+hi)/2
            if rejects(mid, z, bump):
                hi = mid
            else:
                lo = mid
        g = lo if upper else hi
        tail = 4*(1+g)/(2+g)**2
        n, d = tail.numerator*10**9, tail.denominator
        ticks += -(-n//d) if upper else n//d
    return F(ticks, cells*10**9)


def test_central_calibration_and_opposite_orderings_at_two_spreads():
    assert tail_bound(85, False) > F(1, 20)
    assert tail_bound(100, True) < F(1, 20)
    assert central_tail(2, U, 1650, upper=False) > F(1, 20)
    assert central_tail(2, U, 1750, upper=True) < F(1, 20)
    assert U+F(1750, 55) < F('41.08')
    assert not rejects(55, F(42, 55), 85)
    assert U+F(1650, 100) > 25
    assert rejects(100, F(11, 100), 100)
