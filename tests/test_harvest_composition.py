"""T96. A nonreportable part still supplies a cost. Empty means a flat part."""
import math

import pytest

from met import ours37, ours37b, ours37e
from met.ours34 import isotropic, scalar


def _row(f, a):
    return isotropic([f, 0., 0.], [a, 0., 0.], 1., 1.)


@pytest.mark.parametrize("missing", [[], [_row(0., 0.)]])
@pytest.mark.parametrize("left", [False, True])
def test_absent_body_leaves_running_minimum(missing, left):
    # The measured body's cost is 2 + (6-2m)^2/(1+m^2).
    active = [_row(6., 2.), _row(2**.5, 0.), _row(0., 2**.5)]
    pair = (missing, active) if left else (active, missing)
    ev = ours37e.lump_evidence(*pair, grid=43)
    for total in [0., .2, 1., 2., 3., 9., math.inf]:
        m = min(3., total)
        cost = 2. + (6.-2*m)**2/(1.+m*m)
        assert ev.k_at_mass(total) == pytest.approx(cost)
        k, first = ev._split_at_mass(total)
        assert k == pytest.approx(cost)
        assert first == pytest.approx(total-m if left else m)
    report = ours37e.quote(ev)
    assert report['k_min'] == pytest.approx(2.)
    assert report['k_max'] == pytest.approx(38.)
    assert report['point_is_convention']
    assert ev.k_at_mass(report['point']) == pytest.approx(2.)
    # Layer 2 has no selected calibration here. Keep the existing convention.
    assert report['is_full_ray'] and report['p_at'](0.) == 1.


def test_empty_both_and_pure_acceleration_or_force():
    empty = ours37e.lump_evidence([], [])
    assert empty.k_at_mass(1.) == 0.
    zero_best = ours37e.lump_evidence([_row(0., 3.)], [])
    assert zero_best.k_at_mass(0.) == zero_best.k_at_mass(1.) == 0.
    infinity_best = ours37e.lump_evidence([], [_row(4., 0.)])
    assert infinity_best.k_at_mass(1.) == pytest.approx(8.)
    assert infinity_best._split_at_mass(math.inf) == (0., 0.)
    assert infinity_best.extrema()[0] == math.inf


def test_absent_companion_reciprocal_force_and_unit_changes():
    for factor in (.001, 1., 1000.):
        active = [scalar(6.*factor, 2., factor, 1.)]
        direct = ours37e.lump_evidence(active, [])
        dual = ours37e.common_force_evidence(active, [])
        for m in (0., 1., 3., 6., math.inf):
            k = 4. if math.isinf(m) else (6.-2*m)**2/(1.+m*m)
            assert direct.k_at_mass(m*factor) == pytest.approx(k if m < 3. else 0.)
            assert dual.k_at_mass(m*factor) == pytest.approx(k if m > 3. else 0.)


def test_both_measured_even_when_smooth_count_is_below_one():
    # Each 3D row has energy two. Neither gives a finite stand-alone cut
    # under E21, but both cost 1 at zero mass. No optimization is involved.
    weak = [_row(1., 1.)]
    assert ours37e.lump_evidence(weak, weak).k_at_mass(0.) == pytest.approx(2.)


@pytest.mark.xfail(strict=True, reason="E21b and ours37c drop two measured 3D parts at count <=1. T74 requires K(0)=2, exported K(0)=0.")
@pytest.mark.parametrize("lump", [ours37b.lump_state, ours37.lump_evidence])
def test_earlier_composites_preserve_the_two_measured_costs(lump):
    weak = [_row(1., 1.)]
    ev = lump(weak, weak)
    assert ev.eval_k(0.) == pytest.approx(2.)


def test_missing_body_does_not_erase_an_earlier_local_minimum():
    # The full minimum is near 9.91, beyond the candidate. The first
    # stationary minimum is near .105 and beats both ends of [0,1].
    from scipy.optimize import minimize_scalar

    rows = [scalar(.1, 1., .1, 1.), scalar(15., 1.5, 10., 1.)]

    def cost(x):
        return (.1-x)**2/(.01+x*x) + (15-1.5*x)**2/(100+x*x)
    local = minimize_scalar(cost, bounds=(0., .2), method='bounded')
    ev = ours37e.lump_evidence(rows, [])
    assert local.fun < min(cost(0.), cost(1.))
    assert ev.k_at_mass(1.) == pytest.approx(local.fun)
    assert ev._split_at_mass(1.)[1] == pytest.approx(local.x, abs=2e-6)
    assert ev.k_at_mass(5.) == pytest.approx(cost(5.))
    assert ev.k_at_mass(12.) < 1.
