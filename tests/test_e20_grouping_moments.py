"""Three physical cost power sums carried as exact rational sample values."""
from fractions import Fraction
from itertools import permutations
import math

import numpy as np
import pytest

from explore.e20_grouping_moments import ScalarMomentState
from explore.e20_transverse_rise import three_scalar_rise_set


IDENTITY = ((1, 0), (0, 1))
ROWS = ((3, -2, ((2, 1), (1, 3))),
        (-4, 1, IDENTITY), (1, 3, ((9, 0), (0, 9))))


def _pool(rows):
    return sum((ScalarMomentState.reading(*row) for row in rows), ScalarMomentState.empty())


def _cost(row, mass):
    f, a, ((ff, fa), (_, aa)) = row
    return (f-mass*a)**2 / (ff-2*mass*fa+mass**2*aa)


def test_zero_identity_exact_associative_grouping_and_permutation():
    left, mid, right = (_pool([x]) for x in ROWS)
    empty = _pool([(0, 0, ((7, 1), (1, 2)))])
    assert empty == ScalarMomentState.empty() and empty.decode() == ()
    assert left+empty == left
    assert (left+mid)+right == left+(mid+right)
    assert all(_pool(rows) == _pool(ROWS) for rows in permutations(ROWS))
    assert len(_pool(ROWS).moments) == 13
    assert all(len(x) == 3 for x in _pool(ROWS).moments)


@pytest.mark.parametrize("rows", [
    ROWS, ((1, 1, IDENTITY), (1, -1, IDENTITY)),
    ((2, 0, IDENTITY), (0, 3, IDENTITY), (0, -3, IDENTITY)),
    ((0, 1, IDENTITY),), ((0, 0, IDENTITY), (1, 1, IDENTITY)),
    ((0, 0, IDENTITY),) * 3,
    ((Fraction(1, 7), Fraction(-1, 9), ((3, Fraction(1, 4)), (Fraction(1, 4), 2))),),
])
def test_decoder_preserves_unordered_complete_row_curves_including_off_node(rows):
    recovered = _pool(rows).decode()
    active = [row for row in rows if row[0] or row[1]]
    assert len(recovered) == len(active)
    assert _pool(recovered) == _pool(rows)
    probes = [Fraction(-3, 2), Fraction(0), Fraction(2, 3), Fraction(21)]
    signatures = lambda data: sorted(tuple(_cost(row, m) for m in probes) for row in data)
    assert signatures(recovered) == signatures(active)


def test_second_power_alone_still_loses_a_needed_feature_on_three_rows():
    # F=a=sqrt(t) on a unit covariance, represented rationally as F=a=t
    # on t times the identity (two equivalent physical declarations).
    def rows(ts):
        return [(t, t, ((t, 0), (0, t))) for t in ts]

    first = _pool(rows((1, 4, 4)))
    second = _pool(rows((2, 2, 5)))
    assert [v[:2] for v in first.moments] == [v[:2] for v in second.moments]
    assert first.moments[0] == (9, 33, 129)
    assert second.moments[0] == (9, 33, 141)
    for state, ts, verdict in [(first, (1, 4, 4), False), (second, (2, 2, 5), True)]:
        f, a, cov = zip(*state.decode())
        confirmed = 1 - math.exp(-sum(ts))*(sum(math.exp(t) for t in ts)-2)
        reported = three_scalar_rise_set(f, a, cov)
        assert reported.confirmation_probability == pytest.approx(confirmed)
        assert any(lo <= 3.22 <= hi for lo, hi in reported.intervals) == verdict


@pytest.mark.parametrize("tau,verdict", [(.1, False), (.9, True)])
def test_decoded_geometry_retains_actual_allocation_witness(tau, verdict):
    rows = ((Fraction(201, 20), Fraction(199, 20), IDENTITY), (10, 10, IDENTITY),
            (Fraction(199, 20), Fraction(201, 20), ((2, 0), (0, 1))))
    f, a, cov = zip(*_pool(rows).decode())
    result = three_scalar_rise_set(f, a, cov, tau=tau)
    assert any(lo <= 1.35 <= hi for lo, hi in result.intervals) == verdict
    declared_f, declared_a, declared_cov = zip(*rows)
    direct = three_scalar_rise_set(declared_f, declared_a, declared_cov, tau=tau)
    np.testing.assert_allclose(result.intervals, direct.intervals, rtol=2e-12)


def test_overflow_guard_detects_four_rows_even_if_the_39_sketch_entries_collide():
    def collinear(t):
        return (t, t, ((t, 0), (0, t)))

    supported = _pool([collinear(t) for t in (7, 9, 16)])
    over = _pool([collinear(t) for t in (1, 4, 12, 15)])
    assert supported.moments == over.moments
    assert supported.fourth_trace != over.fourth_trace
    assert len(supported.decode()) == 3
    with pytest.raises(ValueError, match="at most three nonzero"):
        over.mass_set()
    # Four different rows, each vanishing at a different guard node.
    with pytest.raises(ValueError, match="at most three nonzero"):
        _pool([(m, 1, IDENTITY) for m in range(4)]).decode()


@pytest.mark.parametrize("tau", [.1, .9])
def test_joined_state_mass_set_distinguishes_original_state_collision(tau):
    first = [(11.5, 8.5, IDENTITY), (3.5, 8.5, IDENTITY)]
    second = [(8.5, 11.5, IDENTITY), (8.5, 3.5, IDENTITY)]
    tail = ScalarMomentState.reading(11.5, 8.5, IDENTITY)
    assert _pool(first) != _pool(second)
    np.testing.assert_allclose((_pool(first)+tail).mass_set(tau=tau).intervals,
                               [(0.94956476594, 1.37983404873)])
    assert (_pool(second)+tail).mass_set(tau=tau).intervals == ((0., math.inf),)
    assert (_pool([first[0]]) + (_pool([first[1]]) + tail)).mass_set(tau=tau) == (
        _pool(first) + tail).mass_set(tau=tau)


def test_readout_accepts_empty_single_and_padded_pair_states():
    pair = _pool(ROWS[:2])
    assert ScalarMomentState.empty().mass_set().intervals == ((0., math.inf),)
    assert _pool(ROWS[:1]).mass_set().intervals == ((0., math.inf),)
    assert (pair + _pool([(0, 0, IDENTITY)])).mass_set() == pair.mass_set()


def test_canonical_rational_rows_do_not_underflow_the_floating_readout():
    # With this force the canonical rational covariance is about 10^-400;
    # its row has an equivalent, representable unit-scale declaration.
    tiny = Fraction(1, 10**200)
    rows = [(tiny, 0, IDENTITY), (0, tiny, IDENTITY)]
    assert _pool(rows).mass_set().intervals == ((0., math.inf),)
