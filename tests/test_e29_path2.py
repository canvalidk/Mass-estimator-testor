"""Stage A examples. Analytic uniqueness and limit arguments are in e29-path2-math.md."""
import numpy as np
import pytest

from met.evidence import Curve
from met.full import Reading, isotropic
from met.graph_geometry import graph_projector
from met.shared_total import shared_rise


def test_conditional_charge_and_comparison_on_overlapping_blocks():
    # A correlated instrument with four spanning blocks, two of which overlap.
    metric = np.array([[3., 1., 0.], [1., 4., -1.], [0., -1., 2.]])
    graph = np.array([[1.], [2.], [3.]])
    axes = np.eye(3)
    blocks = [axes[:, :2], axes[:, 1:], axes[:, :1], graph]
    z = np.array([2., 7., -1.])

    def square(v):
        return v @ metric @ v

    def fit(space, v):
        return space @ np.linalg.solve(space.T @ metric @ space, space.T @ metric @ v)

    residual = z - fit(graph, z)
    steps = np.linalg.lstsq(np.hstack(blocks), residual, rcond=None)[0]
    parts = np.split(steps, np.cumsum([a.shape[1] for a in blocks[:-1]]))
    pieces = [a @ x for a, x in zip(blocks, parts)]
    # The support slopes at another point still sum to zero.
    other = z + pieces[1] - 2*pieces[3]
    change = fit(graph, other) - fit(graph, z)
    assert sum(2 * change @ metric @ p for p in pieces) == pytest.approx(0.)
    for block in blocks:
        step = block @ np.arange(1, block.shape[1]+1)
        old = residual - fit(block, residual)
        new = residual + step - fit(block, residual + step)
        assert square(new) == pytest.approx(square(old))
        last_change = square(fit(block, residual + step)) - square(fit(block, residual))
        assert last_change == pytest.approx(square(residual + step) - square(residual))
        assert square(z + step - fit(graph, z + step)) <= square(residual) + last_change + 1e-11

        # §3.2. Cancel the last charge away from the fit.
        proposal = 3 * graph[:, 0]
        r = z - proposal
        shifted = z - fit(block, r)
        assert square(fit(block, shifted - proposal)) == pytest.approx(0.)
        earlier = square(r - fit(block, r))
        assert square(shifted - fit(graph, shifted)) <= earlier + 1e-11


@pytest.mark.parametrize("k", [2, 3, 4])
def test_box_and_mean_square_step(k):
    # §3.1. Cover a displacement larger than the unit box in one pass.
    a, b, n = 3., -2., 7
    step = (b-a) / n
    increments = step * (k*np.eye(k) - 1)
    assert np.max(np.abs(n*increments)) <= 1 + (k-1)*abs(b-a)
    # The offset need not have zero sum for the cross terms to cancel.
    offset = np.arange(k, dtype=float)
    children = offset + increments
    assert np.mean(np.sum(children**2, axis=1)) == pytest.approx(
        offset @ offset + k*(k-1)*step**2)


def test_direction_floor_persistence_and_rise_are_distinct():
    track = np.array([[1.], [0.]])
    a = Reading(np.array([4., 1.]), np.array([2., 0.]), np.eye(4), track)
    b = Reading(np.array([2., 0.]), np.array([4., 0.]), np.eye(4), track)
    assert Curve([a])(2.) == pytest.approx(0.)
    assert Curve([b])(.5) == pytest.approx(0.)
    curve = Curve([a, b])
    raw = sum((r.force[0]-3)**2 + r.force[1]**2 + (r.acceleration[0]-3)**2
              for r in (a, b))
    assert (raw, curve(1.), curve(1.) - curve.least()[0]) == pytest.approx((5., 4., 0.))


@pytest.mark.parametrize("m", [.25, 2., 7.])
def test_one_lower_bound_for_the_closed_arc(m):
    # §7.3. Compare the homogeneous bound against the tester's angle chart.
    rows = [isotropic(m*a, a, sf, sa) for a, sf, sa in [
        (np.array([1., -2.]), .25, 4.), (np.array([-3., 1.]), 6., .5)]]
    x = m * np.array([0., .2, .99, 1., 1.7, 2., 2.01, 6., np.inf])
    c = 1 / (1+x)
    b = 1-c
    bound = (m*c-b)**2 / np.maximum((m*c)**2, (b/2)**2)
    assert bound[[0, 3, 5, -1]] == pytest.approx([1., 0., 1., 4.])
    for curve in (Curve(rows[:1]), Curve(rows[1:]), Curve(rows)):
        assert np.all(curve(x) + 1e-10 >= bound * curve(2*m))


def test_winner_directions_and_absolute_level():
    # §§7.3–4. The two probes separately extend the same past, in noise units.
    rho = 3.

    def row(f, a):
        return isotropic(np.array([rho*f]), np.array([a]), rho, 1.)

    past = [row(4., 2.)]
    level_shift = [row(4., 2.), row(2., -4.)]
    slopes = np.array([0., .25, 1., 2., 5., np.inf])
    angle = 2*np.arctan(slopes)
    v = np.stack((-np.cos(angle), np.sin(angle)))
    assert 2*Curve(past)(rho*slopes) == pytest.approx(20 - np.array([12, 16]) @ v)
    for f, a, expected in [(4., 2., 2.), (2., 4., 1.)]:
        updated = past + [row(f, a)]
        curve, shifted = Curve(updated), Curve(updated + level_shift)
        for candidate in (curve, shifted):
            _, winner = candidate.least()
            assert candidate.mass_at(winner)/rho == pytest.approx(expected, abs=1e-6)
        assert shifted(rho*slopes) - curve(rho*slopes) == pytest.approx(np.full(6, 20.))


def cost(rows, ray):
    """Project scalar triples in raw channel order, including rays at infinity."""
    # graph_projector puts the free coordinate last. Pick a nonzero one.
    order = np.argsort(np.abs(ray))
    a, b, c = np.asarray(ray)[order]
    total = 0.
    for data, weights in rows:
        w = np.asarray(weights)[order]
        projector = graph_projector([[a/c], [b/c]], covariance=np.diag(1/w))
        z = np.sqrt(w) * np.asarray(data)[order]
        residual = z - projector @ z
        total += residual @ residual
    return total


def test_three_channel_gram_level_and_sign():
    # §§9.4, 10.4. Compare a fixed-instrument Gram calculation with raw fits.
    weights = np.array([4., 1., .25])
    raw = np.array([[1., 2., -1.], [0., 3., 2.]])
    white = raw * np.sqrt(weights)
    gram = white.T @ white
    rows = [(z, weights) for z in raw]
    # Add the identity to the Gram matrix in noise units.
    extra = [(z, weights) for z in np.eye(3) / np.sqrt(weights)]
    for ray in ([1., 2., 3.], [1., 2., -3.], [0., 1., 2.], [0., 1., -2.]):
        v = np.sqrt(weights) * ray
        v /= np.linalg.norm(v)
        expected = np.trace(gram) - v @ gram @ v
        assert cost(rows, ray) == pytest.approx(expected)
        assert cost(rows + extra, ray) == pytest.approx(expected + 2)


def test_one_split_across_both_days():
    monday = ([1, 1, 2], [1, 1, 1])
    tuesday = ([1, 2, 1], [1, 1, 1])
    assert cost([monday], [1, 1, 2]) == pytest.approx(0.)
    assert cost([tuesday], [1, 2, 1]) == pytest.approx(0.)
    for s in [-3., -1., 0., .5, 1., 3.]:
        joint = cost([monday, tuesday], [1., (3+s)/2, (3-s)/2])
        assert joint == pytest.approx(1 + 10*s*s/(11+s*s))


@pytest.mark.parametrize("sign", [1, -1], ids=["shared", "opposite"])
def test_exact_history_bound_including_infinite_edge(sign):
    # The last two slopes are masses for shared acceleration and inverse
    # masses for opposite forces. The infinite edge then means mu = 0.
    truth = np.array([1., 2., sign*3.])
    rows = [(truth, [1., 4., .5]), (-2*truth, [7., .25, 3.])]
    assert cost(rows, truth) == pytest.approx(0., abs=1e-12)
    tests = [cost(rows, truth * factors)
             for factors in [(1, 2, 1), (1, 1, 2), (1, 2, 2)]]
    assert min(tests) > 0
    for c in [0., .01, 1/6, .8, 1.]:
        for t in [0., 1/3, .4, .5, 1.]:
            ray = np.array([c, (1-c)*t, sign*(1-c)*(1-t)])
            v = ray / truth
            spread = 1 - v.min()/v.max()
            actual = cost(rows, ray)
            assert actual + 1e-12 >= spread**2 * min(tests)/4
            if c == 0:
                near = [1e-9, t, sign*(1-t)]
                assert actual == pytest.approx(cost(rows, near), rel=1e-7)


@pytest.mark.parametrize("isolated", [0, 1, 2])
def test_omitting_one_test_can_hide_a_bounded_wrong_split(isolated):
    # Index the three tests by the channel isolated from the other two.
    rays = [(1, 2, 2), (1, 2, 1), (1, 1, 2)]
    for n in [10, 1000, 100000]:
        weights = [n, n, n]
        weights[isolated] = 1
        rows = [([1, 1, 1], weights)]
        for index, ray in enumerate(rays):
            if index == isolated:
                assert cost(rows, ray) <= 1
            else:
                assert cost(rows, ray) >= n*n/(4+8*n)


def test_profile_cost_at_wrong_total_is_bounded_by_the_test_split():
    # One exact row has zero free cost, so the profile rise is absolute.
    rows = [([1, 2, 3], [1., .25, 1.])]
    for x, y in [(4, 3), (2, 6), (4, 6)]:
        profile = shared_rise(1., 2., 3., 2., x+y)
        assert 0 < profile <= cost(rows, [1, x, y]) + 1e-12
