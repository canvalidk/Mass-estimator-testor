"""T104. Known standards, pointwise evidence differences and confidence sets.

All fixtures are deterministic. Curve supplies the repository's whitened fit.
The constructions below use physical channels and the induced noise metric.
"""
import math

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.stats import chi2, norm

from met.evidence import Curve
from met.full import Reading, isotropic
from met.ours37e import p_value


def _standards(lo, hi):
    # First add inverse mass 1/(hi-lo) at shared force, then mass lo.
    inv = 0. if math.isinf(hi) else 1/(hi-lo)
    return np.array([[1., lo], [0., 1.]]) @ np.array([[1., 0.], [inv, 1.]])


def _map_mass(matrix, mass):
    homogeneous = [1., 0.] if math.isinf(mass) else [mass, 1.]
    f, a = matrix @ homogeneous
    return f/a if a else math.inf


def _change(row, matrix):
    op = np.kron(matrix, np.eye(row.dimension))
    y = op @ np.r_[row.force, row.acceleration]
    return Reading(*np.split(y, 2), op @ row.cov @ op.T, row.subspace)


def _design(rank):
    # Full, nonseparable 3D covariance, also tested on proper subspaces.
    n = np.array([[.6, 0., .8], [.8, 0., -.6], [0., 1., 0.]])[:, :rank]
    f = np.tril(np.sin(np.arange(36).reshape(6, 6)), -1) / 3 + np.eye(6)
    return f @ f.T, n


@pytest.mark.parametrize("lo,hi", [(0., 1.5), (.7, 2.5), (1.3, math.inf)])
@pytest.mark.parametrize("rank", [1, 2, 3])
def test_standards_cover_the_interval_and_preserve_costs(lo, hi, rank):
    cov, n = _design(rank)
    target = Reading([2., -.7, .1], [-.3, .8, 1.7], cov, n)
    matrix = _standards(lo, hi)
    source = _change(target, np.linalg.inv(matrix))
    assert np.linalg.det(matrix) == pytest.approx(1)
    masses = [0., .13, 1., 12., math.inf]
    image = [_map_mass(matrix, m) for m in masses]
    assert image[0] == pytest.approx(lo) and image[-1] == pytest.approx(hi)
    assert np.all(np.diff(image) > 0)
    np.testing.assert_allclose(Curve([source])(masses), Curve([target])(image), atol=2e-12)


def _witness(cov, n, lo, hi, direction, strength):
    """Realize an endpoint tie with physical rows for the same instrument."""
    basis = np.kron(np.eye(2), n)
    omega = np.linalg.inv(basis.T @ np.linalg.solve(cov, basis))
    u, v = [np.array([math.sin(t), math.cos(t)]) for t in (lo, hi)]
    p = -(np.outer(u, v) + np.outer(v, u))/2
    offset = 2*abs(strength)/np.linalg.eigvalsh(omega)[0]
    scatter = offset*omega + strength*np.kron(p, np.outer(direction, direction))
    columns = basis @ np.linalg.cholesky(scatter)
    rows = [Reading(*np.split(y, 2), cov, n) for y in columns.T]
    return rows, offset*n.shape[1], omega


@pytest.mark.parametrize("x,y", [(0., np.inf), (0., 1.), (.2, 4.), (2., np.inf)])
@pytest.mark.parametrize("rank", [1, 2, 3])
def test_tie_can_be_made_a_best_tie_by_adding_independent_rows(x, y, rank):
    cov, n = _design(rank)
    lo, hi = math.atan(x), math.atan(y)
    e, other = np.eye(rank)[[0, -1]]
    # The first record has equal endpoint costs, strictly worse than its interior.
    raw, base, omega = _witness(cov, n, lo, hi, other, -1.)
    # Bound the needed multiplier for a different spatial direction.
    weight = 2*np.linalg.cond(omega)
    extra, shift, _ = _witness(cov, n, lo, hi, e, weight)
    t = np.linspace(lo, hi, 61)
    costs = Curve(raw, scale=1.).at_angle(t)
    d = np.stack([np.kron([math.cos(a), -math.sin(a)], np.eye(rank)) for a in t])
    w = np.linalg.inv(d @ omega @ d.transpose(0, 2, 1))
    bump = np.sin(t-lo)*np.sin(hi-t)
    np.testing.assert_allclose(costs, base - bump*w[:, -1, -1], atol=1e-11)
    assert np.all(costs[1:-1] < base)
    for rows, constant in [(extra, shift), (raw+extra, base+shift)]:
        v = Curve(rows, scale=1.).at_angle(t)
        np.testing.assert_allclose(v[[0, -1]], constant, atol=2e-11)
        assert np.all(v[1:-1] > constant)
        # In the source coordinates these two minima are 0 and infinity.
        inverse = np.linalg.inv(_standards(x, y))
        transformed = Curve([_change(row, inverse) for row in rows])
        np.testing.assert_allclose(transformed([0., np.inf]), constant, atol=2e-10)
        assert transformed(1.) > constant


@pytest.mark.parametrize("x,y", [(.2, .7), (.2, 5.), (1.5, 4.)])
def test_one_ordinary_standard_can_center_a_pair_for_swap(x, y):
    # Make the measured direction the angular bisector of the two candidates.
    mid = (math.atan(x)+math.atan(y))/2
    row = isotropic([math.sin(mid)], [math.cos(mid)], 1., 1.)
    if x*y > 1:
        row = _change(row, np.array([[0., 1.], [1., 0.]]))
        x, y = 1/y, 1/x
    add = (1-x*y)/(x+y)
    out = _change(row, _standards(add, math.inf))
    ratio = math.hypot(1., add)
    assert (x+add)*(y+add) == pytest.approx(ratio**2)
    assert out.force[0]/ratio == pytest.approx(out.acceleration[0])
    np.testing.assert_allclose(Curve([row])([x, y]), Curve([out])([x+add, y+add]))
    assert Curve([row])(x) == pytest.approx(Curve([row])(y))


def test_equal_differences_can_be_cancelled_by_the_same_block():
    cov, n = _design(2)
    x, y = .25, 3.
    def delta(rows):
        a, b = Curve(rows)([x, y])
        return a-b
    def exact(mass, amount):
        row = Reading(mass*n[:, 0], n[:, 0], cov, n)
        scale = math.sqrt(amount/abs(delta([row])))
        return [Reading(row.force*scale, row.acceleration*scale, cov, n)]
    a = exact(y, 7.)
    b = exact(y, 10.) + exact(x, 3.)
    h = exact(x, 7.)
    assert delta(a+h) == pytest.approx(0., abs=1e-12)
    assert delta(b+h) == pytest.approx(0., abs=1e-12)
    assert delta(a+b+h) == pytest.approx(7.)


@pytest.mark.parametrize("rank", [1, 3])
def test_two_independent_cost_differences_on_three_candidates(rank):
    cov, n = _design(rank)
    masses = [.2, 1.3, 5.]
    # A tie on each adjacent pair leaves a nonzero contrast on the other.
    vectors = []
    for x, y in zip(masses, masses[1:]):
        rows, _, _ = _witness(cov, n, math.atan(x), math.atan(y), np.eye(rank)[0], 1.)
        vectors.append(np.diff(Curve(rows)(masses)))
    np.testing.assert_allclose(np.diag(vectors), 0., atol=1e-11)
    assert abs(np.linalg.det(vectors)) > 1e-4


def test_t90_weight_splits_two_restricted_minima_in_the_larger_experiment():
    mid, half, lam = math.pi/6, math.pi/12, .7
    a, b = mid-half, mid+half
    row = isotropic([math.cos(mid)], [-math.sin(mid)], 1., 1.)
    matrix = _standards(math.tan(a), math.tan(b))
    source = Curve([_change(row, np.linalg.inv(matrix))])
    np.testing.assert_allclose(source([0., math.inf]), math.cos(half)**2)
    assert source(1.) > source(0.)
    gap = quad(lambda t: -math.sin(2*(t-mid))*(1+lam*math.sin(2*t)), a, b)[0]
    assert gap == pytest.approx(-lam*math.cos(2*mid)*(half-math.sin(4*half)/4))
    assert gap == pytest.approx(-.01585256290)


def test_numerical_neutrality_is_stronger_than_preserving_the_winner():
    def differences(rows):
        k = Curve([isotropic([f], [a], 1., 1.) for f, a in rows])
        gram = np.asarray(rows).T @ rows
        gap = np.diff(np.linalg.eigvalsh(gram))[0]
        raw = k(.5)-k(2.)
        return raw, raw*gap**2
    np.testing.assert_allclose(differences([(1., 1.)]), 0., atol=1e-14)
    np.testing.assert_allclose(differences([(2., 1.)]), [1.8, 45.])
    np.testing.assert_allclose(differences([(2., 1.), (1., 1.)]), [1.8, 81.])


def test_two_exact_conditional_orderings_can_disagree_at_95_percent():
    # Unit mass, 3D. U is fixed by conditioning, V orthogonal to it.
    u = np.array([10., 0., 0.])
    v = np.array([0., math.sqrt(109), 0.])
    row = isotropic((u+v)/math.sqrt(2), (u-v)/math.sqrt(2), 1., 1.)
    k = Curve([row])
    rise = k(1.) - min(k(0.), k(math.inf))
    assert rise == pytest.approx(4.5)
    assert p_value([row], 1.) == pytest.approx(.03569721, abs=2e-7)
    raw_upper = chi2.sf(16, 3) + 2*norm.sf(math.sqrt(rise*(1+(rise-16)/100)))
    rival_lower = 2*norm.sf(1) - chi2.sf(16, 3)
    assert (109-100)**2 * rise < (100-16)**2
    assert raw_upper < .048 < .05 < .316 < rival_lower


@pytest.mark.parametrize("dimension", [1, 3])
def test_two_standard_histories_same_output_different_conditional_tails(dimension):
    # The E12 pair of maps, evaluated on a new interior case.
    p = np.array([[2., 1.], [1., 1.]])
    q = np.array([[1., 2.], [.2, 1.4]])
    e = np.eye(dimension)[0]
    a = isotropic(1.9*e, 10*e, 1., 1.)
    b = isotropic(7.52*e, 6.86*e, 1., 1.)
    x, y = .01, 304/397
    left, right = _change(a, q), _change(b, p)
    for attr in ("force", "acceleration", "cov"):
        np.testing.assert_allclose(getattr(left, attr), getattr(right, attr))
    assert _map_mass(q, x) == pytest.approx(_map_mass(p, y))
    assert Curve([a])(x) == pytest.approx(Curve([b])(y))
    assert p_value([a], x) < .05 < p_value([b], y)
    if dimension == 1:
        t = (1.9-10*x)/math.hypot(1, x)
        assert p_value([a], x) == pytest.approx(norm.sf(t))
        assert p_value([b], y) == pytest.approx(2*norm.sf(t))


@pytest.mark.parametrize("force", [1., 3.])
def test_a_nonstationary_candidate_wins_on_one_side(force):
    # At m=2, each of these records makes 2 a best endpoint in a smaller domain.
    row = isotropic([force], [1.], 1., 1.)
    lo, hi, end = (2., 4., 0.) if force == 1. else (1., 2., math.inf)
    source = _change(row, np.linalg.inv(_standards(lo, hi)))
    cost = Curve([source])
    assert cost(end) == pytest.approx(Curve([row])(2.))
    assert np.all(cost([.1, 1., 10.]) > cost(end))
