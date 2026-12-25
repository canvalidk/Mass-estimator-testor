"""`met/equation.py`: every equation gives its own code's answer in one shape, and the batch rules are the equations.

Claude's, 25 Dec 2026. A newly registered equation is asked the first two questions here without a new test.
"""
import math

import numpy as np
import pytest

from met.equation import CLOSE, EQUATIONS, FEW, HALF_PI, ROUGH, AtMass, Equation, Statement, register
from met.ours34 import Reading, isotropic

SF, SA = 0.8, 0.4
# A scene on which the lines part from one another; LEAST is its curve's least.
SERIES = [([-1.7, -4.8, 3.3], [-0.9, -2.1, 2.7]), ([-1.5, -6.6, -2.8], [-0.6, -1.9, -0.9]),
          ([0.4, -4.5, -0.7], [0.0, -3.5, -0.6])]
LEAST = 15.7884781204
GIVEN = {"c": 2.0, "nu_eff": 10.0}
STATED = [e for e in EQUATIONS.values() if e.states]


def _given(equation, **changed):
    return {k: {**GIVEN, **changed}[k] for k in equation.declared}


@pytest.fixture(scope="module")
def stated():
    """Each equation's statement on SERIES, computed once for the module."""
    kept = {}

    def ask(equation):
        if equation.name not in kept:
            kept[equation.name] = equation.state([isotropic(F, a, SF, SA) for F, a in SERIES], **_given(equation))
        return kept[equation.name]
    return ask


@pytest.mark.parametrize("equation", STATED, ids=lambda e: e.name)
def test_a_statement_has_the_declared_shape(equation, stated):
    s = stated(equation)
    edges = [x for pair in s.intervals for x in pair]
    assert edges == sorted(edges) and 0.0 <= edges[0] and s.level == 0.95
    assert s.point_is_convention or s.holds(s.point)
    assert s.leftover is None or s.leftover == pytest.approx(LEAST, abs=1e-6)
    assert s.count is None or 8.5 < s.count <= 9.0


def test_no_two_lines_give_one_answer(stated):
    """So an entry wired to another line's code is seen. On one body ours37b is ours37a, by its own header; on this
    scene ours37c is ours37d, and they part where the leftover is small, because ours37c has a floor under its cut."""
    answers = [(stated(e).intervals, stated(e).point) for e in STATED if e.name not in ("ours37b", "ours37c")]
    assert len(set(answers)) == len(answers)
    (c,), (d,) = (EQUATIONS[name].state([isotropic([4.0, 0.1, 0.0], [2.0, 0.0, 0.1], SF, SA)]).intervals
                  for name in ("ours37c", "ours37d"))
    assert (c, d) == (pytest.approx((1.10320, 3.61779), abs=1e-4), pytest.approx((1.56640, 2.54869), abs=1e-4))


@pytest.mark.parametrize("equation", STATED, ids=lambda e: e.name)
def test_units_turned_axes_order_and_the_swap_change_only_the_label(equation, stated):
    """L3, L16, L25 and L4 in one question, so that it costs one more statement: other units, axes turned, the
    readings in the other order, and force exchanged with acceleration, so that a mass m is read as 1 / m."""
    turn = np.linalg.qr(np.array([[1.0, 2.0, 0.5], [0.3, 1.0, -2.0], [1.5, -0.4, 1.0]]))[0]
    f, x = 3.0, 0.5                                          # new units of force and of acceleration
    moved = [isotropic((x * turn @ a).tolist(), (f * turn @ F).tolist(), x * SA, f * SF) for F, a in reversed(SERIES)]
    there, here = equation.state(moved, **_given(equation, c=x / (f * GIVEN["c"]))), stated(equation)
    back = [(x / (f * hi), x / (f * lo)) for lo, hi in reversed(there.intervals)]
    assert np.array(back) == pytest.approx(np.array(here.intervals), rel=1e-6)
    assert x / (f * there.point) == pytest.approx(here.point, rel=1e-6)


def test_each_entry_is_its_own_code(stated):
    """The names are mapped by hand, so check two of each line against the functions themselves."""
    from met.full import isotropic as full, ours30
    from met.ours33 import ours33
    from met.ours37e import ours37e
    from met.ours36 import ours36
    sets, laws = [isotropic(F, a, SF, SA) for F, a in SERIES], [full(F, a, SF, SA) for F, a in SERIES]
    for name, r in (("ours37e", ours37e(sets)), ("ours36", ours36(sets))):
        s = stated(EQUATIONS[name])
        assert (list(s.intervals), s.point, s.leftover) == (r["intervals"], r["point"], r["k_min"])
    assert stated(EQUATIONS["ours37e"]).count == 9
    for name, r in (("ours30", ours30(laws, 2.0)), ("ours33", ours33(laws, 2.0, 10.0))):
        assert (stated(EQUATIONS[name]).intervals, stated(EQUATIONS[name]).point) == ((r["interval"],), r["median"])


def test_one_candidate_asked_alone_gets_the_answer_of_the_set(stated):
    """ours37e has its own code for one mass; ours33 has none and its set is asked."""
    readings = [isotropic(F, a, SF, SA) for F, a in SERIES]
    for name in ("ours37e", "ours33"):
        equation = EQUATIONS[name]
        (lo, hi), = stated(equation).intervals
        asked = [equation.holds(readings, m, **_given(equation)) for m in (lo * 0.9999, lo * 1.0001, hi * 0.9999, hi * 1.0001)]
        assert asked == [False, True, True, False]
    (lo, hi), = EQUATIONS["ours37e"].state(readings, 0.8).intervals
    asked = [EQUATIONS["ours37e"].holds(readings, m, 0.8) for m in (lo * 0.9999, lo * 1.0001, hi * 0.9999, hi * 1.0001)]
    assert asked == [False, True, True, False]


def test_a_set_holds_its_ends_and_a_tie_is_marked(monkeypatch):
    s = Statement(((0.0, 0.0), (2.0, math.inf)), 0.0, False, None, None, 0.95)
    assert [s.holds(m) for m in (0.0, 1.0, 2.0, math.inf)] == [True, False, True, True]
    import met.cut_given_leftover as probe                      # its own scan is not in question here, and takes a second
    monkeypatch.setattr(probe, "quote_given_leftover", lambda *a, **k: {
        "intervals": [(0.0, math.inf)], "best_mass": 0.0, "leftover": 1.0, "count": 3})
    for name in ("ours37e", "leftover_held"):
        opposed = [EQUATIONS[name].state([isotropic([1.0, 0, 0], [a, 0, 0], 1.0, 1.0)]) for a in (-1.0, -2.0)]
        assert [s.point_is_convention for s in opposed] == [True, False]
        nothing = EQUATIONS[name].state([])
        assert (nothing.intervals, nothing.point, nothing.point_is_convention) == (((0.0, math.inf),), 1.0, True)


def test_a_law_line_is_given_the_directions_that_were_measured():
    from met.full import Reading as Full, ours30
    r = Reading([4.0, 0.3, 0.0], [2.0, 0.0, 0.1], np.diag([0.64] * 3 + [0.16] * 3).tolist(), [[1.0], [0.0], [0.0]])
    direct = ours30([Full(r.force, r.acceleration, r.cov, r.subspace, r.window)], 2.0)
    assert EQUATIONS["ours30"].state([r], c=2.0).intervals == (tuple(direct["interval"]),)


def test_what_an_equation_is_not_given_or_cannot_do_is_refused():
    one = [isotropic(*SERIES[0], SF, SA)]
    for name, given in (("ours33", {}), ("ours33", {"c": 1.0}), ("ours37e", {"c": 1.0})):
        with pytest.raises(ValueError, match="declared inputs"):
            EQUATIONS[name].state(one, **given)
    with pytest.raises(ValueError, match="95% interval only"):
        EQUATIONS["ours30"].state(one, level=0.9, c=1.0)
    with pytest.raises(ValueError, match="cannot be asked"):
        EQUATIONS["student"].state(one)
    with pytest.raises(ValueError, match="strictly between"):
        EQUATIONS["ours37e"].state(one, level=95)
    with pytest.raises(ValueError, match="already registered"):
        register(Equation("ours37e", "a second one"))
    tilted = np.diag([1.0] * 6)
    tilted[0, 3] = tilted[3, 0] = 0.5
    for outside in ([*one, isotropic(*SERIES[1], 2 * SF, SA)], [Reading(*SERIES[0], tilted.tolist())],
                    [isotropic(*SERIES[0], SF, SA, subspace=[[1.0], [0.0], [0.0]])]):
        with pytest.raises(ValueError, match="T116's scope"):
            EQUATIONS["leftover_held"].state(outside)
    with pytest.raises(ValueError, match="single component"):
        EQUATIONS["leftover_held"].state([isotropic([4.0], [2.0], SF, SA), isotropic([0.0], [0.0], SF, SA)])
    with pytest.raises(ValueError, match="single component"):
        EQUATIONS["leftover_held"].pooled(_batch(1, 0.8, 3.0, 5), 0.05)


def test_a_set_the_probes_scan_steps_over_is_refused_and_not_called_empty(monkeypatch):
    import met.cut_given_leftover as probe
    monkeypatch.setattr(probe, "quote_given_leftover", lambda *a, **k: {
        "intervals": [], "best_mass": 0.3, "leftover": 1.0, "count": 3})
    with pytest.raises(ValueError, match="stepped over"):
        EQUATIONS["leftover_held"].state([isotropic([900.0, 0, 0], [3000.0, 0, 0], 1.0, 1.0)])


def _batch(n, angle, push, size, seed=0):
    """Series at a candidate `angle` whose true mass is a little way off, so that the rises fall about the mark."""
    rng = np.random.default_rng([seed, n, int(push)])
    off = min(2.0, 0.5 * push) * rng.random(size)
    u, v = push + rng.normal(size=size), off + rng.normal(size=size)
    along, rest = u * u, rng.chisquare(n - 1, size) if n > 1 else 0.0
    return AtMass(angle, along, v * v + rest, v * u, n)


@pytest.mark.parametrize("n", [1, 3, 9, 300])
def test_the_quick_ours37e_decides_as_the_exact_one(n):
    """Including next to the ends of the masses, where the mark is not monotone in the energy along the line."""
    from met.ours37e_clr import clr_keeps_arc_many
    for angle, alpha in ((0.0, 0.05), (1e-3, 0.05), (0.05, 0.05), (0.8, 0.2), (HALF_PI, 0.05)):
        # One batch with every push in it: this is harder on the shortcut than a cell, which has one.
        parts = [_batch(n, angle, push, FEW // 4 + 1, seed=2) for push in (0.0, 2.0, 20.0, 1000.0)]
        at = AtMass(angle, *(np.concatenate([getattr(p, k) for p in parts]) for k in ("along", "cost", "cross")), n)
        exact = clr_keeps_arc_many(at.rise, at.along, angle, HALF_PI, n, alpha)
        assert 0.02 < exact.mean() < 0.999
        assert np.array_equal(EQUATIONS["ours37e"].pooled(at, alpha), exact)


@pytest.mark.parametrize("n, angle, push", [(1, 0.35, 4.0), (1, 0.27, 5.5), (2, 1.0, 3.0), (3, 0.3, 3.0)])
def test_the_quick_ours37e_is_exact_at_the_mark_where_the_mark_dips(n, angle, push):
    """Rises put a hair on either side of their own marks, for the weakest and strongest series of the batch and some
    between: a mark outside the band the shortcut trusts is then a wrong decision. The first version failed this."""
    from met.ours37e_clr import exact_clr_p_arc_many
    at = _batch(n, angle, push, 2 * FEW, seed=3)
    some = np.argsort(at.along)[np.r_[0:60, 60:2 * FEW - 20:200, -20:0]]
    lo, hi = np.zeros(some.size), np.full(some.size, 12.0)
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        kept = exact_clr_p_arc_many(mid, at.along[some], angle, HALF_PI, n) > 0.05
        lo, hi = np.where(kept, mid, lo), np.where(kept, hi, mid)
    for side in (-1e-6, 1e-6):
        at.rise[some] = lo + side
        assert np.all(EQUATIONS["ours37e"].pooled(at, 0.05)[some] == (side < 0))


def test_the_quick_ours37e_seldom_needs_the_exact_code(monkeypatch):
    """What makes it quick, counted and not timed."""
    import met.ours37e_clr as clr
    asked = []
    for name in ("clr_keeps_arc_many", "exact_clr_p_arc_many"):
        monkeypatch.setattr(clr, name, lambda rise, *a, f=getattr(clr, name): (asked.append(rise.size), f(rise, *a))[1])
    EQUATIONS["ours37e"].pooled(_batch(9, 0.8, 5.0, 10_000), 0.05)
    assert sum(asked) < 1700


def test_the_first_look_at_leftover_held_is_far_inside_its_margin():
    """n = 300 is the largest count that takes a first look, and the hardest; 0.05 is the hardest angle found."""
    from met.cut_given_leftover import tail_given_leftover
    for angle in (1e-3, 0.05, 0.8):
        for push in (0.0, 5.0, 300.0):
            at = _batch(300, angle, push, 60)
            rough, full = (tail_given_leftover(at.along, at.cross, at.cost, angle, 300, nodes=k) for k in (ROUGH, 96))
            assert np.abs(rough - full).max() < CLOSE / 10


@pytest.mark.parametrize("n", [300, 6000])
def test_a_close_call_on_leftover_held_is_decided_at_full_resolution(n):
    """Set the level a hair either side of a series' full tail, on the series where the first look is furthest off."""
    from met.cut_given_leftover import tail_given_leftover
    at = _batch(n, 1e-3, 0.0, 60)
    rough, full = (tail_given_leftover(at.along, at.cross, at.cost, 1e-3, n, nodes=k) for k in (ROUGH, 96))
    i = np.argmax(np.abs(rough - full))
    assert [EQUATIONS["leftover_held"].pooled(at, full[i] * f)[i] for f in (1 - 1e-9, 1 + 1e-9)] == [True, False]


@pytest.mark.parametrize("angle", [0.0, 0.3, 1.5, HALF_PI])
def test_the_rise_is_the_cost_less_the_curves_least(angle):
    at = _batch(3, angle, 1.0, 200)
    at.cross[::2] *= -1
    A, B, C = at.ends                                       # the costs of zero and of infinite mass, and F.a
    phi = np.linspace(0.0, HALF_PI, 20001)[:, None]
    curve = A * np.cos(phi) ** 2 - 2.0 * C * np.sin(phi) * np.cos(phi) + B * np.sin(phi) ** 2
    assert at.cost - curve.min(axis=0) == pytest.approx(at.rise, abs=1e-6 * (A + B).max())
    assert at.leftover == pytest.approx(curve.min(axis=0), abs=1e-6 * (A + B).max())


def test_a_small_rise_beside_a_strong_push_keeps_its_digits():
    assert AtMass(0.8, np.array([1e16]), np.array([3.0]), np.array([1.2e8]), 3).rise == pytest.approx(1.44, rel=1e-9)


def test_on_one_component_a_leftover_is_exactly_zero_or_the_smaller_square():
    at = _batch(1, 0.8, 2.0, 500)
    A, B, C = at.ends
    assert np.all(at.leftover[C > 0] == 0.0) and np.array_equal(at.leftover[C < 0], np.minimum(A, B)[C < 0])
