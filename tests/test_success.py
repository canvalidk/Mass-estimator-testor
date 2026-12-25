"""`met/success.py`: the draws are the world they claim to be, and the scores find what is known to be there.

Claude's, 25 Dec 2026. The records the scores are held against are T88's and T116's (`tools/success_test.py`,
`tools/level_by_leftover.py`), each drawn there with other streams.
"""
from dataclasses import replace
import json
import math
import os
import pickle

import numpy as np
import pytest
from scipy.special import chdtr
from scipy.stats import ks_2samp

import met.success
from met.equation import EQUATIONS
from met.success import BLOCK, Drawn, OneBody, agree, grid, score, verdict

WORLDS = [OneBody(1, 1, 1.0, 2.0), OneBody(1, 3, 0.2, 0.0), OneBody(4, 2, 0.0, 3.0), OneBody(3, 3, math.inf, 30.0)]


@pytest.mark.parametrize("world", WORLDS)
def test_the_readings_add_up_to_the_sums(world):
    """Every rule sees one set of series, whether it reads the sums or the readings."""
    drawn = Drawn(world, BLOCK + 50, seed=1)
    for b, part in ((0, slice(0, BLOCK)), (1, slice(BLOCK, None))):
        F, a = drawn.readings(b)
        A, B, C = drawn.at(0.7).ends
        for x, y, s in ((F, F, A), (a, a, B), (F, a, C)):
            assert np.einsum("ijk,ijk->i", x, y) == pytest.approx(s[part], rel=1e-9, abs=1e-9)
        d = world.dimension
        count = d * chdtr(2 * d, (F * F + a * a).sum(axis=2)).sum(axis=1)
        assert drawn.at(0.7).take(part).smooth_count() == pytest.approx(count, rel=1e-9)


@pytest.mark.parametrize("world", WORLDS)
def test_the_readings_are_a_true_pair_plus_independent_unit_noise(world):
    """Take the true signal off and what is left is standard normal, component by component and uncorrelated."""
    drawn = Drawn(world, BLOCK, seed=2)
    F, a = drawn.readings()
    noise = np.concatenate([F, a], axis=2).reshape(BLOCK, -1)
    line = drawn._stream(2).standard_normal((world.readings, world.dimension))
    line /= np.linalg.norm(line, axis=1, keepdims=True) * math.sqrt(world.readings) / world.push if world.push else np.inf
    angle = math.atan(world.mass)
    noise = noise - np.concatenate([math.sin(angle) * line, math.cos(angle) * line], axis=1).ravel()
    second = noise.T @ noise / BLOCK
    assert np.abs(noise.mean(axis=0)).max() < 4.5 / math.sqrt(BLOCK)
    assert np.abs(second - np.eye(len(second))).max() < 4.5 * math.sqrt(2 / BLOCK)
    assert np.mean(noise ** 4, axis=0) == pytest.approx(3.0, abs=4.5 * math.sqrt(96 / BLOCK))


def test_the_sums_have_the_law_of_the_recorded_tools_draws():
    from tools.success_test import draw, read
    world = OneBody(2, 3, 0.5, 3.0)
    old = read(*draw(np.random.default_rng(3), BLOCK, 2, 3, math.atan(0.5), 3.0))
    at = Drawn(world, BLOCK, seed=3).at(0.5)
    A, B, C = at.ends
    for ours, theirs in ((A, old.A), (B, old.B), (C, old.C), (at.leftover, old.least), (at.smooth_count(), old.count)):
        assert ks_2samp(ours, theirs).pvalue > 1e-3


def test_a_cells_series_depend_on_its_seed_and_its_world_only():
    world = OneBody(2, 3, 1.0, 2.0)
    short, long = Drawn(world, 100, 7).at(1.0), Drawn(world, BLOCK + 9, 7).at(1.0)
    assert np.array_equal(short.cost, long.cost[:100])
    assert not np.any(long.cost[:9] == long.cost[BLOCK:])
    assert np.array_equal(Drawn(world, 100, 7).readings()[0], Drawn(world, BLOCK + 9, 7).readings()[0][:100])
    for other in (OneBody(2, 3, 1.0, 2.5), OneBody(2, 3, 1.5, 2.0)):
        assert not np.array_equal(short.cost, Drawn(other, 100, 7).at(other.mass).cost)
    assert not np.array_equal(short.cost, Drawn(world, 100, 8).at(1.0).cost)
    assert not np.array_equal(short.cost, Drawn(OneBody(3, 2, 1.0, 2.0), 100, 7).at(1.0).cost)
    alone = score(["ours37e"], world, 3000, 7)
    beside = grid(["fixed", "ours37d", "ours37e"], [OneBody(1), world], 3000, 7)[1]
    assert alone["rules"]["ours37e"] == beside["rules"]["ours37e"]
    json.dumps(beside)


def test_workers_change_nothing(monkeypatch):
    """What `grid` hands to its workers, without the two seconds it takes to start them. The next test starts them."""
    seen = []

    class Pool:
        def __init__(self, workers, mp_context):
            seen.append((workers, mp_context.get_start_method(), os.environ["OMP_NUM_THREADS"]))
        __enter__, __exit__ = lambda self: self, lambda self, *a: None

        def map(self, ask, worlds):
            return map(pickle.loads(pickle.dumps(ask)), pickle.loads(pickle.dumps(worlds)))
    monkeypatch.setattr(met.success, "ProcessPoolExecutor", Pool)
    monkeypatch.setenv("OMP_NUM_THREADS", "7")
    monkeypatch.delenv("MKL_NUM_THREADS", raising=False)
    before, worlds = dict(os.environ), [OneBody(1, push=p) for p in (0.0, 3.0)]
    options = dict(level=0.8, parts=2, false=(2.0,))
    assert grid(["ours37e"], worlds, 500, 1, workers=2, **options) == [score(["ours37e"], w, 500, 1, **options) for w in worlds]
    assert seen == [(2, "spawn", "1")] and dict(os.environ) == before


@pytest.mark.slow
@pytest.mark.skipif(not os.environ.get("MET_SLOW"), reason="starts two processes")
def test_real_workers_change_nothing():
    worlds = [OneBody(1, push=p) for p in (0.0, 3.0)]
    assert grid(["ours37e"], worlds, 500, 1, workers=2) == grid(["ours37e"], worlds, 500, 1)


def test_the_key_of_a_cell_is_the_repos():
    from met.world import cell_key
    cell = {"world": "one body", "mass": math.inf, "push": 0.5}
    assert met.success._cell_key(cell) == cell_key(cell)


def test_the_two_rules_the_work_is_on_are_at_the_level_from_rest_to_a_strong_push():
    for world, level in ((OneBody(1, push=0.0), 0.95), (OneBody(3, mass=0.2, push=3.0), 0.8), (OneBody(3, push=30.0), 0.95)):
        got = score(["ours37e", "leftover_held"], world, 4000, seed=11, level=level)["rules"]
        assert [r["verdict"] for r in got.values()] == ["at", "at"]


def test_a_rule_off_the_level_is_caught_on_the_right_side():
    """40,000 series, two 3D readings. At push 0.5 `fixed` 0.780 and `student` 0.802 (`tests/test_success_test.py`),
    ours37d 0.9997; at push 10 ours37c 0.994 and ours37d 0.987 (T88 (3), (4))."""
    weak = score(["fixed", "student", "ours37d"], OneBody(2, push=0.5), 4000, seed=12)["rules"]
    middling = score(["ours37c", "ours37d"], OneBody(2, push=10.0), 4000, seed=13)["rules"]
    for got, record, side in ((weak["fixed"], 0.780, "under"), (weak["student"], 0.802, "under"),
                              (weak["ours37d"], 0.9997, "over"), (middling["ours37c"], 0.994, "over"),
                              (middling["ours37d"], 0.987, "over")):
        assert got["verdict"] == side
        assert got["share"] == pytest.approx(record, abs=4 * math.sqrt(record * (1 - record) / 4000) + 1e-3)


def test_by_size_of_leftover_ours37e_is_off_the_level_at_a_weak_push_and_the_leftover_held_is_not():
    """T116's first row, 10,000 series: ours37e keeps 98.6, 96.6 and 88.8 percent, the probe 95.1, 94.5 and 95.2."""
    got = score(["ours37e", "leftover_held"], OneBody(1, push=0.0), 10_000, seed=14)
    shares = [p["share"] for p in got["rules"]["ours37e"]["by_leftover"]]
    assert shares == pytest.approx([0.986, 0.966, 0.888], abs=0.02)
    assert [p["verdict"] for p in got["rules"]["leftover_held"]["by_leftover"]] == ["at", "at", "at"]
    assert got["differ"]["ours37e / leftover_held"] == pytest.approx(0.041, abs=0.01)


def test_a_false_mass_is_dropped_as_often_as_recorded():
    """T116, one reading, mass tan 0.2, push 6: ours37e drops twice the mass in 19.0 percent of series, half in 13.1."""
    m = math.tan(0.2)
    got = score(["ours37e", "ours37d"], OneBody(1, mass=m, push=6.0), 4000, seed=15, false=(2 * m, m / 2))["rules"]
    assert list(got["ours37e"]["drops"].values()) == pytest.approx([0.190, 0.131], abs=0.025)
    assert got["ours37d"]["drops"][2 * m] < 0.5 * got["ours37e"]["drops"][2 * m]


def test_series_with_one_leftover_stay_in_one_group():
    """One 1D reading at a strong push: every leftover is zero, so there is one group, and it is at the level."""
    groups = score(["ours37e"], OneBody(1, 1, push=30.0), 4000, seed=16, parts=5)["rules"]["ours37e"]["by_leftover"]
    assert [(p["series"], p["verdict"]) for p in groups if p["series"]] == [(4000, "at")]


@pytest.mark.parametrize("name, series", [("ours37e", 10), ("leftover_held", 1), ("ours37d", 2), ("ours37c", 1)])
def test_the_batch_rule_is_the_equation_at_the_edges_of_its_set(name, series):
    for world, level in ((OneBody(1, mass=0.2, push=2.0), 0.95), (OneBody(2, push=6.0), 0.8)):
        assert agree(name, world, series, seed=21, level=level) == []


def test_agree_finds_a_batch_rule_that_is_slightly_wrong(monkeypatch):
    """A few series are enough, because the edges are where it asks. Each wrong rule is wrong in one way."""
    right, levels = EQUATIONS["ours37e"], []

    def found(pooled, world=OneBody(2, push=6.0), states=right.states):
        monkeypatch.setitem(EQUATIONS, "ours37e", replace(right, pooled=pooled, states=states))
        return len(agree("ours37e", world, 5, seed=21))
    assert found(right.pooled) == 0
    assert found(lambda at, alpha: right.pooled(at, 0.051)) == 10                               # cut at 94.9%
    assert found(lambda at, alpha: right.pooled(at, alpha) & (at.rise > 1e-9)) == 5             # drops the best mass
    assert found(lambda at, alpha: right.pooled(at, alpha) & (at.rise.size < 1000)) == 5        # wrong in a full batch
    assert found(lambda at, alpha: at.rise < 1e-9, OneBody(1, push=0.0)) >= 15                  # where the set has no edge

    def states(readings, level):
        levels.append(level)
        return right.states(readings, level)
    monkeypatch.setitem(EQUATIONS, "ours37e", replace(right, states=states, pooled=lambda at, alpha: (
        levels.append(1 - alpha), right.pooled(at, alpha))[1]))
    agree("ours37e", OneBody(2, push=6.0), 1, seed=21, level=0.7)
    assert levels == pytest.approx([0.7] * len(levels))


def test_the_verdict_and_the_refusals():
    assert [verdict(x, 40_000) for x in (0.9467, 0.9468, 0.9532, 0.9533)] == ["under", "at", "at", "over"]
    assert [verdict(1.0, 170), verdict(0.0, 170), verdict(1.0, 172)] == ["too few", "under", "over"]
    for bad in (dict(readings=0), dict(readings=1, dimension=4), dict(readings=1, mass=-1.0), dict(readings=1, push=2e7)):
        with pytest.raises(ValueError):
            OneBody(**bad)
    with pytest.raises(ValueError, match="no batch rule"):
        score(["ours30"], OneBody(1), 10, 1)
    with pytest.raises(ValueError, match="not a false one"):
        score(["ours37e"], OneBody(1), 10, 1, false=(1.0,))
