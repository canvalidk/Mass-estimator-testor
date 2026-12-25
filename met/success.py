"""One harness for the success test (GOAL.md section 0, standing rule 9; R-2026-12-02-3, -4, -5; R-2026-12-18-1).

Pick a true mass and a push, draw the errors from the declared sigmas, and ask once of each series whether the true
mass is in the kept set. Success is that share equal to the stated level, neither under nor over, at every push, and
in the series of each size of leftover. Written by Claude, 25 Dec 2026, at Can's word, beside `tools/success_test.py`,
which keeps the recorded tables; this file's draws are its own, so its digits differ from theirs by sampling error.

    from met.success import OneBody, grid, score
    score(["ours37e", "leftover_held"], OneBody(readings=3, push=5.0), series=10_000, seed=1)
    grid(["ours37e"], [OneBody(n, push=p) for n in (1, 3) for p in (0, 5, 30)], 40_000, seed=1, workers=8)

The world and the rule are kept apart (DESIGN.md). A rule is handed a batch of series as seen at a candidate mass. It
is not told which candidate is the true one. A body at rest is push 0, a cell like any other.

Why it is quick. On one instrument a series is, for every rule here, three sums and a count (T91), and the law of the
sums needs four random numbers however many readings there are. So sums are drawn, and readings are made only for a
rule that asks for them. Those readings add up to the same sums, so every rule still sees the same series.

Draws. Each block of series has its own stream, named by the seed, the world and the block. So a cell's numbers do not
depend on its place in a grid, on the other rules scored, or on the number of workers, and a short run is the start of
a long one.
"""
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict, dataclass
from functools import cached_property, partial
import hashlib
import json
import math
import multiprocessing
import os

import numpy as np

from .equation import EQUATIONS, FEW, HALF_PI, AtMass

BLOCK = 4096
_SUMS, _READINGS, _DIRECTIONS = 0, 1, 2


@dataclass(frozen=True)
class OneBody:
    """T88's world: one body on one instrument, in noise units, so every component of every reading has unit noise."""
    readings: int
    dimension: int = 3
    mass: float = 1.0           # in noise units, sigma_F / sigma_a; 0 and inf are allowed
    push: float = 0.0           # the length of the true signal, shared equally by the readings; 0 is a body at rest

    def __post_init__(self):
        if type(self.readings) is not int or self.readings < 1 or self.dimension not in (1, 2, 3):
            raise ValueError("a world has at least one reading, in 1, 2 or 3 dimensions")
        if not self.mass >= 0 or not 0 <= self.push <= 1e7:
            raise ValueError("the mass is in [0, inf] and the push in [0, 1e7]: the square of a longer one loses the noise")

    @property
    def n(self):
        return self.readings * self.dimension


def _cell_key(cell):
    """`met.world.cell_key`, written out here because importing `met.world` loads SciPy's interpolation and optimizers,
    0.2 s in every process. One copy should go when existing files may be edited."""
    return int(hashlib.sha256(json.dumps(cell, sort_keys=True, default=float).encode()).hexdigest()[:15], 16)


class Drawn:
    """The first `series` series of a world under a seed."""

    def __init__(self, world, series, seed):
        if type(series) is not int or series < 1:
            raise ValueError("series is a positive integer")
        self.world, self.series, self._seed = world, series, seed
        self._key = _cell_key({"world": "one body", **{k: float(v) for k, v in asdict(world).items()}})
        # Split the stacked series at the true mass: U along its line, V off it. U is the push plus noise, V is noise.
        # One component of U lies along the push and one component of V along U; the rest enter by their length only.
        self._u, self._v, self._uu, self._vv = np.concatenate(
            [self._block(b)[:, :self._size(b)] for b in range(-(-series // BLOCK))], axis=1)

    def _size(self, b):
        return min(BLOCK, self.series - b * BLOCK)

    def _stream(self, purpose, b=0):
        return np.random.default_rng(np.random.SeedSequence(self._seed, spawn_key=(self._key, purpose, b)))

    def _block(self, b):
        rng, n = self._stream(_SUMS, b), self.world.n
        normal = rng.standard_normal((2, BLOCK))
        rest = rng.chisquare(n - 1, (2, BLOCK)) if n > 1 else np.zeros((2, BLOCK))
        return np.concatenate([normal, rest])

    def at(self, mass):
        """Every series as seen at a candidate mass."""
        u, v = self.world.push + self._u, self._v
        along, cost = u * u + self._uu, v * v + self._vv
        cross, angle = v * np.sqrt(along), math.atan(mass)
        turn = angle - math.atan(self.world.mass)
        if turn:
            s, c = math.sin(turn), math.cos(turn)
            along, cost, cross = (along * c * c + 2.0 * cross * s * c + cost * s * s,
                                  cost * c * c - 2.0 * cross * s * c + along * s * s,
                                  cross * (c * c - s * s) + (cost - along) * s * c)
        return AtMass(angle, along, cost, cross, self.world.n, lambda: self._smooth_count)

    def readings(self, b=0):
        """Block b as readings: forces and accelerations, (series, readings, dimension), adding up to the sums."""
        w, m = self.world, self._size(b)
        part = slice(b * BLOCK, b * BLOCK + m)
        line = self._stream(_DIRECTIONS).standard_normal((w.readings, w.dimension))
        line = (line / np.linalg.norm(line, axis=1, keepdims=True)).ravel() / math.sqrt(w.readings)
        others = self._stream(_READINGS, b).standard_normal((2, BLOCK, w.n))[:, :m]

        def beside(axis, free, square):                 # a uniform direction at right angles to axis, given its length
            free = free - np.einsum("ij,ij->i", free, axis)[:, None] * axis
            size = np.sqrt(np.einsum("ij,ij->i", free, free))
            return free * np.divide(np.sqrt(square), size, out=np.zeros(m), where=square > 0)[:, None]

        line = np.broadcast_to(line, (m, w.n))
        U = (w.push + self._u[part])[:, None] * line + beside(line, others[0], self._uu[part])
        along = U / np.linalg.norm(U, axis=1, keepdims=True)
        V = self._v[part][:, None] * along + beside(along, others[1], self._vv[part])
        angle = math.atan(w.mass)
        s, c = (1.0, 0.0) if angle == HALF_PI else (math.sin(angle), math.cos(angle))
        shape = m, w.readings, w.dimension
        return (s * U + c * V).reshape(shape), (c * U - s * V).reshape(shape)

    @cached_property
    def _smooth_count(self):
        from scipy.special import chdtr
        d, out = self.world.dimension, []
        for b in range(-(-self.series // BLOCK)):
            F, a = self.readings(b)
            out.append(d * chdtr(2 * d, np.einsum("ijk,ijk->ij", F, F) + np.einsum("ijk,ijk->ij", a, a)).sum(axis=1))
        return np.concatenate(out)


def verdict(share, series, level=0.95, sds=3.0):
    """"under", "at" or "over": a share within `sds` sampling errors of the level counts as at it (T88). "too few" when
    so few series could not have shown one of the two faults: at 95%, fewer than 171."""
    slack = sds * math.sqrt(level * (1.0 - level) / series)
    if abs(share - level) > slack:
        return "under" if share < level else "over"
    return "at" if slack < min(level, 1.0 - level) else "too few"


def _count(hits, level):
    if not hits.size:
        return {"kept": 0, "series": 0, "share": None, "verdict": None}
    share = float(hits.mean())
    return {"kept": int(hits.sum()), "series": int(hits.size), "share": share,
            "verdict": verdict(share, hits.size, level)}


def _batch_rule(name):
    if EQUATIONS[name].pooled is None:
        raise ValueError(f"{name} has no batch rule to score; ask it one series at a time")
    return EQUATIONS[name].pooled


def score(rules, world, series, seed, *, level=0.95, parts=3, false=()):
    """One cell, every rule on the same series.

    Per rule: `share`, how often the true mass is kept, and its verdict against the level; the same in each of
    `parts` equal groups of series by size of leftover, smallest first; and `drops`, how often each mass in `false`
    (noise units) is left out. `differ` is how often two rules part over the true mass. Nothing is ranked. Series with
    the same leftover stay in one group, so on a single component, where most leftovers are zero, groups are unequal."""
    if isinstance(rules, str):
        raise TypeError("rules is a list of names")
    if world.mass in false:
        raise ValueError("the true mass is not a false one")
    rule = {name: _batch_rule(name) for name in rules}
    drawn, alpha = Drawn(world, series, seed), 1.0 - level
    at = drawn.at(world.mass)
    group = np.digitize(at.leftover, np.quantile(at.leftover, np.arange(1, parts) / parts))
    hits = {name: ask(at, alpha) for name, ask in rule.items()}
    drops = {name: {} for name in rule}
    for mass in false:
        there = drawn.at(mass)
        for name, ask in rule.items():
            drops[name][mass] = float(1.0 - ask(there, alpha).mean())
    names = list(rule)
    return {"world": asdict(world), "series": series, "seed": seed, "level": level,
            "rules": {name: {**_count(hits[name], level), "drops": drops[name],
                             "by_leftover": [_count(hits[name][group == g], level) for g in range(parts)]}
                      for name in names},
            "differ": {f"{p} / {q}": float((hits[p] != hits[q]).mean()) for i, p in enumerate(names) for q in names[i + 1:]}}


def grid(rules, worlds, series, seed, *, workers=1, **options):
    """`score` for each world, in order. More workers give the same numbers: worth it once a run takes several
    seconds, since each worker takes about a second to start. A rule registered outside `met/equation.py` is not
    known to the workers, so score it with workers=1."""
    from .runner import _THREAD_VARS, resolve_workers
    one, worlds = partial(_score_cell, rules, series, seed, options), list(worlds)
    workers = min(resolve_workers(workers), len(worlds))
    if workers <= 1:
        return [one(world) for world in worlds]
    before = {k: os.environ.get(k) for k in _THREAD_VARS}
    os.environ.update({k: "1" for k in _THREAD_VARS})                   # one thread each, inherited by the workers
    try:
        with ProcessPoolExecutor(workers, mp_context=multiprocessing.get_context("spawn")) as pool:
            return list(pool.map(one, worlds))
    finally:
        for k, v in before.items():
            os.environ.pop(k, None) if v is None else os.environ.__setitem__(k, v)


def _score_cell(rules, series, seed, options, world):
    return score(rules, world, series, seed, **options)


def as_readings(F, a):
    """One series as readings of the full type, on an instrument with unit noise."""
    from .ours34 import isotropic
    return [isotropic(f.tolist(), x.tolist(), 1.0, 1.0) for f, x in zip(F, a)]


def agree(name, world, series, seed, *, level=0.95, step=1e-6):
    """Is the batch rule the equation? Returns the disagreements, each with what is needed to see it again.

    An equation's statement gives the edges of its kept set, and a slightly wrong rule shows there first. So for each
    series the batch rule is asked on both sides of every edge, `step` away in angle or an eighth of the interval if
    that is less; at the best mass; at five masses from zero to infinity, for the sets with no edge; and at the true
    mass inside a full batch, because a rule may take another road there (`_ours37e` does). That last is one mass a
    series and seldom a close call: `tests/test_equation.py` holds that road against the exact code at its marks."""
    if series > BLOCK:
        raise ValueError(f"at most {BLOCK} series")
    equation, ask, alpha = EQUATIONS[name], _batch_rule(name), 1.0 - level
    drawn = Drawn(world, max(series, FEW), seed)
    F, a = drawn.readings()
    in_batch, found = ask(drawn.at(world.mass), alpha), []
    for i in range(series):
        stated = equation.state(as_readings(F[i], a[i]), level)
        angles = [0.0, 0.4, 0.8, 1.2, HALF_PI]
        if not stated.point_is_convention:
            angles.append(math.atan(stated.point))
        for lo, hi in stated.intervals:
            lo, hi = math.atan(lo), math.atan(hi)
            aside = min(step, (hi - lo) / 8) or step
            angles += [edge + d for edge in (lo, hi) if 0 < edge < HALF_PI for d in (-aside, aside)]
        answers = [(world.mass, in_batch[i])]
        for angle in angles:
            mass = math.inf if angle >= HALF_PI else math.tan(max(angle, 0.0))
            answers.append((mass, ask(drawn.at(mass).take(slice(i, i + 1)), alpha)[0]))
        found += [{"rule": name, "world": world, "seed": seed, "series": i, "mass": mass, "batch": bool(kept)}
                  for mass, kept in answers if bool(kept) != stated.holds(mass)]
    return found
