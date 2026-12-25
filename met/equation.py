"""One way to ask any equation of mass in this repo about a series of readings.

Written by Claude, 25 Dec 2026, at Can's word ("Build it"), as a prototype for shared, faster test code. The names
(Equation, Statement, AtMass, pooled) are Claude's. Nothing here is a new equation: every entry calls code that was
already in `met/` or `tools/` and gives its answer one shape, the one `definition/equation.md` states under Output.

    from met.equation import EQUATIONS
    s = EQUATIONS["ours37e"].state(readings)          # kept set, point, leftover, count
    s.holds(2.0)                                      # is 2 in the kept set?
    EQUATIONS["ours33"].state(readings, c=1.0, nu_eff=10.0)     # declared inputs have no defaults

An equation can be asked in up to three ways. They are meant to be one rule, and `met.success.agree` is the test.

    state    the full statement for one series, on the full reading type. Finds the set's edges: milliseconds to seconds
    holds    one candidate mass for one series, on the full reading type. No edges
    pooled   one candidate mass for a whole batch of series on one instrument, from what a series carries there
             (T91). Microseconds a series: this is what scores a rule

To add a probe, call `register(Equation(...))` with whichever of the three it has. `met/success.py` can then score it
and `tests/test_equation.py` asks it the questions every entry is asked.

Where the time goes. Importing this file loads NumPy only: each entry imports its own code on first use, so a test of
one equation does not pay for the others (scipy.stats alone is half a second). Two of the batch rules decide most
series cheaply and give the close calls to the untouched code (`_ours37e`, `_leftover_held`).
"""
from dataclasses import dataclass, field
from functools import cached_property
from importlib import import_module
import math
from typing import Callable, Optional

import numpy as np

HALF_PI = 0.5 * math.pi


@dataclass(frozen=True)
class Statement:
    """What an equation states of a series (`definition/equation.md`, Output)."""
    intervals: tuple                    # the kept set, ((lo, hi), ...) on [0, inf]
    point: float                        # returned on every input (R-2026-11-22-2)
    point_is_convention: bool
    leftover: Optional[float]           # None where the equation reports none
    count: Optional[float]
    level: float
    returned: object = field(default=None, repr=False, compare=False)       # the equation's own result, untouched

    def holds(self, mass):
        return any(lo <= mass <= hi for lo, hi in self.intervals)


@dataclass
class AtMass:
    """A batch of series on one instrument, seen at one candidate mass: all that a batch rule is given.

    Stack a series in noise units and split it at the candidate into the part along the candidate's line, U, and the
    part off it, V (`definition/equation.md`, Layer 2). Then `along` = |U|^2, `cost` = |V|^2 = K(m), `cross` = U.V.
    These three and the number of components n hold the whole curve (T91). Which mass is the true one is not here."""
    angle: float                        # the candidate is s tan(angle), 0 <= angle <= pi/2
    along: np.ndarray
    cost: np.ndarray
    cross: np.ndarray
    n: int
    smooth_count: Callable = None       # () -> ours37's count, which needs every reading's own size

    @cached_property
    def ends(self):
        """The cost of zero mass, the cost of infinite mass, and sum F.a in noise units."""
        s, c = _sin_cos(self.angle)
        twice = 2.0 * self.cross * s * c
        return (self.along * s * s + twice + self.cost * c * c, self.along * c * c - twice + self.cost * s * s,
                (self.along - self.cost) * s * c + self.cross * (c * c - s * s))

    @cached_property
    def rise(self):
        """K(m) less the curve's least over the masses from 0 to infinity.

        Moving the candidate by an angle d changes the cost by -(difference sin^2 d + 2 cross sin d cos d); the
        largest drop is at the stationary angle if that is a mass, else at an end. Written so that a small rise beside
        a large push keeps its digits."""
        s, c = _sin_cos(self.angle)
        difference, twice = self.cost - self.along, 2.0 * self.cross
        length = np.hypot(difference, twice)
        small = np.divide(twice, length - difference, out=np.zeros_like(length), where=difference < 0)
        interior = np.where(difference < 0, self.cross * small, 0.5 * (length + difference))
        move = 0.5 * np.arctan2(twice, -difference)
        at_ends = np.maximum(difference * s * s - twice * s * c, difference * c * c + twice * s * c)
        inside = (-self.angle <= move) & (move <= HALF_PI - self.angle)
        return np.maximum(0.0, np.where(inside, interior, at_ends))

    @cached_property
    def leftover(self):
        if self.n == 1:             # exactly zero whenever F and a agree in sign; a rounded zero would sort by chance
            zero, infinite, product = self.ends
            return np.where(product > 0, 0.0, np.minimum(zero, infinite))
        return np.maximum(self.cost - self.rise, 0.0)

    def take(self, which):
        return AtMass(self.angle, self.along[which], self.cost[which], self.cross[which], self.n,
                      self.smooth_count and (lambda: self.smooth_count()[which]))


def _sin_cos(angle):
    return (1.0, 0.0) if angle == HALF_PI else (math.sin(angle), math.cos(angle))


@dataclass(frozen=True)
class Equation:
    name: str
    standing: str                       # "the equation the work is at", "probe", "history", "comparison rule"
    declared: tuple = ()                # inputs beyond the readings and the level: a caller must state each one
    states: Optional[Callable] = None   # (readings, level, **declared) -> Statement
    keeps: Optional[Callable] = None    # (readings, mass, level, **declared) -> bool
    pooled: Optional[Callable] = None   # (AtMass, alpha) -> one bool a series

    def _check(self, how, level, declared):
        if how is None:
            raise ValueError(f"{self.name} ({self.standing}) cannot be asked this way")
        if not 0.0 < level < 1.0:
            raise ValueError("the level is declared before the readings, strictly between 0 and 1")
        if set(declared) != set(self.declared):
            raise ValueError(f"{self.name} needs {list(self.declared) or 'no'} declared inputs, got {sorted(declared)}")

    def state(self, readings, level=0.95, **declared):
        self._check(self.states, level, declared)
        return self.states(readings, level, **declared)

    def holds(self, readings, mass, level=0.95, **declared):
        self._check(self.keeps or self.states, level, declared)
        if self.keeps is not None:
            return bool(self.keeps(readings, mass, level, **declared))
        return self.states(readings, level, **declared).holds(mass)


EQUATIONS = {}


def register(equation):
    if equation.name in EQUATIONS:
        raise ValueError(f"{equation.name} is already registered")
    EQUATIONS[equation.name] = equation
    return equation


# ---------------------------------------------------------------- the full statement: each line's own code, one shape

def _tuples(intervals):
    return tuple((float(lo), float(hi)) for lo, hi in intervals)


def _set_line(module, function, kept="intervals", leftover=lambda r: r["k_min"], count=lambda r: r["m_eff"]):
    """ours34 to ours37e: a kept set and the best mass, from the readings and a level. Each named its outputs its own
    way; the names are mapped here."""
    def states(readings, level):
        adapt = import_module("met.ours34").adapt_reading
        r = getattr(import_module(module), function)([adapt(x) for x in readings], level=level)
        return Statement(_tuples(r[kept]), float(r["point"]), bool(r["point_is_convention"]), leftover(r), count(r),
                         level, r)
    return states


def _law_line(module, function, **fixed):
    """ours29 to ours33: a law of mass from a declared starting law, quoted as one interval and a median."""
    def states(readings, level, **declared):
        if level != 0.95:
            raise ValueError(f"{function} quotes its 95% interval only")
        full = import_module("met.full").Reading
        r = getattr(import_module(module), function)(
            [x if isinstance(x, full) else full(x.force, x.acceleration, x.cov, x.subspace, x.window)
             for x in readings], **declared, **fixed)
        return Statement(_tuples([r["interval"]]), float(r["median"]), False, None, None, level, r)
    return states


def _ours37e_keeps(readings, mass, level):
    adapt = import_module("met.ours34").adapt_reading
    return import_module("met.ours37e").p_value([adapt(x) for x in readings], mass) > 1.0 - level


def _leftover_held_states(readings, level):
    """One body, every reading on the same instrument, independent isotropic errors, free directions. T116 is stated for
    3D readings. Fewer dimensions are let through as long as there are two components: on one its tail has no value."""
    if not readings:
        return Statement(((0.0, math.inf),), 1.0, True, 0.0, 0, level)
    refuse = ValueError("outside T116's scope: one instrument, independent isotropic errors, free directions")
    pairs, instrument = [], None
    for x in readings:
        cov, d = np.asarray(x.cov, float), len(x.force)
        here = cov[0, 0], cov[-1, -1]
        if not np.array_equal(cov, np.diag(np.repeat(here, d))) or np.shape(x.subspace) not in ((), (d, d)):
            raise refuse
        if instrument not in (None, here):
            raise refuse
        instrument = here
        pairs.append((np.asarray(x.force, float), np.asarray(x.acceleration, float)))
    if sum(F.size for F, a in pairs if F.any() or a.any()) == 1:        # the probe passes over an exact-zero reading
        raise ValueError(ONE_COMPONENT)
    r = import_module("met.cut_given_leftover").quote_given_leftover(
        pairs, level=level, sigma_f=math.sqrt(instrument[0]), sigma_a=math.sqrt(instrument[1]))
    if not any(lo <= r["best_mass"] <= hi for lo, hi in r["intervals"]):
        raise ValueError("the probe's scan stepped over its kept set, which holds the best mass (T116 (2)): the push is "
                         "too strong for its 721 angles")
    # The probe does not say when its best mass is one of several (T87 (4)): zero and infinite mass then cost the same.
    F, a = (np.array(x) for x in zip(*pairs))
    tie = np.sum(F * a) <= 0 and np.sum(F * F) / instrument[0] == np.sum(a * a) / instrument[1]
    return Statement(_tuples(r["intervals"]), float(r["best_mass"]), bool(tie), r["leftover"], r["count"], level, r)


# ---------------------------------------------------------------- the batch rules

FEW = 2000          # `_ours37e`: below this many series the exact code is about as quick
SPARE = 0.05        # and what it allows for a mark that bends between the energies tried
CLOSE = 5e-3        # `_leftover_held`: a tail this near alpha is computed again at full resolution
ROUGH = 16          # its first look; the largest error found at n <= 300 is 2.4e-4, a twentieth of CLOSE
RUN = 1024          # series handed to its tail at once: fewer pay more for the calls, more outgrow the cache
ONE_COMPONENT = "outside T116's scope: its tail has no value on a single component"


def _marks(tail, size, n, alpha):
    """For `size` energies at once, the rise at which `tail` falls to alpha, between two bounds."""
    lo = np.zeros(size)                                 # a rise of zero has tail one
    hi = np.full(size, float(import_module("scipy.special").chdtri(n, alpha)) * (1 + 1e-9))     # rise <= |V|^2
    log_lo, log_hi = np.zeros(size), np.full(size, 2.0 * math.log(alpha))
    for turn in range(9):
        guess = lo + (hi - lo) * np.clip((log_lo - math.log(alpha)) / (log_lo - log_hi), 0.1, 0.9)
        if turn < 3:
            guess = 0.5 * (lo + hi)                     # the tail is flat near one, where a straight line misleads
        else:                                           # step past the guess, by turns, so that both bounds close in
            guess = guess + (0.06 if turn % 2 else -0.06) * (hi - lo)
        p = np.maximum(tail(guess), 1e-300)
        above, log_p = p > alpha, np.log(p)
        lo, log_lo = np.where(above, guess, lo), np.where(above, log_p, log_lo)
        hi, log_hi = np.where(above, hi, guess), np.where(above, log_hi, log_p)
    return lo, hi


def _ours37e(at, alpha):
    """ours37e on a batch: the decisions of `met.ours37e_clr`, about nine in ten without its integral.

    At one candidate the tail depends on the rise and on the energy along the line only, and falls as the rise grows.
    Sort the series by that energy and find, at the ends of each short group, the mark: the rise at which a mass
    stops being kept. A rise clear of every mark near its group is decided; the rest go to the exact code. The mark
    is not monotone in the energy (near either end of the masses it dips to 2.71 and climbs back to 3.84), so "clear"
    means by twice what the marks move across the neighbouring groups, and SPARE. That margin is measured, not proved:
    on 4,000 drawn batches aimed at the dip no mark lay outside it, but a batch with a few energies far from all the
    others can defeat it."""
    clr = import_module("met.ours37e_clr")
    size = at.rise.size
    if size < FEW:
        return clr.clr_keeps_arc_many(at.rise, at.along, at.angle, HALF_PI, at.n, alpha)
    order = np.argsort(at.along)
    # Ends at equal counts, and at equal steps of strength for the thin tails, where one group would span the dip.
    strength = np.sqrt(at.along[order])
    ends = np.union1d(np.linspace(0, size - 1, int(0.5 * math.sqrt(size)) + 1).astype(int),
                      np.searchsorted(strength, np.linspace(strength[0], strength[-1], 12)).clip(0, size - 1))
    energy = at.along[order[ends]]
    lo, hi = _marks(lambda rise: clr.exact_clr_p_arc_many(rise, energy, at.angle, HALF_PI, at.n), energy.size, at.n,
                    alpha)
    # Every true mark lies in [lo, hi]. Allow, on top, for what the marks do between and beside the group's ends.
    move = np.maximum(np.abs(np.diff(lo)), np.abs(np.diff(hi)))
    near = np.pad(move, 1, mode="edge")
    near = 2.0 * np.maximum(np.maximum(near[:-2], near[1:-1]), near[2:]) + SPARE
    below = np.minimum(lo[:-1], lo[1:]) - near
    above = np.maximum(hi[:-1], hi[1:]) + near
    group = np.minimum(np.searchsorted(ends, np.arange(size), side="right") - 1, ends.size - 2)
    rise = at.rise[order]
    kept = rise < below[group]
    close = np.flatnonzero(~kept & (rise <= above[group]))
    kept[close] = clr.clr_keeps_arc_many(rise[close], at.along[order[close]], at.angle, HALF_PI, at.n, alpha)
    out = np.empty(size, bool)
    out[order] = kept
    return out


def _leftover_held(at, alpha):
    """T116's rule on a batch: `tail_given_leftover` at few nodes, and again at its own resolution when close."""
    if at.n < 2:
        raise ValueError(ONE_COMPONENT)
    tail = import_module("met.cut_given_leftover").tail_given_leftover

    def p(which, **nodes):
        parts = [which[i:i + RUN] for i in range(0, which.size, RUN)]
        return np.concatenate([tail(at.along[w], at.cross[w], at.cost[w], at.angle, at.n, **nodes) for w in parts]
                              or [np.empty(0)])

    every = np.arange(at.cost.size)
    if at.n > 300:
        return p(every) > alpha
    out = p(every, nodes=ROUGH)
    close = np.flatnonzero(~(np.abs(out - alpha) > CLOSE))              # a tail that is not a number is close too
    out[close] = p(close)
    return out > alpha


def _t88(rule):
    """A rule as `tools/success_test.py` writes it from its statement (T88)."""
    def pooled(at, alpha):
        tool = import_module("tools.success_test")
        A, B, C = at.ends
        mid, rho = 0.5 * (A + B), np.hypot(0.5 * (A - B), C)
        greatest = np.where(C <= 0, mid + rho, np.maximum(A, B))
        count = at.smooth_count() if rule in ("ours37c", "ours37d") else None
        return tool.keeps(rule, tool.Series(A, B, C, at.leftover, greatest, count, at.n), at.angle, None, alpha)
    return pooled


# ---------------------------------------------------------------- the entries

def _entries():
    components, law = (lambda r: r["n"]), "history: a law and a point"
    yield Equation("ours37e", "the equation the work is at (R-2026-12-14-1)", (),
                   _set_line("met.ours37e", "ours37e", count=components), _ours37e_keeps, _ours37e)
    yield Equation("leftover_held", "probe (T116, R-2026-12-18-1)", (), _leftover_held_states, None, _leftover_held)
    for name, module, function in (("ours37d", "ours37d", "ours37d"), ("ours37c", "ours37", "ours37")):
        yield Equation(name, "history: a probe", (), _set_line(f"met.{module}", function), None, _t88(name))
    for name in ("ours37b", "ours37a"):
        yield Equation(name, "history: a probe", (), _set_line(f"met.{name}", "e21_probe"))
    yield Equation("ours36", "history: a probe", (), _set_line("met.ours36", "ours36"))
    yield Equation("ours35", "history: a probe", (),
                   _set_line("met.ours35", "ours35", "set", lambda r: r["leftover"], lambda r: None))
    yield Equation("ours34", "history: a probe", (),
                   _set_line("met.ours34", "ours34", "set", lambda r: r["leftover"]["K_min"],
                             lambda r: r["leftover"]["M_nz"]))
    for name in ("ours33", "ours32", "ours31"):
        yield Equation(name, law, ("c", "nu_eff"), _law_line(f"met.{name}", name))
    for name in ("ours30", "ours29"):
        yield Equation(name, law, ("c",), _law_line("met.full", name, readout=False))
    for name in ("scale_free", "student", "fixed"):
        yield Equation(name, "comparison rule (T88)", pooled=_t88(name))


for _entry in _entries():
    register(_entry)
