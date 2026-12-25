# B30: is the rule forced once the level is asked at each size of leftover?

**Status:** done: (8)(a) is a theorem; (b) is refuted as sketched: the level at each leftover does not force the rule without the premise (LR), "larger rises are dropped first", which T90's conditions do not supply; the leftover's law is free of the true mass on one geometry over every direction, and not on the arc or on two geometries (Claude, 25 Dec 2026, on `claude/b30`)
**Item:** T116 (7), (8); T89 §4; T90; R-2026-12-18-1.
**Branch:** `codex/b30`, from `origin/claude/level-by-leftover-2026-12-18` (or `origin/main` once merged).
**Written:** 2026-12-18, Claude, at Can's word.
**Size:** T116 (8) rewritten as a theorem or as a counterexample, one test file, one `docs/STATE.md` log line.

Read T116 §2 (7)–(8) and §3, T89 §4, T90.

## Standard mathematics first

Completeness of the normal location family and similar regions (Lehmann and Romano, ch. 4; T89 §4). Ancillary and
"relevant" statistics: Buehler (1959), Robinson (1979). The power envelope for invariant similar tests: Andrews, Moreira
and Stock (2006).

## The sorted fork (Claude's sort; do not re-sort it)

R-2026-12-18-1 asks the stated share in the series of each size of leftover. Claude's sort: that requirement, with
"reject the larger rise", forces T116's rule on one geometry, and the choice between the rise and T89 §4's $J$
disappears. (8) is a sketch.

## Deliverable

1. **(8) proved or refuted.** (a) A rule that rejects with probability $\alpha$ at every push within every band of
   leftover rejects with probability $\alpha$ given $U$ and the leftover, almost everywhere. (b) Among which rules the
   rejection region is then unique: state the class exactly. Exhibit a rule outside the class that is exact at each
   size of leftover and differs from T116's (a one-sided score that reads the sign of the cross term is the first
   candidate), so the page says what further premise the uniqueness uses, and whether T90's conditions supply it.
2. **What the leftover carries about the mass.** Claude's claim, not in T116: with the least taken over every direction,
   the leftover's law depends on the size of the push and not on the true mass. Prove or refute; on the arc, bound how
   far it fails near the ends.
3. **Write** both into T116 ((8) replaced; a short section for item 2), `tests/test_b30_forced.py` for any
   counterexample, one line in `docs/STATE.md`'s log.

## Do not

- Adopt an ordering, or add a premise to `definition/premises.md`. Name the premise a proof needs; Claude sorts it.
