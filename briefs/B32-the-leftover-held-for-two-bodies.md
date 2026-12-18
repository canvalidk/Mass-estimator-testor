# B32: two bodies and only their total: what holding the leftover changes

**Status:** open
**Item:** T92, T93; `problems/O20.md` (two bodies with an unknown split); T116; R-2026-12-18-1.
**Branch:** `codex/b32`, from `origin/claude/level-by-leftover-2026-12-18` (or `origin/main` once merged).
**Written:** 2026-12-18, Claude, at Can's word.
**Size:** one dated section in `problems/O20.md`, attempts lines in T92 and T93, one test file, one `docs/STATE.md` log
line. No change to `met/two_body_screens.py`'s defaults.

Read T92, T93, T116, `met/two_body_screens.py`.

## Standard mathematics first

A nuisance parameter that no statistic removes is handled by taking the largest tail over it (T74, T93 §1), which gives
at least the level. T92 shows equality at every split cannot be had together with useful exclusion beside a body at
rest.

## The sorted fork (Claude's sort; do not re-sort it)

The split is not removed by holding a leftover, so T92 stands. What can change is inside T93's family: each tail $p_s$
is taken given $U_s$; it can be taken given $U_s$ and the leftovers as well. Each body is its own experiment, so the
fluke that happened whichever masses are true is each body's own least: two numbers, both held.

## Deliverable

1. **Validity.** With each $p_s$ taken given $U_s$ and both bodies' leftovers, $p(M)=\sup_s p_s$ still rejects a true
   total with probability at most $\alpha$, in the series of each pair of leftovers. Two lines if it is immediate; the
   obstruction if not.
2. **T92 §2 again.** The fitted split's failure at total one (94.14% in its limit): the same limit with the leftovers
   held. One number, with the calculation.
3. **T93's screens again.** Its examples with the tails taken given the leftovers: the share of series that keep the
   true total, and what else is kept, beside the present numbers.
4. **Write** into `problems/O20.md` (dated section), T92 and T93 (attempts), `tests/test_b32_two_bodies_leftover.py`,
   one line in `docs/STATE.md`'s log.

## Do not

- Adopt a screen or a penalty, or claim equality: T92 rules it out.
