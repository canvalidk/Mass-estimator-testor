# B29: is T116's level true, and is its code right? An independent check

**Status:** done: T116 (1) and the formulas of its §3 stand; the closing sentences of (4) and (5) are false as written; six code defects named in strict xfails; the level holds at 50, 10, 5 and 1 percent by fifths (Claude, 24 Dec 2026, on `claude/b29`)
**Item:** `definition/theorems/T116.md` (1)–(5), (7) and §3; `met/cut_given_leftover.py`; R-2026-12-18-1.
**Branch:** `codex/b29`, from `origin/claude/level-by-leftover-2026-12-18` (or `origin/main` once that branch is merged).
**Written:** 2026-12-18, Claude, at Can's word ("ye write the natural briefs").
**Size:** one section "Checked" in T116, one test file, one preset or tool extension, one `docs/STATE.md` log line. No
change to the rule, to `definition/equation.md` or to `rulings.md`.

Read `CLAUDE.md`, `TASK.md`, T116 whole, T89 §2–§3, `tests/test_t116_leftover_held.py`.

## Standard mathematics first

Conditional (Neyman-structure) similar tests: Lehmann and Romano, ch. 4. The conditional likelihood ratio test: Moreira
(2003), and for a slope known to be positive with the error size unknown, Zhang (1994), who holds fixed the part along
the candidate's line and the total length. Conditioning on a level set of a smooth function of Gaussian coordinates is
the coarea formula. The two roots of the 2 × 2 scatter are those of a noncentral Wishart matrix of rank-one mean.

## The sorted fork (Claude's sort; do not re-sort it)

Forced, from T89's split: given $U$, the redrawn noise has a law without the pushes, the leftover is a function of it,
so the tail of the rise given $U$ and the leftover is exact wherever that law has no atom. The proof is Claude's and
unchecked. The brief is to break it or confirm it.

## Deliverable

1. **The proof, step by step.** For T116 §3: the three curves of redraws and their ranges (least inside the arc up to
   $(\tau-\ell)\cot^2\theta$ and $(\tau-\ell)\tan^2\theta$; least on an end from $\max(0,(\tau-\ell)T^2,\ell-\tau)$ while
   $B\ge0$); no atom strictly inside the arc; the Jacobians and the density (3); (4), (5), (7). Either name the step that
   fails, with a counterexample, or write "checked" with what was checked and how.
2. **An evaluation of $p^L$ that shares no code with `met/cut_given_leftover.py`** (for instance integration along
   rays as in T89 §3, or a two-dimensional quadrature in $(z,B)$). Compare on at least 1,000 seeded cases that include
   candidates within $10^{-3}$ of each end, leftovers above $\tau$, and $n\in\{3,6,15,30\}$. Report the largest gap.
3. **The level at other levels.** By fifths of the leftover: $\alpha\in\{0.5,0.1,0.05,0.01\}$, pushes 0, 1.5 and 3, masses
   $\tan\varphi\in\{0.05,1,20\}$, one and five readings; seeded, sampling error stated. Extend
   `tools/level_by_leftover.py` or add a preset.
4. **Write** items 1–3 into T116 as a section "Checked (B29)", add `tests/test_b29_leftover_held_check.py`, one line in
   `docs/STATE.md`'s log.

## Do not

- Change the rule, its ordering or its conditioning; name it; edit `rulings.md` or `definition/equation.md`.
- Tune anything to make a table come out at the level. A cell off the level is the finding.
