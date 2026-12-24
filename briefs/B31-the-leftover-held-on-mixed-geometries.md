# B31: the leftover held when the readings do not share one error shape

**Status:** open
**Item:** T116, "What is not shown"; T89 §2–§3 (the general design); T91; `met/ours37e_mixed.py`; R-2026-12-18-1
("We'll look at extending it before calling it 38").
**Branch:** `codex/b31`, from `origin/claude/level-by-leftover-2026-12-18` (or `origin/main` once merged).
**Written:** 2026-12-18, Claude, at Can's word.
**Size:** one section "Mixed geometries" in T116, an opt-in function in `met/`, one test file, a dated entry in
`problems/O18.md`, one `docs/STATE.md` log line. ours37e's default path unchanged.

Read T116 whole, T89 §2–§3, T91, `met/ours37e_mixed.py`.

## Standard mathematics first

On a general design the curve is not a function of three sums, and the rise along a residual ray is the convex
function of T89 §3. Conditioning on a level set of the leftover in the residual space is the coarea formula again; in
polar form each direction contributes the radii at which the leftover takes the observed value, weighted by the chi
density and the inverse of the leftover's radial derivative.

## The sorted fork (Claude's sort; do not re-sort it)

Forced by the same argument as T116 (1): only "the residual is standard normal given $U$" is used. What is one-geometry
in T116 is the proof that the rise has no atom given the leftover, and the whole of the computation. So the extension
is a proof to redo and a calculation to build, not a new rule.

## Deliverable

1. **The level on T89's general design** (one body, readings with different covariances and subspaces): rejection
   probability exactly $\alpha$ given $U$ and the leftover for a true mass strictly inside the arc, or the obstruction
   (an atom, a leftover that is constant along rays on a set of positive probability).
2. **A calculation of $p^L$ there**, with its error stated: seeded directions and exact radii, or another route. It must
   reduce to `tail_given_leftover` on one geometry.
3. **Code and tests.** An opt-in function in `met/` beside `met/ours37e_mixed.py`. Tests: agreement with
   `tail_given_leftover` on one geometry within the stated error; the true mass kept by thirds of leftover on a mixed
   design (two readings with noise ratios 1 and 3, pushes 0 and 2, 20,000 series), beside ours37e's mixed tail.
4. **What has to be carried.** On one geometry the three sums and the count suffice (T91). Say what $p^L$ needs from
   earlier readings on a mixed design, and whether T91's "a mixed sum can lose the rejection decision" applies to it.
5. **Write** into T116 ("Mixed geometries"), `problems/O18.md` (dated entry), one line in `docs/STATE.md`'s log.

## Do not

- Change what `ours37e(...)` returns by default, or name the rule.
- Approximate the conditioning by a wide band without reporting the bias the band causes.
