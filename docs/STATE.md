# State of the mass estimator

New to the mass estimator? Begin with [Stage 1](../START_HERE.md) for the motivating
arguments and [Stage 3](../HOW_WE_GOT_HERE.md) for the path to the current open questions.
Then use [Read first](#read-first) for the technical sources.

**Last updated:** 24 Dec 2026 by Claude, at Can's request (R-2026-12-24-1). The ruling that readings of a body at
rest change nothing was provisional and was replaced: it is not a condition on the equation. One note,
[`definition/body_at_rest.md`](../definition/body_at_rest.md), says what holds now, the names the old condition goes by
and how to read the texts that still state it. No equation, premise grade, theorem or code changed.

**Earlier, 18 Dec 2026**, by Claude, at Can's request. A probe beside the equation,
[T116](../definition/theorems/T116.md): ours37e's comparison made among redraws with the readings' own leftover keeps
its level in the series of each size of leftover, where ours37e keeps it over all series only. **Ruled the same evening
(R-2026-12-18-1):** the stated share is asked in the series of each size of leftover, T116's rule meets it, and it is
extended before it is named; ours37e stays the equation until then. Briefs B29 to B32 are queued (`../briefs/README.md`).

**Earlier, 14 Dec 2026**, by Claude, at Can's word (R-2026-12-14-1). The equation the work is at is ours37e,
stated in [`definition/equation.md`](../definition/equation.md). The instructions that made the discount the job are
rewritten here and in `../CLAUDE.md`, `../GOAL.md`, `../README.md` and `../HOW_WE_GOT_HERE.md`, and the question of
2 Dec in `../definition/bounds.md` is answered. The notes below are dated: "the equation remains ours33" was true
when each was written.

**Earlier on 14 Dec (Codex):** The three Layer 1 reviews cover
[one body and independent composition](Layer1Claims.md), [shared acceleration](TwoBodyClaims.md)
and [Newton III and isolated collision](CoupledBodyClaims.md).
[T74](../definition/theorems/T74.md) and [T81](../definition/theorems/T81.md) specify when a
split is feasible and when a best split exists. [T94](../definition/theorems/T94.md) shows
what summing forces or differencing accelerations can lose. A unique cost rule can admit
several best masses. The equation remains ours33.

**On 12 Dec:** [T92](../definition/theorems/T92.md) gives the limit on
total-mass tests beside a measured resting body. [T93](../definition/theorems/T93.md) checks screening
and [T94](../definition/theorems/T94.md) treats coupled experiments. [O20](../problems/O20.md) remains
open. The equation remains ours33.

**Earlier on 12 Dec:** [T90](../definition/theorems/T90.md) separates the extra assumptions
that determine the ranking. [T91](../definition/theorems/T91.md) gives the state needed for future one-body
decisions on one geometry. [O20](../problems/O20.md) collects the consequences. The equation remains ours33.

**Earlier on 12 Dec:** [T89](../definition/theorems/T89.md) gives the one-body equality proof.
[O18](../problems/O18.md) has the ours37e comparisons and unresolved point tie. The equation remains ours33.

**Prior updates:** 2026-12-02, 20:50, by Claude (R-2026-12-02-5: the success condition changed, the true mass inside in place of the measured masses, stated at the head of `GOAL.md`, `CLAUDE.md`, `README.md` and this page; the quoted-width row of `definition/proof.md` written; a decision note in `outbox/VD-docs/`; merged into main at Can's word, 21:05, from `claude/success-stated-2026-12-02`). Before that: 2026-12-02, evening, by Claude (R-2026-12-02-3, what success means, and R-2026-12-02-4, the level met and not exceeded and the switch removed, recorded at Can's word; six rules scored on his test, T88, `tools/success_test.py`; `met/ours37d.py`, ours37c without the larger-of-two step; row S in `../GOAL.md` §4 and standing rule 9; merged into main at Can's word the same evening from `claude/success-2026-12-02`, with the ours37 versions branch it was started from; `definition/equation.md` unchanged, the equation the work is at is ours33). Before that: 2026-12-02, by Claude (the 2 Dec intake, merged into main at Can's word the same day from `claude/intake-2026-12-02`: explorations E20, E21 and E22 pinned, put on the board and harvested by need as T85, the level of the cut of the curve, T86, what has to be carried, and T87, what in the allowance is forced and what is free; `met/ours37.py`'s searches repaired; R-2026-12-02-1 and R-2026-12-02-2, a result restricted to 3D readings is acceptable; `met/ours36.py` and `met/ours37.py`, on main by pull request since 30 Nov, given rows 19 and 20 in `../GOAL.md` §5; the E13 output written as one body and reported against the rows in `../problems/O20.md`; each part checked as its file says; `definition/equation.md` unchanged, the equation the work is at is ours33). Before that: 2026-11-30, by Antigravity at Can's request (not yet checked by Claude: R-2026-11-30-1 separates the lossless un-cut object from the lossy quoted cut layer on top, so exact `L25`/`L5`/`L14` properties are demanded of the un-cut object and not of the cut; R-2026-11-30-2 scopes out arbitrary changing/multiple instruments inside one series as a primary requirement; `rulings.md`, `definition/bounds.md`; `definition/equation.md` unchanged). Before that: 2026-11-29, by Claude (the 24 Nov intake merged into main at Can's word; exploration E19 harvested and checked in part as T82 (9) to (16), merged in two steps from `claude/intake-2026-11-29`: R-2026-11-29-1, the weighting is confidence; a second check and three counts of readings; one fluke size shared by the series, and the floor under a pair that agrees). Before that: 2026-11-24, evening, by Claude (exploration E17 harvested and checked as T83, what combining in any order forces on what is carried, and T84, the point under errors that are not Gaussian and on the whole arc; "same curve, same result" sorted as not a premise for the set, `problems/O20.md`). Afternoon, by Claude (R-2026-11-24-2: weighting a result is allowed and is not a change to σ; the version without it is an experiment. R-2026-11-24-3: a rule that depends on a regime the readings cannot certify is not type safe; T80 (6). `met/ours35.py` checked against main's code. Explorations E15–E18 read in full, on the board, not harvested). Before that: 2026-11-24, by Antigravity at Can's request (24 Nov, later, not yet checked by Claude: R-2026-11-24-1 adds `L25` order- and grouping-independent combination to `definition/premises.md`, takes `met/ours35.py` and `tests/test_ours35.py` across as a Door A1 probe beside `ours33`/`ours34`, and adds `E15`/`E16` board rows; `definition/equation.md` and `met/ours33.py` unchanged). Prior update: 2026-11-24, by Claude (23 Nov: T81: the point read off the curve, harvested from exploration E14 and checked; composition at the point and the point's range sorted, provisional; T77 (6): the curve alone is not enough past one instrument; `met/ours34.py` taken across as a probe; the equation the work is at unchanged. 24 Nov: T82, the discount under one unknown common scale, from E14-5 to E14-7, checked. 22 Nov: R-2026-11-22-2 and T80: where every mass is compatible the point's value does not matter (one is still returned, for type safety), and a true statement for every true mass has to be a set that can be unbounded, which sorts G28, provisional. R-2026-11-22-1: the E13 direction is pursued on main by harvesting; `problems/O20.md` opened; E13 insights 1–4 and 6–9 harvested and checked as T73–T76, exploration E2 as T77, E12's scalar proof and signed ranks as T78 and T79; `met/evidence.py`, `met/conditional_lr.py`; nothing on the law-and-point line changed. 21 Nov: O14's head: where the weighting stands and the step nothing derives; G29: ours33 fails the right-angle scene. O14, 18 Nov: readings at right angles, the leftover measured five ways, the signal-energy identity; no sort and no rule. 17 Nov: R-2026-11-17-3: the discount is the definition's to compute, σ believed; the sorts in O14; re-centred on ours33, R-2026-11-17-2; B21–B27 merged and all read: B25 checked, the others read with spot checks). Update this page in
the same commit as any change it describes (see "Keeping this page true" at the end).

**The living layer** (added 2026-10-24) is three folders and one file at the repo root:

| Place | Holds | Rule |
| --- | --- | --- |
| `definition/` | the deliverable: type, premises (F, L, R), one file per theorem, the equation | edit in place; git is the history |
| `problems/` | one file per open item: requirements, attempts, what killed each, questions for Can | a conversation's findings go here, not into a record |
| `rulings.md` | every ruling of Can's, dated, verbatim, append-only | a status may say "ruled" only if its date is in here |
| `tools/audit.py` | lists what is out of order across the three | run before committing |

Everything in `docs/` is now **archive**: the records that produced the living layer, kept
for citation and provenance. Read them when a theorem or problem file points at one; do
not reconstruct the state from them.

## What the project is trying to do

Find the function that is the definition of inertial mass in Newtonian mechanics.
Newton II has three corners. Two are total operations (F = m a, a = F/m). The third,
m from F and a, is not: one vector cannot be divided by another, and independently
measured force and acceleration never line up exactly. So mass has to be estimated,
and the project's claim (F1, ruled 27 Sept) is that **the estimator is the
definition**: there is no further mass behind the readout. F2 (ruled Sept) sets the
standard: any choice the premises leave open is an alternative Newtonian mechanics,
so the goal is uniqueness, not a good estimator.

**Where it stands (14 Dec).** The work is at ours37e (R-2026-12-14-1; `definition/equation.md`). It has two layers
(R-2026-11-30-1): the evidence, where all combining is done, and the quoted set, cut from the evidence at a level declared
before the readings are seen. By part:

- **The input type:** settled, apart from errors shared between readings (O16). A result restricted to 3D readings is
  acceptable (R-2026-12-02-1, R-2026-12-02-2).
- **The evidence (Layer 1):** the cost of each candidate mass, summed over the readings, with the count. The cost rule,
  pooling and what has to be kept are stated as claims, each pinned to a Lean revision: [one body and independent
  bodies](Layer1Claims.md), [a shared acceleration](TwoBodyClaims.md), [opposite forces and a collision](CoupledBodyClaims.md).
  Open: what justifies the assumptions those claims start from ([Layer 1 overview](Layer1Overview.md), its last section).
- **The quoted set (Layer 2), one body:** the level holds with equality at every push (T89). Open: which false masses
  are excluded when two rules both meet the level (T89 §4, T90).
- **The point:** where the curve is least. Open at a tie (T87 (4)).
- **Two bodies:** with only the total asked, no rule is both exact at every split and useful beside a body at rest
  (T92); a declared coupled experiment reduces to one body (T94).
- **A series that disagrees:** believed as much as one that agrees, and the leftover is reported beside the result
  (R-2026-12-14-1).
- **Not done:** `definition/proof.md` is still written against ours30 and ours33, and `definition/premises.md` has not
  been re-read against ours37e.

The open items are in `../problems/O20.md` (12 and 14 Dec) and `../problems/O18.md` (12 Dec).

**The fluke (Can, 24 Nov evening; R-2026-11-24-5).** The test is calculated with the law held true, always. So some
mass is true, a candidate mass is compared with the other masses and nothing else, and the χ² of that comparison reaches
zero at the best mass every time. The cut is fixed by how sure the statement is to be, before the readings are seen, and
the kept set is never empty. The curve's height is the fluke each mass requires; its least (the leftover) is the fluke
that happened whichever mass is true. The leftover tests nothing, since the law failing is not an alternative; it is a
measurement, reported beside the result (R-2026-12-14-1). ours37e is this comparison with its cut calibrated (T89).
Also in `../CLAUDE.md` and `../GOAL.md` rule 8.

**What success is (changed 2 Dec; Can; R-2026-12-02-3, R-2026-12-02-4, R-2026-12-02-5).** **Success is the true mass inside
the quoted range. It is not the measured masses inside it.** Until 2 Dec the project's reasoning judged a range by the
readings it came from: did it reach far enough over readings that disagree, did it look right beside what was measured; and
its simulations asked only that the true mass be kept at least as often as stated. From 2 Dec a method is judged by the mass
the readings came from. Pick a true mass, simulate readings from it with errors at the declared σ's, and ask one thing of
the series: is the true mass in the range? The share of series that say yes is the stated level (95% at the 95% level), not
less and not more, at every push. Where the readings fall beside the range counts for nothing: of a hundred readings most
lie outside a correct range. An example on given readings (a scene, such as 5 and 6, each ± 0.1) has no true mass in it; it
shows what a rule does and scores nothing. Text that judges a rule by a scene is read as illustration.

The condition in full: pick a true mass and the pushes, draw the
errors from the declared σ's, and ask once of the series whether the true mass is in the kept set. That share is the stated
level, neither under nor over, at every true mass and every push, by one rule with no step that takes the larger of two
cuts; and the set keeps as little else as possible. Scored on it (T88; `../tools/success_test.py`; one body, 3D readings of
one noise shape, 54 cells of 40,000 series):

| Rule | The true mass kept, lowest to highest cell | Cells under, at, over 0.95 |
| --- | --- | --- |
| the rise within a fixed cut (the declared σ's 3.84) | 0.459 to 0.952 | 31, 23, 0 |
| the rise within Student's multiple of the leftover | 0.434 to 0.952 | 31, 23, 0 |
| the conditional cut (T75 (1)): no widening when readings disagree | 0.947 to 0.953 | 0, 54, 0 |
| the scale-free score: wider when they disagree, narrower when they agree | 0.947 to 0.952 | 0, 54, 0 |
| ours37c | 0.960 to 1.000 | 0, 0, 54 |
| ours37d (`../met/ours37d.py`): ours37c without the larger-of-two step | 0.948 to 1.000 | 0, 15, 39 |

The conditional cut is the rule of ours37e, the equation the work is at since 14 Dec (R-2026-12-14-1): it gives 5 and 6,
each ± 0.1, the width of 5.5 and 5.6. The scale-free score keeps a sliver where the curve is highest and, by how well the
readings agree, runs from 0.82 to 1.00. ours37c is over the level by its floor where every reading is strong and by its
allowance elsewhere; removing the floor mends the first only. The two questions about the goal that are left (is the share
asked only with the errors as the σ's give them, or at every size of fluke; what gives way at no push) are in
`../definition/bounds.md`. The proof of equality, for one body, is T89.

**12 Dec, ours37e.** The ideal one-body Gaussian conditional rise test meets the stated share for each fixed
push, even at rest and at the formal endpoints. In a fresh paired run with the same design as T88, ours37e was
within the sampling band in 54 of 54 cells, c in none and d in 15. See [T89](../definition/theorems/T89.md)
for the assumptions and [O18](../problems/O18.md) for the three presets and numerical limits. [O20](../problems/O20.md)
keeps the ranking premise, the reported point and the unknown split of two bodies open.

**12 Dec, E25 and E26.** For scores that add after subtracting their minimum, two distinct instrument
geometries suffice to force the rise up to scale. A single geometry leaves other rankings. For the ideal
ours37e cut, preserving decisions after any further full 3D reading on a known common geometry requires
the absolute curve and component count. Pooling different geometries can lose information even with both
counts. See [T90](../definition/theorems/T90.md) and [T91](../definition/theorems/T91.md).

**12 Dec, two bodies.** E24's fitted-split counterexamples hold at finite positive masses.
Exact equality at all splits and pushes makes a test of the total powerless beyond size when one
measured body rests, even if the other already exceeds the total. The ideal supremum protects
against undercoverage. It can keep more than 95%. Common acceleration with cancellation of internal
forces supplies a different experiment in which T89 applies directly to the total. See
[O20](../problems/O20.md) for the unresolved choice and the other two protocols.

**Since 30 Nov (as found on 2 Dec, Claude; branch `claude/intake-2026-12-02`, merged into main at Can's word, 2 Dec; nothing here is checked unless it says so):**

- **On main without a harvest** (pull requests 2 to 7, Antigravity at Can's request, 29–30 Nov): `met/ours36.py` and
  `met/ours37.py` with their tests; R-2026-11-30-1 and R-2026-11-30-2 in `../rulings.md` and `../definition/bounds.md`; item 12
  of the 29 Nov section of `../problems/O14.md`. The equation the work is at is unchanged (ours33). Both probes have rows in
  `../GOAL.md` §5 (19 and 20).
- **Three exploration branches, pinned and on the board** (`../explore/README.md`): E20 at `ca5a26a` (Codex: what can be
  proved about ours36), E21 at `e7f2c37` (the probe behind ours37), E22 at `186066f` (Codex: where ours37 earns its level; it
  may still move). They are a chain: E21 answers E20's breaks of ours36, E22 audits E21, and ours37 is E21's two layers with
  E22's allowance.
- **Numbers.** E20 numbered its results T82 (19) to (50) and T83 (6), (7) on its own branch, and the two probes and the
  later branches cite them. They keep those numbers and are listed in the board's "Left on exploration branches". main's T82
  ends at (18) and its T83 at (5).
- **Reproduced on main's code (2 Dec):** ours36 keeps no mass on one correlated 3D reading and only the two end points on
  the opposed pair; ours37 keeps the whole ray on both. ours37 on the standing scenes: 5.5 and 5.6, each ± 0.1, give 5.55 and
  [4.91, 6.19]; 5 and 6 give 5.5 and [0, 11.85]; six agreeing readings give the Gaussian width. ours37's code under a change
  of units: with the force unit multiplied by 2⁻⁴⁷, three readings that agree exactly returned one point that was not their
  own fit. The rule on the exact curve was not at fault; the code's search for the ends of the set was, and it is
  repaired (below).
- **How this harvest goes** (the plan Can said "go" to, 2 Dec): by question, the newest statement first, tracing back only
  what it rests on. (1) The spine of ours37: what is carried and how it adds and composes; the stated level with readings
  that share one noise shape; the code's search for the ends of the set. (2) What ours37 breaks on, each with its witness:
  what has to be carried; what in the allowance is forced; the tied point; two noise shapes (the witness only,
  R-2026-11-30-2). (3) E20 by need: the two ours36 failures as tests, the sharp width at strong signal, why separate pushes
  matter and what a block must retain. (4) The central pages; naming another equation to follow is Can's. (5) E22 read again
  from its pin. A part counts as checked when Claude has followed the proof or computed the number independently and a test
  on main names it; the branches' own tests are evidence.
- **Checked 2 Dec, the first part of (1): what ours37 carries** (`../tests/test_ours37_against_main.py`, 7 and 1 strict
  xfail; `../problems/O18.md`, 2 Dec). Its curve, least and point are main's (T73, T81) on the full type; the readings of one
  body add and a zero reading adds nothing; two bodies composed before the cut are T74's where each part's count is above
  one; the kept set follows moderate changes of units, rotations and the swap. **Found:** a part whose count is at most
  one is left out of the composite (one scalar reading of the first body: 286.31 by T74 against 0.92), so the rule for one
  scalar reading acts on what is carried, where R-2026-11-30-1 asks for exact composition. With every reading entered
  counted (`count_mode="exact"`), a zero reading narrows the pair's set to a quarter of its width.
- **Checked 2 Dec, in part, the second part of (1): the level** (T85; `../tools/cut_level.py`, `../tests/test_cut_level.py`,
  29). With readings that share one noise shape and one size of fluke for the series, E22's theorem says the cut keeps
  the true mass at its level at every push and every size. Derived on main: why the measured count and the closed-form
  coefficient may stand in for the calibrated rule. Of the proof's five steps, four re-derived and one read and measured.
  Measured with code written from the rule's statement, unit noise shape only: the lowest of 3,920 cells keeps 0.9516;
  where the push is strong it keeps 0.9500 ± 0.0001, so the level is met with equality there and Student's coefficient
  has no slack where every reading is strong; the last part of the allowance has (the code's coefficient is 1.8 to 4.3
  times the calibrated one).
  Not checked: two bodies; other shared noise shapes; mixed instruments (E22's 92.85%).
- **Repaired 2 Dec, the third part of (1): the code's search** (`../met/ours37.py`; `../tests/test_ours37_units.py`, 30 and
  1 strict xfail; `../problems/O18.md`, 2 Dec). The chart is in noise units (the declared scale times tan φ), each half of
  the arc is searched next to zero, tolerances are relative, and a tie is judged against the least. The kept set is the
  same under changes of units over 300 orders of magnitude and agrees with an 80-digit reference to ten digits at sizes
  up to 2 × 10²² noise units. Left: sizes whose squares overflow (the strict xfail), and the composite with a part whose
  count is at most one (the strict xfail in `../tests/test_ours37_against_main.py`).
- **Checked 2 Dec, in part, the first of (2): what has to be carried** (T86; `../tools/what_is_carried.py`,
  `../tests/test_what_is_carried.py`, 21). E22's two experiments reproduced: four readings a block with one pushed and
  errors as declared, against three readings a block with a fluke of 4/3 in variance; the same fitted energy, leftover and
  count in the mean; 12 pairs against 9. A cut as tight as repeats warrant in the first keeps the true mass in 0.91 of the
  second, and the curve with the count cannot tell them apart (E22's limiting step read, not checked). `met/ours37.py`
  keeps its level in both by a set 2.0 to 2.3 times as wide as repeats warrant in the first; with every pair counted, 1.5
  to 1.7 times, and its Student's part then tracks the size of the fluke. E22's last comparison, given each reading's
  fitted vector and leftover length: a zero reading changes nothing in it, no count is needed, and its level holds also
  with a size of fluke for each reading (Claude; measured). What it keeps is not computed.
- **Checked 2 Dec, in part, the rest of (2)** (T87; `../tools/cut_limits.py`, `../tests/test_cut_limits.py`, 6). *What in
  the allowance is forced:* not the exponent on its first term (two exponents decide mass 0.6 oppositely on one agreeing
  pair); its last coefficient depends on which instruments the level is promised for (299 for the one instrument with
  uncorrelated channels, measured at 0.9502 in its least favourable cell; 1692 for every shared shape; 5927 in the code);
  the power in its last part is free between 0 and 1 (E22, read only). *The tied point:* at thirty readings with force
  exactly against acceleration the only point both symmetries allow is the worst mass, and the code returns it, marked
  a convention, outside its own kept set. *Two noise shapes:* E22's witness reproduced, 0.901 kept at a stated 0.95; the
  least of the curve is there the smaller of two leftovers and not the size of the fluke.
- **Checked 2 Dec, in part, (3): E20 by need** (T87 (6); T86 (6) to (8); `../tests/test_ours36_breaks.py`, 2 strict
  xfails; 4 more tests in `../tests/test_cut_limits.py` and 6 more in `../tests/test_what_is_carried.py`). *The two ours36
  failures* are now tests on main's code. *The sharp width at a strong push:* there the cut is Student's test, the rise at
  the true mass over the least has the F law at every size of fluke, and the coefficient on the least is forced; the
  code has exactly it, and ours36 has 10.44 against 9.26. *Why separate pushes matter:* on one instrument every curve is
  also the curve of a single 3D reading, so a rule that reads only the curve either keeps the true mass in 0.46 of series
  on one reading or is 5.9 times too wide on six and never narrows. *What a block must retain:* the sets kept after
  strong later readings give away the old curve's slope, so the curve up to a constant is carried whatever else is. And
  one result that bears on T86 (6): a comparison whose level is given both lengths keeps infinite mass in 95% of series
  when the true mass is zero, however hard the body is pushed; the cut keeps it in none. Not taken: the rest of E20.
- **Done 2 Dec, (4): the central pages.** `../problems/O20.md`, 2 Dec: the E13 output written as one body, the one
  `met/ours37.py` runs, and reported against every row of `../GOAL.md` §4 and the E13 line's own requirements, each "passes"
  naming its theorem or test. Four rows have a failure in them: the point at a tied least; the width against repeats, by
  a factor of about two; uniqueness, with three free parts of the allowance and one fixed; two noise shapes, outside the
  primary scope. Two are unknown: the level of a composite's quoted set, and no borrowing against a pooled least.
  `../problems/O14.md`, head: how the amount enters where every reading is strong. `../definition/proof.md`: G28 and G27
  only. Nothing names another equation to follow; that is Can's.
- **Done 2 Dec, (5): the branches read again from their pins.** E20 `ca5a26a`, E21 `e7f2c37` and E22 `186066f` had not
  moved at the end of the harvest. main was at `61d0de8` throughout.
- **The three rules under the name ours37 (2 Dec, later; at Can's word; `../problems/O18.md`; `../tests/test_ours37_versions.py`,
  14 and 6 strict xfails).** ours37a (`../met/ours37a.py`, E21's first commit) and ours37b (`../met/ours37b.py`, its second) are
  on main unchanged, with the branch's own tests; `../met/ours37.py` is ours37c. A letter is a rule; a repair of the code does
  not get one. a to b: two bodies are composed before the cut. b to c: the floor grows as the count falls to one, and the last
  coefficient is E22's closed form (5927 against a stored 1666 at one 3D reading). The three agree on the standing scenes and
  c keeps every mass a keeps. E22's theorems are about a and b; T85 to T87 and O20's table are about c. Found in c: on
  exactly agreeing readings at a count between 1.04 and 1.18 the code keeps every mass where the rule keeps a finite set (a
  strict xfail, not repaired).
- **Left by this harvest, each in its file's "What is not shown":** the likelihood-ratio step of T85's proof (measured,
  not re-derived); the limiting step of T86 (3); the sets the per-reading comparison keeps; the level for two bodies and for
  other shared noise shapes; in the code, the composite with a part whose count is at most one and sizes whose squares
  overflow (strict xfails).
- **R-2026-12-02-1 and R-2026-12-02-2 (Can, 2 Dec):** a result restricted to 3D readings is one the project is happy to
  show; it is a scope the work may take, not a requirement on the input ("we are okay with either version"). In that scope
  a one-direction experiment states its perpendicular components as zero to a stated accuracy. This is the clarification
  E22 cites. The declared subspace stays in the type and no premise is restated. What it moves: a claim (the level, the
  composite) may be stated for 3D readings only; on one scalar reading the rule still returns every mass and a point, and
  nothing more is owed there. The composite's switch at a count of one remains for weak 3D readings. **Parked** (Can, 2 Dec: "we can think about
  forks later"): whether R-2026-11-30-1 also gives up uniqueness for the quoted set, as its "Decides" line says and his
  quoted words do not.

**Since 29 Nov (Claude; exploration E19, harvested in part; R-2026-11-29-1; branch `claude/intake-2026-11-29`):**

- **T82 (9), (10): one fluke size shared by the whole series.** Student's test is exact for every error law that is
  spherical across the series in noise units, at every signal; the bell is not (0.70 under a shared Cauchy size). With a
  size for each reading the test falls short (0.71 on noise alone). On 5 and 6 squares favour the middle by $e^{25}$, a
  shared size by 2, and a size per reading favours the ends.
- **T82 (11), (12): the floor under a pair that agrees.** A rule that holds its level under every common inflation of 1
  or more, and is never narrower on a pair further apart, gives 5.5 and 5.6 at least ± 0.27. The floor is set by a series
  whose fluke is 26 times the ordinary size. The rest of E19 is on its branch (`../explore/README.md`).
- **R-2026-11-29-1 and T82 (13): the weighting is confidence.** A factor on a result is read as reduced confidence in the
  information, every σ as declared. With every σ right the bell keeps its level on average over fluke sizes (0.41 in the
  top 1% on two readings) and T82 (3) keeps it at each size. Whether the goal asks for the level at each size is the
  open question in `../definition/bounds.md`. Also in `../CLAUDE.md` and `../GOAL.md` rule 7.
- **T82 (14), (15): a second check, and what is left on opposed readings.** The fluke a mass requires over what the mass
  explains is exact on noise alone and independent of Student's test, and it removes the false peak; the split of the 5%
  between the two is free. On (10, −3) and (10, −3.1) the two together keep no finite mass, and the branch's probe returns
  the two end points.
- **T82 (16): three counts of readings.** By head (jumps beside a reading that carries nothing), scale-free (fails on
  readings of different strength), and by each reading's share above its own declared noise (neither; a bound; its form
  is not forced).
- **T75 (8) to (10): a fluke size for each reading (exploration E18).** No test can reject on four or fewer scalar
  readings; with the variance exact and the shape free the bell keeps 0.74 to 0.79 and the rules that hold disagree (two
  islands, a narrower set, no mass); every weight on a reading's leftover length gives an exact test and none is best.
  With every σ right, the statement right on average gives 5.5, 5.6 and 5, 6 the same ± 0.14; right given the series'
  fluke, ± 0.64 and ± 6.4; right given each reading's fluke, every mass (`../problems/O14.md`, 29 Nov, item 8).
- **T83 (5): with the curve alone, the unweighted score (exploration E15).** A test that reads only the curve, is exact at
  every count and is locally unbiased is at best the bell's score test; the proof is read and holds. A weighted test has
  to be told the count.
- **T82 (17), (18): exploration E19's final rule, and one reading.** Updated on its branch 29 Nov (`d61ffca`, no code
  change). Its final rule keeps the true mass in 0.956 to 0.999 of series over 32 cells on main's code, with no proof.
  One scalar reading keeps every mass under any form of the middle demand; two that agree get ± 0.64 to ± 0.84; six, the
  bell. On strongly opposed readings it still returns the two end points.
- **T74 (7): two bodies without sampling.** A lumped body's set made by projecting a joint region of the two parts keeps
  its level by construction and is a quarter wider than a direct interval (`ours35` on main: 0.993 kept, 1.248 times as
  wide); a fifth wider with Fisher's combination (E19's probe). G27 stays open.

**Since 24 Nov, evening (Claude; exploration E17 harvested and checked; merged into main 29 Nov):**

- **T83: what combining results in any order forces on what is carried** (E17, part I). If the result is one curve
  joined mass by mass, curves add (Aczél). The strong clause of L25 does not by itself exclude a normalised law: with
  one fixed starting law, laws join in any order too. A count of readings cannot be carried continuously through a zero
  reading; the scale-free test on scalar readings shows it (0.0625 to 0.031 beside a reading 0.001 σ in size). A
  weighting has to carry one of three things: a count (not continuous beside a zero reading), a further sum that is
  not quadratic (a reading no longer equals its equal parts, which is no premise), or the readings themselves. A
  reading, not a theorem.
- **T84: the point under errors that are not Gaussian, and on the whole arc** (E17, part II). With the declared
  covariance and fourth moments the curve's least keeps L11's rate on the full type, over every mass from zero to
  infinity; the Gaussian shape is not used. That writes two clauses the head of `../definition/proof.md` listed as
  missing. Without fourth moments the threshold is higher. On the whole arc a far instrument's noise-only readings can
  carry the least away while B27's weighted condition holds; L11 as restated is not touched.

**Since 24 Nov, afternoon (Claude; R-2026-11-24-2, R-2026-11-24-3; on branch `claude/intake-2026-11-24`):**

- **The weighting is allowed (R-2026-11-24-2).** "Changing sigma vs weighting sigma are the same… We are allowed to
  weight it." T82's rule is a weight on the result, not a revision of a σ; the question kept in
  `../definition/bounds.md` since 22 Nov is answered. The version of the output without a weighting (explorations E15,
  E16; `met/ours35.py`) is an experiment, and Can reads it as having reached a natural end. What is still open: which
  weight, and whether a pair that agrees is taken at σ's word (± 0.14 or T82's ± 0.64 on 5.5 and 5.6).
- **A rule that depends on a regime the readings cannot certify is not type safe (R-2026-11-24-3; T80 (6)).** Can's
  argument against the old output: a finite interval is right where there is a signal, something else is needed where
  there is not, and switching by the readings "defeats type safety". Measured on one scalar reading at a true mass of
  10: the textbook interval behind a check on the acceleration holds the true mass in as few as 0.85, 0.89, 0.93 of
  series for a check at 1.96, 3, 5 σ, where 0.95 is stated; the curve's set holds it in 0.95 at every signal with no
  check. The same principle forbids an estimator chained from estimators tuned to ranges of the mass (Hodges).
  A switch that never leans on the check is type safe and is excluded by uniqueness (Claude's reading).
- **ours35 checked against main's code** (`../tests/test_ours35_against_main.py`): curve, score, point, leftover and
  kept set agree on the full type. On readings with force against acceleration its set leaves out its own point and
  keeps only the mass the curve is highest at (recomputed on main's code; T81, "What is not shown"). Its two-body sets
  are not checked.
- **On the board, read in full, not harvested:** E15 (uniqueness of the score set among tests that read only the
  curve) and E18 (a weighting from dropping the Gaussian shape). E17 was harvested that evening (above). Three of the four lean on "a reading equals its equal parts", which they label L17.
- **That premise sorted, provisional (Claude; `../problems/O20.md`, 24 Nov):** for the point it is L17 and stands; for the
  set it is not a premise. It is the property dropped on 30 Sept (the law carries its own uncertainty) carried to the
  curve, and on main's own results it is equivalent to having no discount. A real window cut into 50 moves the Gaussian
  rule's own point and widens its set by a fifth, so how readings are cut is an input on every line. E15's uniqueness is
  therefore a conditional, and its useful half is that a weighting must read something the curve does not hold.

**Since 24 Nov (later, Antigravity at Can's request; R-2026-11-24-1; the probe checked by Claude that afternoon, above):**

- **`L25` added to `definition/premises.md`:** order- and grouping-independent combination (weak reading-order
  invariance ruled 24 Nov; strong associative/commutative block-combination clause with `0/0` identity proposed by
  Antigravity, provisional, not yet checked by Claude).
- **`ours35` taken across as a Door A1 probe (`met/ours35.py`, `tests/test_ours35.py`; from `explore/e16-ours35-door-a`):**
  pure-stdlib full-type implementation of Door A1 beside `ours33` and `ours34` (`definition/equation.md` unchanged;
  `problems/O18.md`): believed Gaussian $\Sigma_i$, no $\pi$, no $\nu_{\rm eff}$, no discount, pure additive `(K, C)`
  monoid state with zero hidden `M`/`M_nz`, `T81` point, exact `T45` set, pure `K_min` leftover, `T1` exact branch, and
  curve-pair `L5`/`L14` composition. Its 12 pure-stdlib checks pass; cross-checked by Claude against `main`'s
  `met.evidence` / `met.conditional_score` the same afternoon (above).
- **Left on `explore/e15-door-a-uniqueness` for Claude's independent check and harvest:** Theorems `E15-1`–`E15-3`
  (Laguerre–UMPU uniqueness of `T45` under Door A, `Z-GCLR` rejection of `T81`'s point, `M_nz`-`GCLR` breaks at `0/0`
  and `L17`, `T81` boundary-end inclusion answer) and the full `definition/proof.md` (`G1`–`G29`) audit under Door A.

**Since 24 Nov** (the rest of that harvest, the discount; `../definition/theorems/T82.md`, `../problems/O14.md`, 24 Nov):

- **T82, from E14-5 to E14-7, checked on main's code.** A weight on each reading's score is closed once the point is T81's
  (only the constant weight keeps that point). The curve and the score's variance cannot carry a discount. If the declared
  covariances are right up to one unknown common factor, the leftover gives an exact Student test on the full type, and
  joined with the bell it is "expected over observed, capped at 1, first power": forced and unique there.
- **Where σ is right no discount is forced** (three statements of it: T78 (5), E14-7's third case, O14 on 23 Nov). The
  joined test then widens 88% of honest pairs by a median 5.1 (62% by 1.14 at twenty readings); scene A comes out as
  5.55 ± 0.64 on two scalar readings, and that is forced in the wider world.
- **The 18 Nov pair weight is the plug-in form** of the same estimate: no count, continuous at a zero reading, scene A
  untouched; it falls short if the noise was larger than declared (0.83 for two readings at twice the noise).
- **Sorted, provisional (Claude):** R-2026-11-17-3 asks for a discount and a definition has one body, so the level is
  promised under one unknown common inflation, and on the discount `ours34` has the forcing argument. Asked of Can in
  `../definition/bounds.md`. Not sorted: which two of exact reference law, indifference to a zero reading, continuity there.
- **Left on that branch:** two-body sets from the carried state (E14-4), not checked.

**Since 23 Nov** (the harvest of `explore/e14-ours34-walls`, Antigravity with Can, 22 Nov; `../problems/O20.md`, 23 Nov):

- **T81: the point read off the curve.** The curve's least adds for the computed lump and adds in inverse under a
  common force, exactly, at any noise (the invariance of maximum likelihood). Asked of the point, with units and
  consistency, that composition leaves only the least (E14-1, proof checked). On the data themselves the least does
  not add, like every point before it (0.12%, 3.3%, 28% on the 28 Oct scene).
- **It can be zero or infinite mass.** On one instrument the least is at an end exactly when the summed
  $\mathbf F\!\cdot\mathbf a$ is not positive: half of all series at no signal, 4% for one scalar reading two noise units
  strong. No positive value there keeps composition at the point (E14-2, checked). It is not continuous in the
  readings.
- **Sorted, provisional (Claude):** the 28 Oct reason for taking composition off the point (nothing has it) does not
  hold on the curve, so it returns for the composite computed from the parts, and the point of the E13 output is the
  least on the closed arc. Whether a returned zero or infinity is "a mass" is a question in `../definition/bounds.md`.
  T73's "a mode, so it does not compose" is corrected. B28 is struck as delivered. The equation the work is at is unchanged.
- **T77 (6): what is carried past one instrument** (E14-3, checked). Two blocks on two instruments with the same flat
  curve give opposite verdicts beside one new reading (3.79 kept, 4.68 rejected). The curve carries the score on the
  full type; past one instrument it does not carry the score's variance. The pair adds across blocks and is enough
  for T45's test.
- **ours34 taken across as a probe** (`met/ours34.py`, `tests/test_ours34.py`, as they stand on the branch; Can's request). Not the equation the
  work is at. Its curve, score and point agree with main's code; its two-body sets are not checked. On two scalar readings it widens
  the agreeing pair as well (± 0.64 against ± 0.14; E14's own table): `../problems/O18.md`, 23 Nov; forced under its premise, T82.
- **Left on that branch on 23 Nov:** the results on two-body sets and on the discount (the discount harvested 24 Nov, above).

**Since 22 Nov** (R-2026-11-22-1; the harvest of `explore/e13-unnormalized-evidence`, Can's, 21 Nov; record `../problems/O20.md`):

- **The direction.** E13 proposes a different output: no starting law and no normalisation; the evidence curve, sets of
  candidate masses that keep a stated promise and may be unbounded, the leftover beside them. It is pursued by taking parts
  from the exploration branches into main's slots, each checked first. ours33, `definition/equation.md` and the premise
  list stand as they are.
- **Harvested and checked** (reimplemented on `met.full`'s reading type; an independent simulated world):
  **T73** the curve with no starting law (0/0 is the flat curve, the identity of combination; a zero reading and an
  infinitely noisy one are the same reading; on one instrument the least is the smaller eigenvalue of the 2×2 matrix of dot
  products; the leftover sits beside the curve and not in its shape). **T74** curves of two bodies compose by infimal
  convolution with no starting law; cut at the χ² threshold the composite under-covers at weak signal (0.84). **T75** exact
  conditional tests of a candidate on the full type for any statistic; the scale-free null; the two joined.
- **What the check found** (`../problems/O20.md`, findings; `../problems/O14.md`, 22 Nov). Under the declared Gaussian the
  gap between readings widens nothing, at any size, and only the Gaussian has that property: E13's Door A is the outcome
  Can called wrong on 17 Nov. The joined test gives the far pair 5.5 ± 0.45 where the near pair gets 5.55 ± 0.13, on vector
  readings, with no σ revised and no parameter, and that width stops depending on σ; it is right at every level of
  disagreement and wider than the inputs call for (0.95 rising to 0.998), and it says nothing on fewer than six scalar
  readings, which includes Can's two scenes as given. A zero-safe weight is blind at right angles (the 18 Nov finding from
  the other side). The statistic, the null, the weight, the level and the domain are choices E13 leaves open: under F2
  that is where the direction is most exposed. Three numerical points in E13's text were corrected (T75).
- **Later the same day.** **T74 (6)** (E13 insight 7): the test of a total given two bodies' readings keeps its promise
  at weak signal (0.97 where the raw composite has 0.90), is a one-parameter set at strong signal, and gives the one-sided
  bound beside an unmeasured body. **T76** (insight 9): the weighted scores are exact member by member; the constant
  weight is the only efficient one when every reading is weak, a rising weight survives thousands of times more
  noise-only readings, and no member does both, so exactness selects nothing. **T77** (exploration E2, Codex, with its two
  test files): noise-only readings necessarily move a result under L11's rate, by any procedure (a reading at signal r is
  undone by about r⁴ of them); exact zeros do not, and no row asked more (corrected at night: Can); a set, a p-value curve and a normalised law are too
  little to combine results, and on one instrument the unnormalised curve is exactly enough.
- **In the evening. T78** (exploration E12's scalar proof, Codex; written again and checked): on one scalar instrument a
  pooled weight (count over leftover, capped, times the weak-signal share) gives a law that is zero-safe, consistent at
  L11's rate with a width that covers at its level in the limit, and spread on readings no mass explains. The 17–18 Nov
  candidate therefore has a proof of its good properties there, and a continuum of weights shares them: the first model of
  a part of the premise list, and a proof that this part does not pin the function. Also: a width that covers exactly at
  its level on identifying series cannot be wider when readings disagree; final factors that stay bounded on conflicts
  cannot multiply; what normalising erases is the curve's least value. Two findings against the witness itself: its
  discount fades to nothing as the acceleration is made exact, and its cap for a reading on an axis misfires at a large
  noise ratio (two agreeing readings come out as 0.2 to 15.6).
- **T79** (E12's conditional-ranks note, checked): T45's signed ranks rise by 2Φ(√L − √l) − 1 over a full turn and fall
  by the same, so the exact tests are not one CDF; on the positive masses a share M of a law can be read off them (0 at
  the all-zero experiment, 0.38 for one weak reading, 1 at strong signal). On the old line the starting law speaks for
  the rest; under E13 it is left unsaid.
- **At night. R-2026-11-22-2 and T80: the kind of output is forced.** Can: "if it is the case that every value is
  compatible, it really doesn't matter what you return right?", and the argument against an always-finite interval "seems
  like its almost forced". Written up: from every σ positive, no promised signal and a true statement for every true mass,
  the quoted uncertainty is a set that can be unbounded (the corner result, T45 §4, its proof re-derived); the one
  alternative is truth on average over a starting law, which is the law-and-point output. The set has four shapes decided
  by which channel can be told from zero and moves continuously between them. `definition/type.md` carries both outputs,
  the old one kept; `definition/proof.md` G28 is sorted, provisional. Which set is still open (`../problems/O20.md`).
- **Left on the branches:** E13 insights 5 (superseded by its own 8), 10 (a case study) and 11–13 (mass as a symmetric
  tensor; missed on 22 Nov); all of `explore/e14-ours34-walls` (22 Nov night; not checked); the rest of E12, about forty
  notes read in summary only (`../problems/O20.md` lists them). Board: `../explore/README.md`.

**Since 17 Nov** (briefs B21–B27 merged as delivered; read one at a time, in the order B25, B24, B21, B27, B26, B22, B23):

- **R-2026-11-17-3: a σ is believed as given; how much less an improbable result is believed is computed from the
  readings.** Can's two scenes: two readings of one mass, each ± 0.1, at 5.5 and 5.6, or at 5 and 6. The second must
  come out less sure, without any σ being changed and without a number handed over; g and η "were there to ultimately
  find this value". Measured the same day (`tests/test_believed_less.py`; O14): the exact Gaussian gives both scenes
  ± 0.14, so the discount is not its consequence; g is 1 on both; the squared-score η gives the far pair ± 0.70 (and
  past a gap of 2σ that width no longer depends on σ); the Gram η gives no discount; a handed-over $\nu_{\rm eff}$
  gives one; ours33 with both gives 79 decades. This corrects Claude's reading of R-2026-11-17-1, below.
- **B24, read** (O14, 17 Nov, point 7): a width that keeps its promise without signal must be unbounded there (Dufour),
  so falling back to π on noise is forced and ours33's break is the far-apart pair, not the noise; of three π-free sets
  only T45's passes Z. Its shape tables and source citations are not checked.
- **R-2026-11-17-2: ours30 is not "the current one"; the progress is at ours33.** The pages are re-centred on it. This
  morning's deductions from R-2026-11-17-1 were already ours33's reading level. Added that afternoon: $\nu_{\rm eff}=\infty$
  accepted by `met/ours33.py`, and the latent measure, forced for full-subspace readings inside the case study where
  $\nu_{\rm eff}$ is handed over (provisional).
- **R-2026-11-17-1: the definition computes the consequences of the inputs; doubting an input is outside the problem.** The
  principle stands. Claude's deductions from it that morning do not (R-2026-11-17-3): how well a σ is known is not an input,
  the power form is not out on principle, bounded confidence is required, and "the caller owns the extreme answer" was a
  misreading of "extreme answers are what we are trying to handle".
- **B25, read and checked** (T72; O18, 17 Nov). No error. Consistency and bounded confidence together do not select the
  per-reading body: sign-dependent factors that are no noise-size mixture meet both, in the fixed-size Gaussian world
  only (under a scale mixture with the declared covariance their optimum moves: 2 becomes 1.89). Sorted, provisional:
  the 4 Nov candidate is withdrawn as stated; L24 is the row that selects the cut form, and it is not ruled.
- **B21, read** (O14, 17 Nov): the maximal-invariant likelihood (T69) does η's weak-signal job from the declared noise on
  one instrument (coverage 0.94–1.00 where the flat law has 0.36–0.88), fails Z through its count, and gives no discount:
  the far pair comes out ± 0.139 like the near pair. Spot-checked, not fully.
- **B27, read** (O19, 17 Nov): for one noise ratio the consistency condition holds with N replaced by the number of noise
  components; several ratios have a sharp weighted form; with degenerate covariances no energy or information condition
  suffices. The condition is the signal energy times the signal share diverging. Two claims checked independently.
- **Where the leftover is read** (O14, 17 Nov, evening; scratch on scalar readings, `tools/leftover_at_series_best_mass.py`): read
  at the series' best mass, one number per reading holds its misalignment and its disagreement, and ours30's sign problem goes
  (2.00 against 1.73). The September rule applied at every candidate mass fails on agreeing readings. **Open, a question about
  the goal:** one pooled weight or one per reading (99 agreeing readings and one stray: ± 0.081 against ± 0.022). The
  afternoon's "misalignment assigned, disagreement shared" is withdrawn.
- **B26, read** (O6, 17 Nov): no starting law of the family, except a point mass, is reproduced by lumping two independent
  objects that have it (proof checked). Sorted, provisional: a composite's starting law is an input, and composition
  cannot be equality of laws before data; lumping is a third closed route to a principal member of π.
- **B22, read** (O14, 17 Nov): on one instrument the Bartlett η is exactly the Gram η times expected-over-observed squared
  scores, with one cap on the product. Sorted, provisional: the cap belongs on each factor (a weight never exceeds 1), which
  gives the smaller of the two existing forms: it keeps the discount and covers at least as well as both in B22's 28 cells
  (`tools/eta_two_caps.py`). Not in `met/`.
- **B23, read** (O17, 17 Nov): T71 is sound. Scalar mass is the object's inertia being the same under every rotation and
  reflection; in 2D the reflection is needed, and frame bookkeeping forces nothing. Misalignment is what a real scalar mass
  cannot explain. Sorted, provisional (G10): scalar mass is in the output type.
- All seven briefs of 17 Nov are read. The board has no brief in flight.

**Since 9 Nov** (three exploration branches of Codex's; read by Claude and left on their branches, `../explore/README.md`):

- **The law cannot return to π on pure noise and keep L11's rate** (exploration E10; O15, O19). With reading order
  free, a law that washes out on noise is inconsistent on some identifying series (triangular arrays and one fixed
  history, the median included: both checked by Claude). So the bounded null tilt stays, and "we know nothing" is the quoted
  width's to carry; that statement is unwritten (G28), bracketed by this and B13's corner.
- **No principal member of π from the type or from the null limit** (E9, exploration E10; O6, O11). Noise ratios
  1, 2, 3 give a proper curve volume with no reciprocal centre (checked by Claude); no full-support π on positive
  mass is preserved on average by T42's pure-noise update (not checked). Sorted, provisional: this bars L3′ past one
  noise ratio, not L4; π is declared, centre and shape.
- **Shared signal structure** (E6; a pointer in O16). A joint law of mass and a shared calibrated direction fails T30
  and L19 as written; whether such evidence may enter is unsorted, and no hole depends on it.

**Since 3 Nov** (Codex's exploration and briefs B15–B19, on main since 7 Nov as delivered; **not checked by Claude**):

- **L11 as written cannot be met by any estimator** (T41): true signals $b/\sqrt i$ make the total energy diverge
  (like $\log N$) without ever identifying m. The errors-in-variables literature's condition for a consistent
  slope is that the total signal energy $\Delta_N$ grows faster than $\sqrt N$ (B19: Gallo 1982, Kukush–Van Huffel 2004,
  Shklyar 2018), the same threshold as T42's for the flat Bartlett law and T53's minimax one. So the strong premise
  was mis-stated; **restated 7 Nov (Claude, provisional)** with that rate, the old wording struck in its slot (G25, O19). A
  restatement, not a drop, so not evidence against the working assumption; open: the full type, and the phase-two bin.
- **ours33**, the sixteenth probe (`met/ours33.py`, O18): T48's exponent (ν+k)/2 with T47's normal-score warp in place
  of the power; point the raw median. Break: at small η the warped width is π's tail. **No width exists without π**
  (B16: the evidence alone is improper on every finite series, so π is in every quoted interval; ties the width to O6).
- **G19:** T48's latent measure is forced neither by T36 (B17) nor by the instrument's moments (E5). **G3:** η with T45's
  exact conditional score variance still misses its small-N target (B15). **Composition:** under ours33 the warp's order
  relative to the pushforward changes composite coverage, 87.75% against 91.75% (B18), as T51's non-commutation predicts (G27).
- Left on the exploration branches, not harvested: T54–T68, the joint, score-law and anchor line (`../explore/README.md`).

## The equation the work is at: ours37e (R-2026-12-14-1)

Not the definition. Stated in `../definition/equation.md`; its record is `../problems/O18.md` (12 Dec), and the proof of
its level for one body is T89.

- **Inputs.** Per reading: measured force and acceleration (any values, zero included), an error covariance, a declared
  candidate subspace, a window. Declared once: the level, before the readings are seen.
- **The evidence.** $K(m)=\sum_iK_i(m)$, with $K_i$ the reading's squared distance from the candidate mass in noise
  units; the count $n$ of noise components; the leftover, the curve's least.
- **The quoted set.** At each candidate, hold the fitted part of the readings fixed, redraw the leftover noise and refit.
  Keep the candidate when the refit rises above its best mass by at least the observed rise in more than 5% of draws. The
  best masses always stay.
- **The point.** Where the curve is least; at a tie, a marked convention.
- **Exact inputs** (sigma = 0) go to a separate three-way check: one mass, no mass, every mass.

```python
from met.ours37e import Reading, ours37e, p_value

# four 3D readings that disagree about m; sigma_F = 0.2 N, sigma_a = 0.1 m/s^2
F = [[4.0, 0.3, 0.0], [6.1, -0.2, 0.1], [1.0, 0.8, 0.0], [3.0, 0.1, -0.2]]
a = [[2.0, 0.0, 0.1], [2.0, 0.1, 0.0], [0.6, -0.4, 0.0], [1.0, 0.0, 0.0]]
cov = [[(0.2**2 if i < 3 else 0.1**2) if i == j else 0.0 for j in range(6)] for i in range(6)]
readings = [Reading(f, x, cov) for f, x in zip(F, a)]
r = ours37e(readings)                    # level=0.95
r["point"], r["intervals"], r["k_min"], r["n"]
# 2.6262, [(2.4199, 2.8554)], leftover 60.71 on 12 components
p_value(readings, 2.0)                   # 4e-11: 2 kg is excluded
# one all-zero reading keeps every mass, [(0.0, inf)]; its point, 2 (the scale), is marked as a convention
# (checked 2026-12-14)
```

## History: ours33 (17 Nov to 14 Dec, R-2026-11-17-2)

The probe the work was at. Stated in `../definition/equation.md` at commit `ba637c0`; its record is `../problems/O18.md`
(4 Nov and 17 Nov).

- **Inputs.** Per reading: measured force and acceleration (any values, zero included), an error covariance, a declared
  candidate subspace, a window. Declared once: the starting law π with its centre c. Handed over, and so a case study
  and not the definition's input (R-2026-11-17-3): $\nu_{\rm eff}$ per reading, ∞ for no reading-level discount.
- **Per reading.** $\ell_i(m)=-\tfrac12(\nu_i+k_i)\log(1+K_i(m)/\nu_i)$, with $K_i$ the reading's residual at $m$ in noise
  units and $\nu_i$ a number handed over (the case study, R-2026-11-17-3; ∞ gives the Gaussian factor).
- **Raw law and point.** $p_0(m)\propto\pi(m)\prod_ie^{\ell_i(m)}$ on $m>0$; the point is its median.
- **Report.** η = min(1, curvature / J) at the series' best line; the quoted interval is the raw law's quantiles at
  ranks $\Phi(\mp z/\sqrt\eta)$. η never moves the point and is never a power on the law. **This is where it breaks.**
- **Exact inputs** (sigma = 0) go to a separate three-way check: one mass, no mass, every mass.

```python
import math, numpy as np
from met.full import Reading
from met.ours33 import ours33

# four 3D readings that disagree about m; sigma_F = 0.2 N, sigma_a = 0.1 m/s^2
F = [[4.0, 0.3, 0.0], [6.1, -0.2, 0.1], [1.0, 0.8, 0.0], [3.0, 0.1, -0.2]]
a = [[2.0, 0.0, 0.1], [2.0, 0.1, 0.0], [0.6, -0.4, 0.0], [1.0, 0.0, 0.0]]
cov = np.diag([0.2**2] * 3 + [0.1**2] * 3)
r = ours33([Reading(np.array(f), np.array(x), cov) for f, x in zip(F, a)], c=2.0, nu_eff=10)
r["point"], r["interval"], r["raw_interval"], r["eta"]
# 2.8138, [2.044, 3.501], raw [2.4096, 3.1539], eta 0.292
# nu_eff=math.inf (no reading-level discount): 2.6262, [2.068, 3.386], raw [2.4203, 2.8549], eta 0.119
# all-zero readings return c = 2 (checked 2026-11-17)
```

**Where it stood (17 Nov).** The work is at ours33 (R-2026-11-17-2; `definition/equation.md`), and what it is short of
has a name since this afternoon (R-2026-11-17-3): **how much less a result is believed when its readings are improbable
under their σ's.** That amount is the definition's to produce, from the readings, by an exact rule, with every σ believed
as given; nobody hands it over. The pages hold three partial mechanisms for it: g (ours30) reads one reading's own misfit,
η reads the disagreement between readings, and ours33's $\nu_{\rm eff}$ is a number handed over, which makes ours33 a
case study. ours33 stacks the last two and discounts the same improbability twice (`problems/O14.md`, 17 Nov).
`definition/proof.md` opens with what is to be proved, part by part. By part:

- **The input type:** settled, apart from errors shared between readings (O16).
- **What one reading contributes:** the Gaussian evidence at the believed σ and a discount for improbability. No form of
  the discount is forced. ours30's g is bounded but inconsistent at fixed signal (G22); ours33's factor is forced only
  inside the case study where $\nu_{\rm eff}$ is handed over, for readings with the full subspace (17 Nov, provisional:
  G19, O18); the exact Gaussian alone gives no discount.
- **How much the series counts:** ours33 computes η from the fitted curvature over the squared scores and applies it as
  a widening of the report, never as a power. η does two jobs: the weak-signal correction, whose target is known (O14,
  4 Nov), and the discount for improbable readings. Its estimate and its form are open (G3, G24, G26): 1/99 on two
  readings that agree, once the handed-over $\nu_{\rm eff}$ has already widened the law.
- **The starting law:** the family is forced and no member is; two routes to a member closed on 9 Nov (O6).
- **The point:** a family of location functionals of ln m; the median is the one in `met/` (G6).
- **The quoted width:** ours33's break. When the evidence is weak its interval is the starting law's tail; what the
  width is, and what it promises on noise, is not written (G28).

Two rungs the proof leans on are not fixed in VD-Newton: R3 (persistence, lumping) is unwritten and R5 (Newton III)
is provisional (`definition/ladder.md`). 19 theorem files, ten on the path, still say "carried from the records"
(G15). The holes are typed in `definition/proof.md` §5, and that table is the queue.

## History: ours30 (29 Oct to 17 Nov, R-2026-10-29-1)

Its per-reading misfit weight is one attempt at the discount (R-2026-11-17-3); it fails consistency at fixed signal (G22).
What follows is ours30 as it was stated; the code still runs.

Inputs per reading i: measured force and acceleration (any values, including zero),
an error covariance with every declared sigma > 0, a declared candidate subspace,
and (since 10 Oct) a window. Declared once: the starting law pi with centre c.

- **Law.** p(m) ∝ pi(m) · exp( eta · Σᵢ gᵢ Hᵢ(m) / 2 ), where Hᵢ is reading i's
  explained energy in noise units, gᵢ = min(1, κᵢ/Q₊ᵢ) weights it by its own misfit at its
  best **positive** mass Q₊ᵢ (κᵢ = kᵢ − ½), and eta = min(1, curvature / J) is the Bartlett
  power, with J the sum of the readings' squared scores, both taken at the series' best line
  on the whole projective line of slopes (eta = 1 when J = 0). It measures the series'
  own disagreement about m. ours29, the state before (30 Sept to 29 Oct), had gᵢ = min(1, ν/Qᵢ),
  ν = kᵢ − 1, on the whole-line misfit Qᵢ, which cannot see the sign of F·a.
- **Starting law.** Half-Cauchy, pi(m) = c / (c² + m²), with c = s = sigma_F / sigma_a
  by default (L3′, not yet ruled).
- **Point (since 28 Oct, provisional).** m̂ is the law's median (T35; L23 proposed;
  O2). Reported with the quoted interval (eta applied) and the raw law's interval beside it.
  The old readout, E[|F\*|] / E[|a\*|] over the candidates on the stacked length (T10),
  is kept as `readout` for comparison; it fails Z and reads the instrument's s.
- **Exact inputs** (sigma = 0) go to a separate three-way check: one mass, no mass,
  every mass. "Undefined" exists only there, at exact 0/0.

Stated in `../definition/equation.md`; the explainer for VD-docs is equation note d3
(`../outbox/VD-docs/`). ours29's defining record:
`noise_vs_signal/ours29_misfit_weight_and_bartlett_power_2026-09-30.md`. Premises and theorems:
`../definition/` (split from the lemma list d4).

**Run it.** In `met/` (isotropic or per-axis noise only), from the repo root:

```python
from met.analyst import estimate

LAW = {"reference": "cartesian2", "nuisance": "radius"}
OURS30 = {"rule": "likelihood_product",
          "prior": [{"uniform_angle": {"center": "first_reading"}}],
          "misfit": "kink", "positivity": True, "calibrate": "bartlett"}

# four 3D readings that disagree about m; sigma_F = 0.2 N, sigma_a = 0.1 m/s^2
F = [[4.0, 0.3, 0.0], [6.1, -0.2, 0.1], [1.0, 0.8, 0.0], [3.0, 0.1, -0.2]]
a = [[2.0, 0.0, 0.1], [2.0, 0.1, 0.0], [0.6, -0.4, 0.0], [1.0, 0.0, 0.0]]
estimate(F, a, 0.2, 0.1, ["median", "interval_95"], law=LAW, combine=OURS30)
# median 2.6451, interval_95 [2.0911, 3.4004]   (the third reading: g 0.079; eta 0.12)
# ours29 (no positivity): 2.6454, [2.0914, 3.4009] (g 0.064)
# without misfit and calibrate: 2.6262, [2.4203, 2.8549];
# the tempering widens the interval because the readings disagree
# all-zero readings return s = 0.2 / 0.1 = 2 (checked 2026-10-24 and 2026-10-29)
```

The returned dict also carries an `unresolved` flag.

**The full input type** (any covariance with cross-channel correlation, a declared subspace)
is `met/full.py`, for one series:

```python
from met.full import Reading, isotropic, ours30
r = ours30([Reading(F_i, a_i, Sigma_i) for ...], c=2.0)   # c is required: pi is an input
r["point"], r["interval"], r["raw_interval"], r["eta"], r["g"], r["Q_plus"]
# ours29(...) gives the state before 29 Oct; r["readout"] is the cloud readout, kept for comparison
```

The window is carried on each `Reading` but not used by the equation (T33). The batch
pipeline, presets and world still take isotropic and per-axis noise only.

**The forward model (2 Nov, Can's ask: "given F, a, … what distribution of noise would we get").**
`met/forward.py` holds the truth still (true pairs, Σ believed, optionally T37's ν_eff size) and
returns the draws of every noise measure the equations read, computed by met.full's own code:
E, H and K at the true mass, Q, Q₊, g29, g30, each reading's own line; per series K_total, η
(flat, ours29, ours30), curv, J, the series' line. The noise vector itself is returned split into
its three channels in the noise metric: latent (k), score (1, signed), misalignment (k − 1),
each exactly N(0, vI) at every nonzero push. For isotropic channels the laws depend only on
k, the push, the true line's angle atan(m₀/s), N and ν_eff (`invariants`). Exact reference
laws beside the draws (`reference`, `null_misfit`, `null_positive_misfit`,
`boundary_positive_misfit`); `tests/test_forward.py` checks them, B02's quadrature, and the two
engines against met.full.

```python
import math
from met.forward import forward, from_invariants, on_line, summarize
r = forward(from_invariants(3, push=4.0, angle=math.radians(45), readings=20), draws=4000, seed=1)
summarize(r)["Q_plus"]["mean"], summarize(r)["tempered30"], r["eta30"].mean()
r = forward(on_line(2.0, [[1, 0, 0], [0.5, 0.2, 0]], 0.2, 0.1), draws=4000, seed=1, nu_eff=10)
```

The table over that grid: `python -m met run presets/forward_noise_measures.yaml` (252 cells, 1 min).

**Pressure tools (Codex, 26 Oct).** `met/inspection/` inspects saved cases (any covariance,
declared subspaces, several readings) against independent geometry and justified checks,
with replayable reports: `python -m met inspect presets/inspection_cases.yaml`. Three studies
use it or its predecessors, all serial (`--workers 1`), no equation change:
`presets/misalignment_shrinking_noise.yaml`, `presets/misalignment_positive_boundaries.yaml`,
`presets/inspection_noise_paths.yaml` and `presets/inspection_prior_paths.yaml`. Their
findings live in `../problems/O13.md` (the sign of F·a, laws escaping to both boundaries
under a steady point) and `../problems/O2.md` (the perpendicular reading: law exactly π,
cloud readout R(c) ≠ c). T32 carries the positive-domain bounds.

**Real data.** `met/robot.py` turns VD-Newton's robot runs into `Reading`s: calibration
re-derived (matches the lab's `robot_cart.json` to 1e-12), both channels averaged over one
window each, IMU lag 8416 µs, budget = steady-state variance over the window's sample count
plus the calibration residual as a floor (Claude's declaration). `python tools/robot_run.py`
prints the table (ours30; `--equation ours29` for the table before 29 Oct). On 1-baseline
with 0.2 s windows ours30 gives median 0.9213, [0.9145, 0.9282] (ours29: 0.9213,
[0.9137, 0.9290]), against the static calibration mass 0.9323 (strict xfail under both);
static orientations held out give 0.9302 and 0.9320 and cover it. Why the dynamic runs
miss is O16. The calibration-side budget (autocorrelated white part, static rotation; B01, `--white`,
`--rotation`, `--matrix`) does not close it, so the miss points at error shared between readings.
The robot is a testbed for probes, not the experiment check (R-2026-10-31-1).

## Where the truth lives

| Question | Authority |
| --- | --- |
| What has been decided | Can's rulings, quoted verbatim with a date in the records. A dated ruling beats any summary of it, including this page. |
| What the premises are and what they force | The lemma list (`vd-docs-context/mass_estimator_lemmas_2026-10-10.md`, provisional). It lags one ruling: see Gaps. |
| What the code computes | `met/`, checked by `tests/`. |
| Whether a record's number is reproduced | `tests/test_reference_records_*.py`. A disagreement is a strict xfail naming both numbers (README rule 5). |
| How a study was run | Its preset in `presets/`, seed inside. |

The canonical copies of the decision records and the two notes live in VD-docs
(public). `vd-docs-context/` holds read-only copies. Only decisions go back, through
`../outbox/VD-docs/`.

## The breakthroughs still needed

For ours37e, the equation the work is at (R-2026-12-14-1), what is needed is in `../problems/O20.md`: a requirement that
selects which false masses a rule at the level excludes, the point at a tie, and two bodies with an unknown split. The
three items below belong to the law-and-point probes.

### Closed 29 Oct: the sign of F·a (ours30)

ours29's misfit Q was taken on the whole projective line, so an anti-parallel pair had $Q=0$ and
full weight, and T30's bounded-confidence requirement failed there (`tests/test_sign_fork.py`,
strict xfail, kept as ours29's record). Sorted 27 Oct as a wrong premise (L8's count omits L1's
inequality); the misfit is the smallest error under the law, $m>0$ included (R-2026-09-07-1), so
it is $Q_+$; the numerator is O12's meaning read without a size, $k-\tfrac12$ (O13, 29 Oct).
**R-2026-10-29-1** switched the definition to ours30. The value $k-\tfrac12$ is proved (T38, 31 Oct); owed:
κ under a general covariance (unknown yet), only if G18 keeps O12's meaning. **31 Oct (B05):** the
fix costs consistency: a weight that sees the sign is correlated with the score, so ours30 fails L11 at
fixed per-reading signal as N grows; ours29's sign-blind weight does not (G22, a sort owed).

### O2: the readout (the median is provisional; 6 Nov: L23 does not force it, G6)

The three requirements were composition at the point (L5, L14), Z at the point (never ruled:
R-2026-10-29-2) and a value, c, at the all-zero experiment. Sorted 28 Oct (`../problems/O2.md`): under L19 the
point can only be a functional of the law of m; no law functional meets L5 and L14 at the
point on spread laws (Jensen; the law has no mean, T19); and on data no point meets either
at finite noise, the cloud readout and the median alike (lumping 0.27% strong, 21–23% weak;
common force 5.8% strong, 90% weak). So point-level composition at finite noise was the
mis-stated premise (TASK §3, outcome 3): the rungs commit exact values. **R-2026-10-28-1**
restates L5 and L14 at the level of the law in three clauses (exact inputs add; the
composite's law is computed from the parts' laws; a new measurement of the composite must
be consistent with it, as coverage), checked by `presets/composition_coverage.yaml`: both laws
cover at ~95% and overlap 99% wherever the parts do.

What is left for the point: Z-exact (every law functional is, T24), c at the all-zero
experiment for every c, the swap and units. Those leave a family of location functionals of
ln m. **L23** (proposed: the point commutes with every increasing reparametrisation, as T31
already asks of η) picks a quantile, and the swap makes it the **median** (T35, tested).
`met/full.py` returns it as `point`; the cloud readout (T10) stays as `readout` for
comparison, since it fails Z and reads the instrument's s.

The six-candidate table and the measurement-coarsening bridge (Codex, 28 Oct, in O2) are the
record of the candidates under the old point-level reading: on T4's full finite-law domain
every size rule fails composition or point Z; and fitting the summed measurements differs
from the pushforward of one joint law, which is why clause (c) asks for consistency, not
equality. **6 Nov (Claude, provisional; G6):** as a forcing argument L23 is mis-stated: it asks for
ordinal-scale invariance, and mass's commitments make it a ratio scale. Units and the swap leave the
reflection-equivariant location functionals of ln m, of which the robust ones remain; the point is a family, and
the median is the member in `met/`. Still open in O2: that sort, and whether the point must be continuous at the
all-zero experiment.

### O6: the shape of the starting law

Forced: symmetric under m/c ↔ c/m (L4), counted once (T7), declared before data
(T20), unit-covariant (L3). Free: any m⁻¹ g(ln(m/c)) with g even. The current
half-Cauchy is uniform in the angle the noise defines. Under ours28's model T28 found
the reference prior on mass to be uniform in that angle (the half-Cauchy, at c = s);
under ours29 it says only that pi's reference form does not depend on a size law, and
the Jeffreys-check record judged the agreement not to be evidence for the principle.
Only weak-signal answers depend on the shape. Under F2 it needs either a forcing
argument or a ruling that records it as a parameter of an alternative mechanics.

**9 Nov (E9, exploration E10; `../problems/O6.md`):** two routes to a forcing argument are closed. The geometry of the
declared instruments does not give a member of the family past one noise ratio, and the pure-noise limit selects
nothing. What is left is the question about the goal in `../definition/bounds.md`: whether a declared shape is a
branch cut or an alternative mechanics.

## Other open items

Queued for other agents (Codex), sorted, one deliverable each: `../briefs/README.md`.

| Item | Kind | One line |
| --- | --- | --- |
| O4 | proof | Gaussian noise forced? B05 (31 Oct): neither stated route forces it; L13 stipulated, conditionally forced by Herschel–Maxwell; the consistency route found G22 |
| O5 | proof | Write out the betweenness representation step behind T21 |
| O7 | ruling; part sorted as input (27 Oct) | Does Z cover zeros beside a signal? Separately: Z for mass and Z for noise split by whether Σ is declared exact or up to a scale. **24 Dec (R-2026-12-24-1):** Z was provisional and was replaced; nothing is owed for ours37e (`../definition/body_at_rest.md`) |
| O9 | ruling | Is the window the criterion for one reading versus several? (proposed 10 Oct) |
| O11 | ruling | Does the default centre reference the instruments only (L3′), and is the swap-of-declarations premise accepted, which gives c = s for one noise pair? The several-instrument and anisotropic cases: sorted 9 Nov (Claude, provisional), declared, not derived |
| O13 | ruling; sign fork closed (ours30, 29 Oct) | Is anything more owed for readings that contradict each other? The sign of F·a: closed by R-2026-10-29-1 (g on Q₊, numerator k − ½; the value proved, T38) |
| O14 | proof | eta at small N: a correction that counts effective readings. The 26 Oct second noise channel is superseded by T36 (29 Oct). **30 Oct sort (provisional):** g and η are noise scales, per reading and per series, on an unwritten declaration that Σ is a floor; which levels a caller declares exact / floor / unknown is an input; G13 sorted |
| O15 | proof | Is the bounded null floor the best any law can do? **9 Nov (exploration E10):** an order-free law consistent at L11's rate cannot remove the null tilt; what the quoted width promises there is G28 |
| O17 | ruling and research | Mass as a metric: is isotropy of inertia (L22, proposed 27 Oct, read as a clause of L1) a premise; what it buys. On a tensor-mass world ours29 returns a confident pseudomass, not "no mass" (Codex, 27 Oct), so isotropy has to be declared |
| O20 | output type; a harvest in progress | A law and a point, or the evidence curve with sets beside it (the E13 direction, R-2026-11-22-1). T73–T75 harvested and checked 22 Nov; the point sorted 23 Nov, provisional (T81); a weight on each reading's score closed and the discount forced only under one unknown common scale (T82, 24 Nov); which world the level is promised in is asked in `bounds.md`; findings against the rows in the file |
| O19 | proof; premise sort | What growth of signal makes L11 attainable? T41: divergent total energy is not enough for any estimator; B19: the literature's rate is $\Delta_N/\sqrt N\to\infty$ (= T42, T53); L11 restated with it 7 Nov (Claude, provisional; G25). Open: the full type, the row's quantifiers, and (9 Nov) that the rate holds only beside a law that keeps its null tilt |
| O16 | fork (input, Claude's sort) | Errors shared across readings have no slot in the type. On the robot: the static rows show a real 1.15° force–IMU misalignment, but neither it nor a lever arm explains the miss, and the white budget is understated 2–19× by autocorrelated samples (28 Oct). Next: the budget from calibration-side data and the rerun (briefed), then the slot |
| L13, L18 | ruling | Confirm "the noise model is forced Gaussian, the data need not be"; is the subspace an input? |
| E10 | ruling | Does the VD entry still name the estimator without supplying it, now that composition forces the readout? (ours26 sweep §3.2) |

## Gaps (as of 2026-10-24; 27 Oct additions marked)

- (29 Oct) `tools/eta_sign_check.py` (T31) is a seeded script, not a preset kind of `met run`. (7 Nov) So are `tools/readout_gap.py` and `tools/cloud_readout_vs_median.py` (O2). (30 Oct) So is `tools/ours31_coverage.py` (O18), and (4 Nov) `tools/eta_vs_size_law.py` (O14).

- (27 Oct) L22 (isotropy of inertia) and T34 are Claude's, from the 26 Oct scratch session,
  whose two toy scripts (`comp.py`, `qnoise.py`) were not kept; numbers from them are marked
  "toy" in O14, O16, O17.

- The lemma list d4 still shows O1 open; the 29 Sept ruling closed it. The living layer
  records O1 as closed; d5 of the lemma list, when Can wants one, is generated from
  `definition/` (`python tools/audit.py --table`).
- Three of the 33 theorems have no full test (`python tools/audit.py`): T6 (the Herschel–Maxwell
  step is a derivation), T21 (a derivation; its representation step is O5) and T27 (needs a
  declared world of signals, which ours29 does not have). Their files say why.
- L3 (units covariance) is used by T14's argument but no theorem's From line cites it.
- The current equation note in VD-docs states ours25b, five equation states behind
  (ours26 to ours30), and its many-reading step rests on the strong form of axis
  splitting, ruled false on 29 Sept (L8). (29 Oct) Draft d3, for ours30, is in
  `../outbox/VD-docs/`, not yet carried to VD-docs.
- The ours29 record says "eta never moves the law's peak". With pi included the code
  moves it (ln m 1.1181 with eta 0.403, 1.2181 with eta 1). The likelihood part alone
  peaks at ln m 1.3181 for both, so the peak moves only because eta changes pi's
  relative weight: the record's sentence is wrong, not the code. Strict xfail.
- ours29 and ours30 have been run on the robot data only (Zenodo 10.5281/zenodo.11096791, CC-BY 4.0,
  in `../legacy/vd-newton-lab/raw/robot/`), not on the cart data. The robot's dynamic
  readings carry error beyond the declared budget (O16); no budget is ruled.
- The three strict rotation xfails in `tests/test_reference_records_ours29.py` sit near
  their 3e-8 bound (numpy 2.5.3 gives eta +3.3e-8, readout +6.0e-8, median +3.2e-8), so on
  another numpy or CPU one could pass, and so fail. The golden-output test no longer has
  this problem: it checks zero differences against 1e-7 (`ZERO_BOUND`), not their digits.
- ours25 (the sandwich, kept only for comparison) decides between the full law and the
  prior on rounding noise for some series. When a series' best line is at negative mass,
  its peak search on m > 0 ends at the grid's edge, where the law is flat to about 1e-8 and
  the finite-difference curvature H is the size of per-reading rounding (example: preset
  ours29_noise_vs_signal, cell c065, 4 replicates, series 3: H = 4e-9, so w lands on the
  1e-6 floor or on 1 depending on summation order). Found 24 Oct while making the batch law
  faster; the sandwich's search was left reading by reading so its recorded numbers stay
  reproducible (`sandwich_weight`'s docstring). Not a fork of the definition: ours25 is not
  the equation.
- `ratio_of_means_rss` in the batch pipeline depends on which series share a batch, at about
  1e-12 relative: `stacked_cond_alpha` picks the weighted route for the whole batch when any
  series has several noise pairs, so batch_elements can move a last digit. Older than the 24 Oct
  speed work (found by its review); the law itself is now chosen per series.
- The 10 Oct check script behind T32 is not yet kept (pending since 10 Oct).
- The reproducibility inventory still cites VD-Newton paths for scripts now in `../legacy/`.

## Read first

0. [Stage 1](../START_HERE.md) starts with [the task](../TASK.md) and guides the first
   reading of the original arguments. [Stage 3](../HOW_WE_GOT_HERE.md) follows the discoveries
   through the one-body test. Continue with [the goal](../GOAL.md#0-short-form)
   for the present success condition. [The full source index](motivation/README.md)
   includes the declarative-programming account and the audits.
1. This page. Then `../definition/equation.md` and `../definition/theorems/T89.md`: the equation the work is at and the
   proof of its level for one body. Then `../definition/theorems/T36.md`: the frame everything is written in (the
   reading space, its noise metric, a mass as a subspace, one residual).
2. `../definition/bounds.md`: what Can's corrections have said the goal means, as Claude reads it, and the open
   questions about the goal (7 Nov). Then `../definition/ladder.md`: which commitment of the version removes which freedom, and
   what is left. Then `../definition/premises.md` and `../definition/theorems/README.md`: what is claimed and
   what it rests on. `../definition/proof.md` is the chain from the type to ours30 and a table read against ours33, with
   the holes typed; it has not been re-read against ours37e.
3. `../problems/O20.md` (its December sections) and `../problems/O18.md` (12 Dec): what is open for ours37e.
4. `../rulings.md`: what Can has decided, in his words.
5. Then, only as the files above point at them: the lemma list d4
   (`vd-docs-context/mass_estimator_lemmas_2026-10-10.md`, the source the living layer was
   split from), the ours29 record, the undefined-mass record, and the 10 Oct units-and-axes
   record (the newest idea; aligned case only).

## Map of docs/

| Where | What | Tier |
| --- | --- | --- |
| `motivation/` | Curated bundle of 16 motivating + declarative-PL/normal-form source records (from `VD-docs` and `docs/`) plus `declarative_pl_retelling_2026-12-11.md` and reading guide | read first |
| `vd-docs-context/` | Copies of the 12 decision records and the current lemma and equation drafts | read first / reference |
| `noise_vs_signal/` | The work that produced ours29: misfit weight, Bartlett power, null series, ours28b | current work |
| `ours29/` | A pointer README only | pointer |
| `credit_and_originality_of_the_mass_estimator_2026-09-26.md` | What is borrowed (the law: Lindley–Beale, Liseo) and what is new (the selection principles) | reference |
| `mass_estimator_reproducibility_inventory_2026-10-01.md` | Which numbers can be regenerated, and from what | reference |
| `papers/` | Published papers, local only (not in git); `papers/README.md` has the citations | reference |
| `README_of_the_discussion_before_2026-10-22.md` | The history of this material in date order, with every relation | history |
| `ours26/`, `ours27/` | ours26 to ours28 working states | history |
| `mass_estimator_equation/` | The 21 Sept equation (ours21) with its spec, PDF and standalone code | history |
| flat `*_2026-09-*.md` | September work-state records (ours24, ours25b, axis splitting, priors, von Mises, combination) | history |
| `disagreement_rule_mass_estimator_trace.md`, `mass_estimation_zero_zero_two_cases.md`, `median_based_estimator_inertial_mass.md` | Records of 27 Aug to 5 Sept: the exact/measured split, the two zero-zero cases, and the median candidate | history |
| `literature_review/`, `unsanctioned/` | Output of one Codex session, 6–8 Sept, kept but never adopted | history |

## Keeping this page true

- Update this page in the same commit as the change: a new ruling, a new equation
  state, an open item closed, a change to the law in `met/`.
- When this page and a dated ruling disagree, the ruling wins: fix this page and say so
  in the commit message.
- Add one line to the log below at the end of any working session.
- A session writes into the living layer only: a theorem file, a problem file's attempts,
  a ruling appended to `rulings.md`, a test. It does not write a new record. If a result
  fits none of those slots, say so here under Gaps rather than inventing a fifth kind.
- Start a session by reading this page and running `python tools/audit.py` and the tests;
  say which mode the work is in (generation or pressure).

## Log

- 2026-12-25 (Claude, B30; `claude/b30`). T116 (8) settled: a level asked at each size of leftover gives the level given $U$ and the leftover (proved), and does not by itself force the rule. It is forced if and only if larger rises are dropped first among redraws with the same $U$ and leftover, the premise (LR): named, not adopted. Five rules that meet the requirement and decide other readings differently are in the page and in `tests/test_b30_forced.py`; T90's conditions do not supply the premise. The leftover's law, given the size of the push, is free of the true mass on one geometry over every direction; on the arc it is not (by up to about 0.12, near an end), nor on two geometries. O20's line that the fork closes holds for the scores of (7), read only through the rise, the leftover and the energy along the line; that larger rises go first is a further premise. Suite 3,669 passed, 42 skipped, 39 xfailed; audit unchanged.
- 2026-12-25 (Claude, at Can's word; `claude/leftover-held-fixes`, on `claude/b29`). The six inputs on which `met/cut_given_leftover.py` was wrong are repaired and are tests now; the rule is unchanged. Two drafts were attacked by agents: the quoting code now reads a candidate from the best mass and its cost instead of the three sums (sets come out whole to a push of 1e10), and for readings that oppose each other it closes in on the mass where thin pieces occur. Readings that miss every allowed mass by more than 3e5 noise units are refused. Checks and limits in T116, "The code repaired". Suite 3,651 passed, 42 skipped, 39 xfailed; audit unchanged.
- 2026-12-24, later (Claude, B29; `claude/b29`). T116 checked: the level (1) and every formula of §3 for a mass inside the arc stand, against a derivation made without sight of the file. Two sentences do not: for one 3D reading the leftover does enter on the arc ((4)), and at a strong push the rule agrees with ours37e only when the leftover is small beside the push and both ends of the arc are far ((5)). The tail agrees with two evaluators that share no code to 8e-11 on 1,200 cases. `met/cut_given_leftover.py` is wrong on six kinds of input, the first being a push above about 1,800 noise units, where the quoted set can come back empty; left as it is, one strict xfail each. The level at 50, 10, 5 and 1 percent by fifths of the leftover: `tools/level_by_leftover.py --levels`. Suite 3,611 passed, 42 skipped, 45 xfailed; audit unchanged.

- 2026-12-24 (Claude, at Can's request; R-2026-12-24-1; `claude/body-at-rest-2026-12-24`). "A body at rest changes nothing" was provisional and was replaced; it is not a condition on the equation. New page `definition/body_at_rest.md`. Recorded in `rulings.md`; one paragraph in `CLAUDE.md`; `START_HERE.md` section 4 corrected; dated notes on row L20 (`definition/premises.md`, `GOAL.md`), in `definition/equation.md`, `definition/bounds.md` (one question answered), O7 and its rows, `docs/motivation/README.md` and the declarative retelling. The 16 copied sources, `TASK.md` and the old ruling entries are unchanged. No equation, theorem or code changed.

- 2026-12-18, later (Claude, at Can's word; R-2026-12-18-1). The share is asked at each size of leftover; T116's rule meets it and is extended before it is named. Recorded in `rulings.md`, row S of `GOAL.md`, one line of `CLAUDE.md`, `definition/bounds.md`, `definition/equation.md`, T116 and O20. Briefs B29 (the proof checked), B30 (forced or not), B31 (mixed error shapes), B32 (two bodies) queued. T116's literature paragraph written after a search: Zhang (1994) has ours37e's construction for a positive slope with the error size unknown; the rule with the leftover held was not found.

- 2026-12-18 (Claude, at Can's request; `claude/level-by-leftover-2026-12-18`). T116, a probe: the conditional rise test held at the leftover the readings had. `met/cut_given_leftover.py`, `tests/test_t116_leftover_held.py` (16), `tools/level_by_leftover.py` (seeded; about a minute), the opt-in rule `leftover_held` in `tools/success_test.py`; a section and two questions in `problems/O20.md`, dated notes in `definition/bounds.md` and `definition/equation.md`. The equation, the premises and `rulings.md` are unchanged.

- 2026-12-14 (Claude, at Can's word; R-2026-12-14-1). The equation the work is at is ours37e: `definition/equation.md` restated; `CLAUDE.md`, `GOAL.md`, `README.md`, `HOW_WE_GOT_HERE.md` and this page re-centred on it, and the instructions that made the discount the job rewritten; the question of 2 Dec in `definition/bounds.md` answered. No code, premise or theorem changed. `definition/proof.md` and `definition/premises.md` not re-read against ours37e.

- 2026-12-14 (Codex). Added the [third Layer 1 review](CoupledBodyClaims.md). Reconciled T74, T81 and T94 with the Lean results. The point convention and Layer 2 choices remain open in [O20](../problems/O20.md).

- 2026-12-14 (Codex, `codex/shared-acceleration-check`). Checked the [T74](../definition/theorems/T74.md) boundary and the [T94](../definition/theorems/T94.md) coupled models, including a [seeded conservative comparison](../presets/ours37e_shared_total.yaml). No equation, premise or ruling change.
- 2026-12-13 (Antigravity, at Can's request). Added [`layer1_layer2_sig_figs_and_e27_pruning_2026-12-13.md`](layer1_layer2_sig_figs_and_e27_pruning_2026-12-13.md) framing the Layer 1 / Layer 2 split via significant figures (level + reporting priority as display inputs), separating lossy compression from full-record walls and Hubble-tension model doubt, and mapping how to prune E27 (`T104`–`T115`); linked from `problems/O20.md`. Not a ruling; no equation or premise change.
- 2026-12-13 (Antigravity, at Can's request). Reverted Stages 4–5B (`0c24d4e`, `ed56b04`, `3984ec8`: E12–E22 re-harvest `T95`–`T103`, `met/repeat_moments.py`, and their harvest tests) while keeping the `met/ours37e.py` absent-companion running-minimum fix (`tests/test_ours37e_absent_companion.py`) and updating `HOW_WE_GOT_HERE.md` links. No equation, premise or ruling change.
- 2026-12-12 (Codex). Added [Stage 3](../HOW_WE_GOT_HERE.md) on the path from vector fits to the conditional test, with E27 marked as separate exploration. No equation, premise or ruling change.
- 2026-12-12 (Codex). Added the [Stage 1 reading path](../START_HERE.md) through the motivation sources. No equation, premise or ruling change.
- 2026-12-12 (Codex, pressure, `codex/harvest-03-two-body`). E24–E26 on the unknown split, T92–T94 and O20. Corrected the E26 trigger bound and checked three coupled projections. No ruling or equation change.
- 2026-12-12 (Codex, pressure, `codex/harvest-02-ranking-state`). E25 ranking and E26-4 checked in T90, T91 and O20. Two-body calibration and coupled protocols remain on the source branches.
- 2026-12-12 (Codex, pressure, `codex/harvest-01-ours37e`). PR 8 and E24 one body, T89, O18/O20, three seeded studies and the strict T87 point counterexample. No ruling or equation change.
- 2026-12-11 (Antigravity, at Can's request): added `docs/motivation/` — curated bundle of 16 motivating and
  declarative-PL / normal-form source records gathered verbatim from `VD-docs@dff7227f` (8 files not previously in this repo)
  and `docs/` / `docs/vd-docs-context/` (8 files), with `SHA256SUMS`, the `declarative_pl_retelling_2026-12-11.md` synthesis,
  and a reading guide / specification-vs-categoricity audit in `docs/motivation/README.md`; pointed `CLAUDE.md`, `docs/README.md`
  and `docs/STATE.md` (`Read first`, `Map of docs/`) at it. No equation, premise or ruling changed.
- 2026-12-02, 21:05 (Claude, at Can's word, "merrge"): `claude/success-stated-2026-12-02` merged into main, one commit
  (R-2026-12-02-5; "What success is" at the head of the central pages). `outbox/VD-docs/what_success_is_2026-12-02.md` waits
  to be filed in VD-docs.
- 2026-12-02, 20:50 (Claude, at Can's word: "this confusion is still rampant in the project. so we need it stated clearer"):
  R-2026-12-02-5 recorded; Claude's note "Nothing is replaced" under R-2026-12-02-3 struck. "What success is" at the head of
  `GOAL.md` §0, `CLAUDE.md`, `README.md` and this page; the quoted-width row of `definition/proof.md` written; a read-first line
  at the head of `problems/O14.md`; one question added to `definition/bounds.md`; `outbox/VD-docs/what_success_is_2026-12-02.md`.
  No test, theorem or rule of a probe changes. On branch `claude/success-stated-2026-12-02`.
- 2026-12-02, 18:32 (Claude, at Can's word, "merrge"): `claude/success-2026-12-02` merged into main, two commits: the ours37
  versions (ours37a, ours37b) and what success means (R-2026-12-02-3, R-2026-12-02-4; T88; ours37d).
- 2026-12-02, evening (Claude, at Can's word, "go"): R-2026-12-02-3 and R-2026-12-02-4 appended to `rulings.md`; standing rule 9
  and row S in `GOAL.md`, the same rule in `CLAUDE.md` and `definition/premises.md`; `tools/success_test.py` and
  `tests/test_success_test.py` (18, 2 strict xfails); `met/ours37d.py` and `tests/test_ours37d.py` (5); T88; marks on T75 (6)
  and T85; `definition/bounds.md` (one question answered, one sharpened, one new); `problems/O14.md`, `O18.md`, `O20.md`.
  Mode: pressure. On branch `claude/success-2026-12-02`, started from `claude/ours37-versions-2026-12-02`.
- 2026-12-02, later (Claude, at Can's word): `met/ours37a.py` and `met/ours37b.py` taken across unchanged from exploration
  E21's two commits, with its tests; `met/ours37.py` named ours37c in its head; `tests/test_ours37_versions.py`; `problems/O18.md`
  (2 Dec, later), row 20 of `GOAL.md` §5, the board's E21 and E22 rows, T85 and T87 (tags only). On branch
  `claude/ours37-versions-2026-12-02`.
- 2026-12-02, 14:24 (Claude, at Can's word, "merge please"): `claude/intake-2026-12-02` merged into main, eleven commits,
  fast-forward from `61d0de8`.
- 2026-12-02, later (Claude): the central pages: `problems/O20.md` (the E13 output as one body, against the rows),
  `problems/O14.md` (head, 2 Dec), `definition/proof.md` (G27, G28); one more test in `tests/test_ours37_against_main.py`
  (the set stops moving as the declared noise shrinks). The branches had not moved from their pins.
- 2026-12-02, later (Claude): exploration E20 harvested by need: T87 (6), T86 (6) third paragraph, (7) and (8);
  `tests/test_ours36_breaks.py` (2 strict xfails); T86 retitled; the theorem index, the board's E20 row and its
  left-on-branch row, rows 19 and 20 of `GOAL.md` §5, T85 (4).
- 2026-12-02, later (Claude): T87 written at the check of the rest of what `met/ours37.py` breaks on: `tools/cut_limits.py`,
  `tests/test_cut_limits.py` (6); the theorem index, T81 and T85 ("what is not shown"), the board's E22 row, row 20 of
  `GOAL.md` §5.
- 2026-12-02, later (Claude): T86 written at the check of E22's 1 December results on what is carried:
  `tools/what_is_carried.py`, `tests/test_what_is_carried.py` (21); the theorem index, the board's E22 row, row 20 of
  `GOAL.md` §5, `problems/O14.md` and `problems/O20.md` (one log line each).
- 2026-12-02, afternoon (Claude): `met/ours37.py` repaired under a change of units and at masses far from one in the units
  used: a chart in noise units, each half of the arc searched next to zero, relative tolerances, the tie tolerance.
  `tests/test_ours37_units.py` rewritten (30, and 1 strict xfail), with an 80-digit reference. `definition/bounds.md`: his
  words on 3D readings as the floor.
- 2026-12-02, noon (Claude, at Can's word): R-2026-12-02-1 and, minutes later, R-2026-12-02-2, which qualifies it: 3D-only is
  a restriction granted, not a requirement; the first entry's "Replaces" line was Claude's over-reading. `definition/bounds.md`;
  the open table's L18 row. No premise restated.
- 2026-12-02, later still (Claude): T85 written at the check of E22's coverage theorem and of the rule in `met/ours37.py`:
  `tools/cut_level.py`, `tests/test_cut_level.py` (29); the theorem index, the board's E22 row, row 20 of `GOAL.md` §5.
  `tests/test_ours37_against_main.py` moved to the scene where each mass reading is exactly ± 0.1.
- 2026-12-02, later (Claude): what ours37 carries checked against main's code: `tests/test_ours37_against_main.py` (7, and 1
  strict xfail: a part whose count is at most one is not composed); `problems/O18.md` (2 Dec section); row 20 of `GOAL.md` §5.
- 2026-12-02 (Claude, at Can's word): bookkeeping after two days in which two probes and two rulings reached main by pull
  request and three exploration branches (E20, E21, E22) went unread. The three pinned and put on the board; E20's item
  numbers listed as left on its branch; rows 19 and 20 in `GOAL.md` §5; `tests/test_ours37_units.py` (6, and 2 strict xfails).
  No theorem, premise or ruling changed. On branch `claude/intake-2026-12-02`.
- 2026-11-29, afternoon (Claude): exploration E19 updated on its branch (`d61ffca`); T82 (17), (18) and T74 (7) added
  (`tests/test_shared_fluke_size.py` now 32, `tests/test_two_body_projection.py` 3, `tools/two_body_projection.py`);
  `definition/bounds.md`, `problems/O14.md` (29 Nov, items 10 and 11), the board's E19 row.
- 2026-11-29, later (Claude): exploration E15's E15-1 harvested as T83 (5), the proof read line by line;
  `tests/test_curve_alone_exact_test.py` (5); `problems/O14.md` (29 Nov, item 9), `problems/O20.md`, the board's E15 row.
- 2026-11-29, later (Claude): exploration E18's E18-1 and E18-2 harvested and checked as T75 (8) to (10);
  `tools/own_fluke_sizes.py`, `tests/test_own_fluke_sizes.py` (11); T82 row 6, `problems/O14.md` (29 Nov, items 7 and 8), the
  board's E18 row. Left on that branch: the rest of E18-3, E18-4.
- 2026-11-29, morning (Claude): exploration E19's E19-7, E19-8, E19-4, E19-9 and E19-10 harvested and checked as T82 (14) to
  (16); `tests/test_shared_fluke_size.py` now 28. T81's open item and T83 (4)'s second row follow. Left on the branch: E19-3,
  E19-6, the single statistic of E19-8, the probe's two-body sets, its ledger.
- 2026-11-29, later (Claude, at Can's word): R-2026-11-29-1 recorded: the weighting is read as reduced confidence in the
  information, not as a larger variance. `CLAUDE.md` ("The weighting is confidence"), `GOAL.md` rule 7, T82 (13) with two tests;
  the morning's wording that read the factor as a wrong σ corrected in T82, `problems/O14.md`, `definition/bounds.md`, here and the board.
- 2026-11-29 (Claude): `claude/intake-2026-11-24` merged into main at Can's word (fast-forward; 3,131 tests pass). Exploration
  E19's E19-1 and E19-2 harvested and checked as T82 (9) to (12); `tools/shared_fluke_size.py`, `tests/test_shared_fluke_size.py`
  (16); `problems/O14.md` (29 Nov), `definition/bounds.md`, the board's E19 row. No rule chosen.
- 2026-11-24, night (Claude, at Can's "Yes fix it please"): R-2026-11-24-5 recorded: the test is calculated with the law held true, so
  its χ² always reaches zero. The fluke paragraph restated here, in `CLAUDE.md`, `GOAL.md` rule 8, `definition/bounds.md` and
  `problems/O14.md`: no "raw curve" and "adjustment"; the curve's height is the fluke a mass requires, the leftover a measurement.
- 2026-11-24, later evening (Claude, at Can's "write this somewhere prominent"): R-2026-11-24-4, the fluke: `CLAUDE.md`, `GOAL.md` rule 8,
  `definition/bounds.md`, a section in `problems/O14.md`, `tests/test_plain_cuts.py` (4).

- 2026-11-24, evening (Claude): exploration E17 harvested and checked as T83 and T84; `tests/test_combining_in_any_order.py` (4),
  `tests/test_point_under_other_errors.py` (5, and 3 slow), `tools/point_under_other_errors.py`. Rows: L25 and L11 in `GOAL.md`, L25 in
  `definition/premises.md`, the consistency clause and G25 in `definition/proof.md`, a section in O19, notes in T75 and T81, O20, the board.

- 2026-11-24, later (Claude): "same curve, same result" sorted in `problems/O20.md` (a 24 Nov section); notes in `definition/premises.md` (L17),
  T82 (1), `definition/bounds.md`, O18, the board; `tests/test_same_curve_same_result.py` (2).

- 2026-11-24, afternoon (Claude): on `claude/intake-2026-11-24`, started from `pr/l25-ours35` as delivered (R-2026-11-24-1, L25, `met/ours35.py`).
  R-2026-11-24-2 and R-2026-11-24-3 recorded; `definition/bounds.md` (one line on type safety; one question answered, one restated);
  T80 (6) with six tests in `tests/test_unbounded_sets.py`; pointers in T82 and T81; `tests/test_ours35_against_main.py` (3); O18;
  board rows for E17 and E18 and notes on E15 and E16. Nothing harvested from E15, E17 or E18 beyond one recomputed result (T81).

- 2026-11-24 (Claude): after Antigravity's review of the 23 Nov intake (relayed by Can): E14-5, E14-6, E14-7 harvested and checked as T82,
  `tests/test_common_scale_discount.py` (11); a 24 Nov section in O14 (its 23 Nov section moved after the 22 Nov one, item 8 restated); T76 and T77 notes;
  one question sharpened in `definition/bounds.md`; board and O20 rows. Corrected: statements that nothing was in `met/` (stale once `met/ours34.py` was taken
  across) in T81, `type.md`, O20, this page and one test docstring; the near-pair number re-attributed to E14's own table (O18, `GOAL.md` row 17).

- 2026-11-23 (Claude, night): O14, measurements and two provisional deductions, no rule: the declared Gaussian adds separate readings' improbabilities
  as squares, and Can's "it cannot be told which is the outlier" is the law that adds them as lengths; that law gives his two scenes on direct readings with
  no parameter and no count, and tips onto the stronger reading on force-and-acceleration readings; so the scene needs one noise size for the result.
  The price of any discount under the bell, measured (0.887 on close pairs or wider than needed). `tools/how_errors_combine.py`, `tests/test_how_errors_combine.py` (4).
  Later: the 18 Nov pooled weight from pairs measured on the exact score set (scenes; cost on honest series: held in 0.943 to 0.968, widened in 10% to 46% of series);
  E14-6's corollary corrected (a discount needs more than the two curves, not a count); a reading with force against acceleration leaves the score set with only its
  worst mass, and the likelihood-ratio test on the positive masses keeps the two ends. `tools/pooled_weight_on_the_score_set.py`, its tests (4).

- 2026-11-23 (Claude, later): harvested from `explore/e14-ours34-walls` and checked: T81 (its E14-1, E14-2: the point), `tests/test_curve_point.py` (14).
  Pointers in `GOAL.md` §5 row 1, `definition/proof.md` G6, `definition/type.md`, T73 (one sentence corrected), O2, O20 (a 23 Nov section);
  one question in `definition/bounds.md`; B28 struck as delivered; board row for E14. Then T77 (6) (its E14-3: what is carried past one
  instrument), `tests/test_carried_state.py` (3). Then `met/ours34.py` and `tests/test_ours34.py` (12) taken across as they stand, with
  `tests/test_ours34_against_main.py` (2); row 17 in `GOAL.md` §5; a section in O18. On branch `claude/intake-2026-11-23`.

- 2026-11-23 (Claude): the record corrected, nothing harvested. E13 insights 11–13 (mass as a symmetric tensor, pushed 22 Nov 12:51)
  were missing from the 22 Nov harvest table and are listed as left on the branch (`problems/O20.md`); a board row for
  `explore/e14-ours34-walls` (not checked). The numbers in the 22 Nov section on the two zero-padding endpoints reproduced by hand.
  Suite on this branch: 3045 passed; the fourteen test files new since 17 Nov with the slow ones on: 208 passed.

- 2026-11-22 (Antigravity, with Can): recorded in `problems/O20.md` (cross-linked in `problems/O2.md`) the two `0/0`-padding
  fixed-point endpoints (`T10`'s noise-angle circular mean vs. `B11`'s $\arg\min_{m>0}K(m)$) and the tropical-composition
  forcing lead for $\arg\min K$ under `T74` (simultaneous finite-noise `L5` and `L14` without Jensen's no-go, while `B16`
  rules out integral functionals on $K$ alone); provisional, queued as `briefs/B28-tropical-point-uniqueness.md`.

- 2026-11-22 (Claude): R-2026-11-22-1 recorded; `problems/O20.md` opened. Harvested from `explore/e13-unnormalized-evidence` (Can) and checked:
  T73, T74, T75; `met/evidence.py`, `met/conditional_lr.py`; `tests/test_evidence_curve.py` (15, 2 slow), `tests/test_conditional_lr.py` (15, 5 slow).
  Pointers in O2, O6, O7, O11, O14 (a 22 Nov section), O15; two questions added to `definition/bounds.md`; board rows for E2, E12, E13.
  On branch `claude/intake-2026-11-22` (from `claude/intake-2026-11-18`), not on main.
  Later: T74 (6), T76, T77; Codex's `tests/test_null_combination.py` and `tests/test_null_combination_score.py` taken from
  `explore/e2-null-combination` unchanged (40 checks); `tests/test_null_block.py`; E2's section in O15; findings 9, 10 in O20.
  Night: R-2026-11-22-2; T80, `tests/test_unbounded_sets.py` (6); `definition/type.md`, `proof.md` G28, `bounds.md`; pointers in O6, O15, O20.
  Evening: T78, `met/scalar_witness.py`, `tests/test_scalar_witness.py` (14, 1 slow); T79, `tests/test_signed_ranks.py` (8); a line under X3 in `docs/existence_argument_audit_2026-10-29.md`;
  O14's head (items 1 and "the step nothing derives"); the E12 section of O20; a question in `definition/bounds.md`.

- 2026-11-21 (Claude): no new result. Written in from 18 Nov: O14's head section (where the weighting stands; the step nothing derives; an
  untested lead), `proof.md` G29 (ours29, ours30 and ours33 fail two readings at right angles), and a line each on `GOAL.md` and `definition/equation.md`.

- 2026-11-18 (Claude): O14, measurements only, on branch `claude/intake-2026-11-18`. A force-only reading with an acceleration-only reading
  (two scalar readings at right angles in noise units) sends ours29, ours30 and ours33 to ever larger masses as σ shrinks, η = 1 throughout:
  the squared scores vanish there. Five ways to read the leftover measured on that and related scenes (`tools/discount_lab.py`); the
  fit-corrected count puts the far pair at ± 0.98. An identity exact at the true mass: the leftover weighted by each reading's energy minus
  the noise's share has a declared-noise mean with no push size and no count in it (`tools/signal_energy_identity.py`). Not at the fitted
  mass, not for vector readings. No sort between one weight and one per reading is written, and no rule; nothing in `met/`.
  Later the same day: the identity in covariance form (weight: energy less 2; any k; an exact-zero reading adds nothing, which the first
  form got wrong for k > 1); read at its own least line its mean never exceeds the expected side, for any pushes; the fit to first order.
  Afternoon: the weak-signal share has no count at the true line and the Gram share overshoots it on every series (the fit again); the
  score law's false peak (T56, exploration branch) is where the signal energy would be negative, and forbidding that removes it on T56's example
  (`tools/share_and_the_fit.py`).
  Evening: that form is not exact even for one reading and is withdrawn as a candidate. The textbook's exact no-fit form (the conditional
  likelihood ratio, Moreira 2003) passes every check run and is moved by exactly zero readings (L20). An exact, Z-safe, one-sided verdict cannot
  read the leftover of a reading with nothing along the candidate line (derivation, Claude's); a leftover weighted by the along-line energy does
  see the false peak (`tools/candidate_by_candidate.py`).
  Night: that weighted leftover is the 17 Nov squared scores and is blind at right angles (scene C), so the exact candidate-by-candidate route is
  sorted as closed (Claude's, provisional). What no single mass explains is a sum over pairs of readings, with no mass in it; its mean under
  the declaration is exact for any signals, with no fit and no count (`tools/contradiction_in_pairs.py`). The sign condition is not in it.

- 2026-11-17 (Claude, 18:15): the sign problem and shared-or-assigned, worked (O14, evening). Reading each reading's leftover at the series' best mass
  removes ours30's sign bias on scalar readings (simulated); evaluating the rule at every candidate fails on the near pair; pooled or per reading
  is open and put to Can. The afternoon's shared-or-assigned sort is withdrawn; B22's two-cap form now depends on that fork.
- 2026-11-17 (Claude, 17:35): B23 read (O17): T71 sound; G10 sorted as the output type's commitment (provisional). B21–B27 are all read.
- 2026-11-17 (Claude, 17:20): B22 read (O14): η's two jobs are an exact product on one instrument; the joint cap lets good agreement narrow the width in
  most series; a cap on each factor sorted as the premise's meaning (provisional), checked on B22's cells by `tools/eta_two_caps.py`.
- 2026-11-17 (Claude, 17:00): B26 read (O6, O2): the family is not closed under lumping; a composite's starting law is an input (provisional); the starting
  law is one cause of weak composites under-covering, not the cause.
- 2026-11-17 (Claude, 16:50): B27 read (O19): N becomes the noise components for one noise ratio; a weighted form for several; no written condition when
  covariances degenerate; the rate's bin sorted as measurement (provisional). Shared or assigned sorted provisionally in O14.
- 2026-11-17 (Claude, 16:30): B21 read (O14). T69's invariant likelihood is the weak-signal correction as a likelihood property, and no discount: η's two
  jobs differ in kind, and the count Z forbids is the wall for both.
- 2026-11-17 (Claude, 16:00): the two sorts owed on the discount (O14). The forcing premise is bounded, non-vanishing confidence (T30), whose domain
  is the whole leftover: between readings it is Can's far pair as σ shrinks, met by the squared-score η and failed by the Gaussian and the Gram η.
  With units it forces weight ~ κ/leftover, so the width's independence of σ past the threshold is required. T30's 30 Sept rule (expected over
  observed, capped at 1) is the standing candidate; in its way are the count, G22, and shared against per-reading.
- 2026-11-17 (Claude, 15:45): shared words for the discount pinned at the top of `problems/O14.md` (with Can).
- 2026-11-17 (Claude, 15:30): on Can's "set ours33 to be the current equation you automatically follow": CLAUDE.md now says so in its opening lines; README's ours30
  section no longer calls it current; the audit's label and eleven theorem and ladder rows no longer tie "load-bearing" to ours30 alone.
- 2026-11-17 (Claude, later): **R-2026-11-17-3.** Can, on two readings at 5 and 6, each ± 0.1: "I am believing the sigma, and concluding that the reading
  is unlikely"; "There should be, simultaneously, a way to change the resulting confidence, without interpreting that as changing sigma"; g and η
  "were there to ultimately find this value". Claude had read the morning's principle as excluding any discount and made how well σ is known an
  input; both are withdrawn, the morning's closures (G13, G18, G22, G5) struck in place, and the proposal to retire η's squared scores dropped.
  The item is one discount computed from the readings (O14). Facts recorded with it: the exact Gaussian gives none; η does two jobs; ours33
  discounts twice; ours33 raises on a pair 50σ apart (xfail). B24 read.
- 2026-11-17 (Claude, afternoon): **R-2026-11-17-2: re-centred on ours33.** Can: "if the constraints you are coming up with are being passed by ours33, are
  you not fully caught up with the progress?" They were: this morning's deductions are ours33's reading level as assembled on 4 Nov.
  `definition/equation.md` now states ours33; this page, GOAL.md and proof.md's head lead with it; ours30 and its chain are history.
  `met/ours33.py` accepts $\nu_{\rm eff}=\infty$ (three tests; on the example series it returns the flat Gaussian law's 2.6262).
  Sorted, provisional (O18): the latent measure is forced for full-subspace readings, since a weight on the push's measure changes
  the reading's law given the true pair away from the declared one (`tests/test_latent_measure_declared_law.py`). The frontier is the report: η's estimate, the quoted width, composition. B24 is next.
- 2026-11-17 (Claude, midday): **R-2026-11-17-1 recorded and applied.** Can: "we are interested in the consequences of the inputs, doubting the inputs is
  abdication of responsibility"; how well σ is known is an input and an extreme answer is owned by the declaration. Claude's deductions, on his
  "Go ahead": L24 held and restated (the factor is the declared noise law's probability of the reading); L21's power form, its cap and numerator
  retired (G18, G13, G22 closed; G5 moot; steps 8–10 of the chain off the path); T30 a consequence of a declared $\nu_{\rm eff}$, not a requirement;
  $\nu_{\rm eff}$ added to `type.md`. Claude's robustness remark on T72 withdrawn as an objection. G19 is now how the push is removed; G3 carries the
  question to η. No code changed; the suite was not re-run.
- 2026-11-17 (Claude, later): **B25 read and checked** (T72 §§1–4: the gap identity, stationarity, the change of measure, the T30 spans; no error).
  Claude's expected class was false. `../tests/test_fisher_factor_world.py` (6): T72's factors are consistent only when the world is exactly Gaussian at
  the declared variance; under a two-point scale mixture with the declared covariance the optimum for a true 2 is 1.887 (1.927 for the bounded one),
  and a function of the residual alone stays at 2. Sorted, provisional (O18): "L11 with T30" removes the power form and does not select the cut
  form; L24 (candidate) is what does. The reading level's row at the head of `../definition/proof.md` and G19 updated.
- 2026-11-17 (Claude): **briefs B21–B27 merged as delivered** (Codex; none checked, none yet read by Claude: the seven lines below are
  Codex's own account of what each found). Conflicts only where two briefs added a section at the same place (O15: B21 and B24; O14: B24 and B22;
  this log); both sides kept. The theorem index gains T69, T71, T72, and T70's row, missed on 7 Nov. Suite 2,809 passed, 28 skipped, 25 xfailed
  (B21's eight strict xfails record its Z and T30 failures); audit: 57 theorems, nothing new out of order. Reading order: B25, B24, B27, B26,
  then B21, B22, B23; each part's row at the head of `../definition/proof.md` is updated as its brief is read.
- 2026-11-17 (Codex, B22; not checked by Claude): opt-in Gram eta on ours30 and sign-blind ours29; 300 paired series in 28 cells improve many weak-signal coverage rates, but G22 persists and valid correlated inputs can give negative eta; premise checks, coverage and E10 comparison in O14. Default unchanged; 21 new tests; suite 2705 passed, 28 skipped, 17 existing xfails; audit findings unchanged.
- 2026-11-17 (Codex, B23, not checked by Claude): T71 and O17 derive the real commutants and compare graph misfits. A planar reflection removes the skew term. Spatial rotations already force a scalar. The actual push stabilizer retains $Q$, while an independent axis fits exactly. Seeded tests check both axis hypotheses. Full suite: 2,692 passed, 28 skipped, 17 xfailed. Audit findings unchanged.
- 2026-11-17 (Codex, B26, not checked by Claude): under L4, independent sum or parallel-sum closure even at equal centres forces a point mass. Half-Cauchy quantiles in O6 and 18 matched B18 weak cells in O2. Prior substitution closes the observed historical parallel-sum deficit and leaves the centred sum below nominal. Full suite 2,694 passed, 28 skipped, 17 expected failures. Audit findings unchanged.
- 2026-11-17 (Codex, B27, not checked by Claude): O19 proves the sharp exact-energy point threshold with $D=\sum_i k_i$ for common ratios and uniformly conditioned effective covariance. Unequal independent channels have a sensitivity-weighted count and energy. Two fixed histories with degenerating covariance have equal, diverging energy and efficient log-mass information but bounded KL. Finite identities have dedicated tests. Full suite: 2,692 passed, 28 skipped, 17 xfailed. Audit findings unchanged.
- 2026-11-10 (Codex, B21; not checked by Claude): T69 derives the maximal-invariant Wishart laws and profile curvature tending to Delta/(Delta+Nk); both laws fail Z and T30. O15 records the 2,400-series paired coverage study, group/MILE qualifications and unresolved L10/L19 permission; G3/G28 stay open. Full suite: 2,735 passed, 28 skipped, 25 xfailed; final focused checks 54 passed, 8 xfailed; audit unchanged. No production or premise change.
- 2026-11-10 (Codex, B24; not checked by Claude): O15/O14 compare weak-instrument sets and variance corrections: concentration is $\Delta\cos^2\theta$, the rate agrees but theorem quantifiers differ; AR/CLR fail Z, T45 is the Z-safe score set; exact pure-noise shape probabilities and known-covariance variance distinctions recorded, with deterministic checks and unavailable originals marked. G28/G3/G26 remain open; no output or estimator adopted. Checks pass; suite 2,684 passed, 28 skipped, 17 xfailed; audit unchanged.
- 2026-11-10 (Codex, B25 continuation requested by Can; not checked by Claude): T72 §4/O18 show that Fisher consistency and bounded confidence together still allow noncancelling sign dependence: Gaussian damping/rescaling preserves the correct optimum while the extra term vanishes in T30's limit. Added checks beside B25's tests: 24 focused tests pass; full suite 2,708 passed, 28 skipped, 17 xfailed; audit findings unchanged. Fixed Gaussian near-line behavior still fails; mean-one cut-mixture representability is unestablished; no factor adopted.
- 2026-11-10 (Codex, B25; not checked by Claude): T72/O18 refute the proposed Fisher-consistency restriction: a residual-increasing, Z/frame/units/swap-safe scalar factor retains noncancelling sign dependence yet has the unique correct population optimum at every nonzero fixed signal; deterministic Gaussian quadrature checks added. It fails T30 and the Gaussian near-line coefficient; B25 stops as instructed before tail-family classification. G19/G22 remain open; no factor adopted. All 17 new checks pass; full suite 2,701 passed, 28 skipped, 17 xfailed; audit findings unchanged.
- 2026-11-09 (Claude, night): **`definition/proof.md`'s head restated**: what is to be proved no longer names ours30. A table by part (the type,
  the reading level, the series level, the starting law, consistency, the quoted width, composition, the point): the requirement, whether it is
  written with its quantifiers, what is known to meet it, and whether that is one body, a family or none. The consistency requirement written out
  for the scalar slice (sequences of experiments, the point; provisional). The chain and the holes table are unchanged.
- 2026-11-09 (Claude, night): **the fixed-history half of exploration E10 checked**, line by line, with its median corollary: no gap (O15).
  For each order-free procedure that returns to π on pure noise there is one series with Δ_N/√N → ∞ on which the median does not reach the
  truth. `../tests/test_washout_fixed_history.py` (20) holds the finite ingredients; the branch's 31 tests pass here. Unchecked still: the
  controls, and the averaged-null result behind O6's second closed route.
- 2026-11-09 (Claude, later): **queued, on Can's "ok add em":** briefs B24 (the quoted width and η against the weak-instrument literature; G28, G3),
  B25 (which per-reading factors keep the truth as the population optimum, and what bounded confidence adds; G19, G22), B26 (is π's family closed
  under lumping, and is that B18's weak-signal under-coverage; O6, G27) and B27 (L11's rate on vector readings; G25). B22 amended before any run:
  a sign-blind base beside ours30. Exploration E2 rewritten around G28's two walls and put first; E11 added (the sibling constant, Ohm's R = V/I:
  the phase-two bins and a venue for G14).
- 2026-11-09 (Claude): **intake of the 9 Nov explorations** (Codex: E6, E9 and exploration E10; read, left on their branches, nothing merged).
  E10: a law that returns to π on pure noise cannot keep L11's rate when reading order is free (the triangular-array bound checked by hand;
  O15, O19). E9 with E10: neither the type's geometry nor the pure-noise limit selects a member of π's family (ratios 1, 2, 3 checked by hand;
  O6); sorted, provisional: L3′ does not extend past one noise ratio (O11). E6: a pointer in O16. New hole G28 (what the quoted width promises
  on noise). "Where it stands" rewritten: it had called the equation in good shape since before G18 and G22. GOAL.md's ours32 row brought up to
  T39. No premise, equation or code changed. Suite 2,664 passed, 28 skipped, 17 xfailed; audit unchanged.
- 2026-11-07 (Claude, later): T70's misfit matched exactly to Hickey–Gour's geometric imaginarity; phase-two sort of the qubit picture into GOAL's bins
  added to T70; brief B23 (what makes mass real: Schur; parity in 2D) and exploration directions E6–E9 (coherent sum, gyroscopic alternative,
  Z-safe Gram estimates of the shrinkage, Fisher–Rao under the full type) queued.
- 2026-11-07 (Claude): **T70, the reading as a qubit** (Can's question: is misalignment's lost confidence the complex numbers?). Misalignment is the
  relative phase; explained energy is the Born rule; the whole-line misfit is imaginarity; the sign is not a phase (G22). The series' Gram cannot tell
  misalignment from disagreement, but T30 with Z keeps g per reading (T70 (6)). η_G = 1 − Q/H tracks η's target far better than the Bartlett η (O14); B22 queued.
- 2026-11-07 (Claude, afternoon): `claude/b21-brief` merged: brief B21 (Moreira's maximal invariant likelihood, O15/G3) queued;
  the 6 Nov G6 sort and the geometric-mean comparison readout (now on ours33 as well; `tests/test_geometric_mean.py`, 24). O2's
  B18 section moved into date order. No branch deleted.
- 2026-11-07 (Claude, afternoon): **the 5 Nov cloud-readout study committed** (`../tools/cloud_readout_vs_median.py`, O2): the
  cloud readout (T10) on ours30's and ours33's laws beside the median and the geometric mean; the 5 Nov numbers reproduce
  exactly with the same seeds. The cloud is a pull toward s on any law; whether a point that reads the sizes as well as the
  law is borrowing (L19, 28 Oct) is parked, not sorted. Tests: `tests/test_cloud_readout_vs_median.py` (6).
- 2026-11-07 (Claude, later): **the premises are deductions, Claude's to make** (R-2026-11-07-1, Can's words in `../rulings.md`):
  "ruled" is provenance, not a grade; grades say how much of the goal goes with a row; the hole type "rule (Can)" becomes
  *sort* or *goal* (a question to Can, asked as one); the Owed table is retyped as deductions Claude owes and questions about
  the goal. **L11 restated** (provisional, wrong premise): m̂ → m when Δ_N/√N → ∞, the literature's rate (B19; T42, T53); the
  "total push → ∞" wording struck in its slot (T41). New: `../definition/bounds.md`, Claude's running reading of the goal from
  the corrections, kept apart from TASK.md.
- 2026-11-07 (Claude): **intake.** Provisional protocol (Can, 7 Nov; `../briefs/README.md`, Intake): briefs merged as
  delivered, Claude owns the files, not a re-check; explorations are input. Harvested from `codex/ours32-consistency` by need:
  T39–T53, O19, G23–G27, the ours32 numerics fix and ours33 (squash and cherry-pick; each file marked). B15–B19 cherry-picked
  onto main as delivered (their branches sat on the exploration branch). E5's T48 section and tests harvested. T54–T68 left on
  the branches; `tools/audit.py` reads `../explore/README.md`'s table of them. Suite 2,619 passed, 28 skipped, 17 xfailed (main before: 2,189, 28, 16; the new xfail is T39's native-grid one); audit unchanged.
- 2026-11-05 (B19, Codex): O19 now compares functional EIV/TLS consistency conditions with T41–T53 and T61: the verified Gaussian one-slope rate is Delta_N/sqrt(N) -> infinity; dropping the multivariate eigenvalue-ratio condition does not weaken that scalar rate. Primary-source versions/pages and unverified originals are marked; no premise, input or estimator changed.
- 2026-11-05 (B18, Codex): extended the locked composition kind via explicit later-probe protocol; 400-replicate historical and q=c/4c worlds under ours30/32/33 show weak centred-sum undercoverage and an ours33 warp-order gap (87.75% pre versus 91.75% post-min), despite high overlap. O2 records all procedures, masses, MC errors and numerical scope; no warp order, eta combination, dependence model or equation adopted. 38 new checks pass. Full suite: 2,632 passed, 28 skipped, 17 xfailed; explicit 400-replicate ours29 reproduction passed; audit findings unchanged.
- 2026-11-05 (B15, Codex): T45 derives C33=sum[(nu+k)/(nu+k+2)]||RP'U||^2 under T48's specified residual model; the opt-in H/C study repairs the flat Gaussian leverage benchmark but still misses small-N signal fractions and keeps T39's pair at eta_C=0.0360. O14 records the 24-cell/three-leverage-size seeded study, cap rates and the fixed-signal conditioning limit. 27 new checks pass; defaults and the point unchanged. Final full suite: 2,621 passed, 28 skipped, 17 xfailed; audit findings unchanged. The standalone study replay reproduces every saved value exactly.
- 2026-11-04 (B17, Codex): T48/O18 refute the proposed T36 forcing of the latent scale measure: b=-1 also gives a normalized residual density; fixed-v normalization would force b=0 but is an additional requirement. G19 remains a sort/rule hole; stopped per brief, no exponent or premise changed. Counterexample tests: `tests/test_latent_measure_exponent.py` (20). Full suite: 2,614 passed, 28 skipped, 17 xfailed; audit findings unchanged.
- 2026-11-04 (Codex, B16): false-premise stop: a positive uniform bound proves ours33's evidence alone is improper in both mass and log mass for every finite valid series, including conflicting and strong readings; a finite nonnegative power does not cure it and T47 has no parent CDF. All proposed evidence-only interval cells are unresolved, so no module or coverage study is constructed. O18 holds the proof and scope; 21 independent projection/endpoint/integral/cutoff checks passed, as did mathematical review. Full default suite: 2611 passed, 28 skipped, 17 existing xfails; four Windows sandbox pipe failures passed on an isolated unrestricted rerun (six worker checks passed). Audit findings unchanged (T6/T21/T27, unused L24), diff checks clean. Production code, priors, points, output type and rulings unchanged.
- 2026-11-06 (Claude, evening): every equation's result dict now carries `geometric_mean` (exp E[ln m]) beside `median`; `point` unchanged.
  G6's fork measured (`tools/readout_gap.py`): the two centres differ by 5–9% on typical weak-signal series, 0.3% at signal 5.
- 2026-11-06 (Claude, later): **G6 sorted, provisionally** (O2): L23 is Stevens' ordinal-scale invariance, but mass's commitments (L1, L5, order)
  make it a ratio scale, so as a forcing argument L23 is mis-stated. Units and the swap leave the reflection-equivariant location functionals of ln m;
  L2 with O6 open removes the moment-based ones; the robust ones remain. G6 is now a sort, not a rule. Citations added to T5 (Horn, Umeyama) and T36 (TLS).
- 2026-11-06 (Claude): **brief B21 queued** (O15, G3). Moreira's (2009) maximal invariant likelihood is the one standard incidental-parameter
  cure not in O15's table and the only one acting across readings: on one instrument, $O(Nk)$ on the stacked rows collapses the $Nk$ latent
  pushes to one total $\Delta$ (noncentral Wishart, LIML/TLS point). Question for the brief: does its tempering reach η's target $\Delta/(\Delta+M)$?
- 2026-11-04 (Claude, evening): two boards. Briefs stay on `briefs/README.md` (branches `codex/<brief id>`, merged); exploration
  directions go on `explore/README.md` (branches `explore/<id>-<slug>`, never merged, each with a `SUMMARY.md`; E1–E4). B20 struck as moot.
- 2026-11-04 (Claude, on `codex/ours32-consistency`; harvested to main 7 Nov): **ours33** (`met/ours33.py`, O18): the probe Codex's T47 and T48 add up to and did not
  build — T48's exponent (ν+k)/2 on ours32's residual, η applied as the normal-score warp of the raw law instead of a power,
  point = raw median. Passes L2, Z, all-zero, units, swap, T30 and both T39 breaks (`tests/test_ours33.py`, 18). Coverage
  (`tools/ours33_coverage.py`, truth at c and at 4c): no better than ours32 at weak signal and 1.3–2.5× wider; the earlier
  cells' truth-at-c design rewarded the power form's pull toward c. **Break:** at small η the warped width is π's Cauchy tail
  (T39's pair: 78 decades around a raw interval of 1.5%). Names the output-type question: the quoted width is not a quantile of
  π·L. `met/ours32.py`: `bartlett_eta` takes a `terms` function (default unchanged). Equation unchanged.
- 2026-11-04 (Claude, later): **η's target, and what ours28 was doing** (O14; Can's standing hypothesis that the correct
  equation fudges back to ours28). On long series η → Δ/(Δ+M), and that is exactly the empirical-Bayes shrinkage
  β̂ = 1 − M/H² of ours28b's declared shared size law (Lindley–El-Sayyad): η is the size law's factor recovered from the
  Bartlett identity's failure instead of from a declaration. The cheat made precise: ours28 declared the law of the one
  quantity η must estimate, buying finite-N accuracy (N = 5, snr 0.5: η 0.90 against a target of 0.2–0.3) and, per
  reading, the weighting the leverage case (Codex's theorem 43, on its branch) needs. β̂ fails Z where η does not (a zero reading adds k to M); constraint
  on G3. `met/size_law.py`, `tools/eta_vs_size_law.py` (seed 2811), `tests/test_eta_target.py` (5). Equation unchanged.
- 2026-11-04 (Claude): **the brief queue is empty** (B01–B14 merged). ours32's reading level checked against G22: its population optimum is the
  truth (2.00 ± 0.01 at signal 1–2, 1D/3D) where ours30's power form gives 1.73/1.81, so the inconsistency is the power form's, not the sign's;
  a candidate forcing argument for G19 (O18; `tests/test_weight_consistency.py`). GOAL.md refreshed (ours32's row, G18/G19 standing, property N).
- 2026-11-04 (Claude): **B13 checked and merged.** Gleser–Hwang's corner holds for the type: any always-finite interval has infimum
  coverage exactly 0 at every finite N (direct total-variation proof; the 1987 PDF unavailable, a verified restatement used). Codex corrected
  the brief: at ce^{±3} the null coverage is positive (0.54/0.56). Claude's check: under ours30 that floor erodes with N (0.52 → 0.30 at
  N = 20 → 500 on pure noise; the law concentrates on c), G22's sign-in-the-weight mechanism in the corner.
- 2026-11-04 (Claude): **B14 checked and merged.** Barndorff-Nielsen's modified profile is not flat (Jacobian 1/|cos(θ − θ̂)|, exact for
  k = 1) but not a law: it has poles at positive masses on anti-parallel readings, and its Bartlett moments do not exist. O15's cure table
  is closed: no non-hierarchical latent measure does η's job, so η's job stays forced given L10 and L19.
- 2026-11-04 (Claude): **B10 checked and merged.** T5 (the swap, now for the median, not through T4), T12, T13, T22 written; T12's
  η = 32/225 example and T22's 13/10 vs 29/35 recomputed by hand. 19 theorem files still "carried", ten on the path (proof.md G15).
- 2026-11-04 (Claude): **B09 checked and merged.** T3, T4, T9–T11, T14, T15, T21, T29, L12, O5 and two ladder rows marked
  "comparison readout only, since 28 Oct" (still true under ours32, whose point is the median); nothing removed. `tools/audit.py` keeps
  every finding and tags T21 as not load-bearing; the theorem index gains a scope column (T37, T38 rows carried over).
- 2026-11-02 (later, Claude): **forward model on ours31/32** (O18, 2 Nov): `w31` and `eta32` added to `met/forward.py`
  (equal to met.ours32 to 1e-15) with `calibration` (weight against the true precision 1/v); preset
  `presets/forward_ours31_ours32.yaml`. In its own world ours31's weight is the true precision at strong signal; holes 2 and 3
  are ≤ 5%; so its weak-signal break is not the reading weight (confirms the 30 Oct re-attribution); ours32's η does not count the
  size spread twice, ours30's absorbs it (0.90 vs 0.95). Tests: `tests/test_forward.py` (36).
- 2026-11-02 (Claude): **the forward model** (`met/forward.py`, Can's "reverse function"): truth held still,
  the laws of E, K(m₀) and its channels, Q, Q₊, g, η, from met.full's code; preset kind `forward`
  (`presets/forward_noise_measures.yaml`, seed 20261102); `tests/test_forward.py` (28). It reproduces B02's null
  means, T38's k − ½ (only on the boundary; inside the half-line Q₊ → χ²ₖ₋₁) and B04's 22–29% tempered by the cap.
  T36 (4) refined: K(m₀) splits into a unit score and k − 1 misalignment, exactly, at every nonzero push. No equation change.
- 2026-11-01 (evening, Claude): **ours32, the fifteenth probe** (`met/ours32.py`, O18 1 Nov): ours31's reading level with η put back (Can: R-2026-11-01-1, which also leaves G18/G19 standing until forced; proof.md retyped them). Same-seed study `tools/ours32_coverage.py`: ours31's weak-signal break (0.57–0.71) goes to 0.82–0.87, ours30's level or slightly better; better than ours30 where the noise really varies (ν_eff = 10, 3D, N = 5). The remaining many-reading weak-signal shortfall is η's finite-N form and the latent measure (O14, O15). Tests: `tests/test_ours32.py` (8).
- 2026-11-01 (Claude): **B08 checked and merged.** π's family from L3, L4, properness: m⁻¹g(ln(m/c)), g even and normalized, or M = ce^X with X
  symmetric for general laws (δ_c included); T28 written. Claude's note: L11 adds a full-support clause (prior mass near every m), which
  excludes δ_c and gapped shapes. met/full.py takes only the half-Cauchy. 23 theorem files still "carried".
- 2026-10-31 (Claude): **B07 checked and merged.** T6's argument is in T06.md (Herschel–Maxwell, cited and proved; the Gaussian
  integral; T7's convention). Codex found my brief mis-sorted: L7 calibrates a point and cannot fix the coefficient ½. The remainder
  attaches to G18: by T36's homogeneity any τ ≠ 0 member is the flat factor under a declared (1 − 2τ)Σ (R1 with L24, candidate).
- 2026-10-31 (Claude): **B06 checked and merged.** T16–T19, T24, T25 written out; checked by hand (T25's correlated example gives H = 4/5 vs
  1/2 directly). Three statements lacked conditions and now carry scope lines: T16 (tilt gλ under ours30), T17 (fixed N only; false for
  ours30 through N, G22), T25 (zero axes inert only if uncorrelated; k = 1 through the conditional covariance). 25 files still "carried".
- 2026-10-31 (Claude): **B05 checked and merged; ours30 breaks L11.** Both routes to "Gaussian forced" fail as stated (Z admits
  non-Gaussian elliptical and independent-channel models; Codex's density checked to 9 digits): L13 is stipulated. The consistency
  counterexample confirmed with production code (1D, truth 2, signal 1, N = 3000: ours30 1.764 [1.597, 1.959]; ours29 2.002) and in
  2D/3D by population optimum (1.79, 1.81). Cause: g(Q₊) sees the sign of F·a, so it is correlated with the score; ours29's
  eigenvalue-only weight stays consistent. New hole G22 (sort); `tests/test_weight_consistency.py`. O15's ours30 N-study read as finite-N.
- 2026-10-31 (Claude): **B04 checked and merged.** The leverage identity E[J] = C(1 − 1/n_eff) holds for fixed nonnegative curvatures;
  ours30's observed curvatures are signed, so n_eff is not a count (G3). Strong-signal J/C (0.955, 0.943 in 2D, 3D) is E[g²]/E[g]: the cap tempers
  22–29% of readings the exact declared noise explains, T37 (3)'s efficiency cost seen from η (G18). η′ reported, not adopted.
- 2026-10-31 (Claude): **B03 checked and merged.** The untouched 28 Oct script and the new wrapper, both run at 400 replicates,
  give identical JSON and O2's printed table; the preset kind sits beside B01's robot_budget (merge conflicts in met/ resolved,
  one elif restored). The preset is locked to the historical ours29 run; composition under ours30 has not been checked.
- 2026-10-31 (Claude): **B02 checked and merged** (audit unchanged apart from T38; branch suite green). Proofs checked by hand;
  an independent Monte Carlo (four seeds, 4×10⁶ draws) agrees with the quadrature (|z| < 1.7). Written up as **T38**: sup E[Q₊] = k − ½,
  sup E[Q] = k − 1, neither attained; the brief's "only as both channels grow" was wrong. Load-bearing only if G18 keeps O12's meaning.
- 2026-10-31 (Codex, B14): O15 derives the exact regular scalar BN inverse Jacobian and the labelled Severini expected-score approximation: the isotropic correction is $|\cos(\theta-\widehat\theta)|^{-k}$, not constant. Its global continuation has nonintegrable positive-mass poles; restricting the fit to positive mass instead produces allowed inputs outside the regular interior-MLE domain. Eight tests check the Jacobian, expected covariance, properness obstruction, Z limits, coordinate invariance and private/shared constructions. The global-law/calibration branch stops under the false-premise protocol; no coverage of an undefined law is reported, no production code or premise changes, and no uniqueness claim for η follows. Full suite: 1,912 passed, 26 skipped, 16 xfailed; audit findings unchanged.
- 2026-10-31 (Claude): **B01 checked and merged** (audit unchanged; branch suite 1787 passed; default robot table byte-identical;
  one row reproduced from the CLI). The calibration-side budget does not close O16's gap: without the floor the misfit is 13–1100×
  what the declared noise produces and autocorrelation raises g only 2–5×, so the miss is error shared between readings (O16).
- 2026-10-31 (Codex, B13): O15 proves zero uniform coverage in the weak-identification corner for every finite reading count, even along nonzero-signal sequences, by a Gaussian total-variation argument. The original Gleser–Hwang PDF was unavailable; a published restatement and Dufour's author version were verified with that access limit explicit. The brief's fixed-$ce^{\pm3}$ zero-limit prediction is false: both limits are positive, with 0.5367/0.5600 observed in the single 300-series paired regression (about 5 s). The prior-averaged floor and regime (b) stay open/unchanged; no production code, prior, tempering, premise or PDF catalogue changed. Full suite: 1,845 passed, 26 skipped, 16 xfailed; audit findings unchanged.
- 2026-10-31 (Codex, B10): wrote T5's median-based swap proof (physical $1/m$ and calibrated $c^2/m$), T12's counted-once combination proof with the exact two-reading $\eta=32/225$ example, T13's projection/normalizer/median totality proof, and T22's covariance-congruence proof with $H(1)=13/10$ versus $29/35$ after induced correlations are discarded. Nine direct ours30 checks cover both swaps, the union, rotation and totality. G7's writing and B10's part of G15 are done, with maximizing-tie and compact-state conditions stated; no Statement, premise, equation default, `met/`, T6, T30 or T31 changed. Full suite: 1,853 passed, 26 skipped, 16 xfailed; audit findings unchanged.
- 2026-10-31 (Codex, B08): O6 derives the unit-covariant reciprocal family with both Jacobians, nonnegative normalization and converse; the general-law form is $M=ce^X$ for symmetric $X$, with the density formula its absolutely continuous case. T28 writes out the historical Fisher calculation and uniform-angle half-Cauchy member. The 36 new checks cover three null-prior families, medians, units, reciprocal symmetry, atomic/gapped controls and the marginal Fisher matrix; no general-prior API exists in `met/full.py`, so the three-member update tests are algebraic. G8's writing is done; O6 stays open, the default is unchanged, no member is selected and T36's measure question is parked. Full suite: 1,880 passed, 26 skipped, 16 xfailed; audit findings unchanged.
- 2026-10-30 (Codex, B07): wrote T06's conditional Herschel–Maxwell proof, exact Gaussian integral and four coefficient/width checks; G17, G13 and T36's measure question remain open. Found that literal L7 calibrates the point, not interval width: the archive's independent coefficient argument needs that extra condition, while L10 already states the flat factor; recorded the mismatch in T06 and proof step 3/G2 without changing the Statement, premises or `met/`. Full suite: 1,848 passed, 26 skipped, 16 xfailed; audit findings unchanged.
- 2026-10-30 (Codex, B06): wrote T16–T19, T24 and T25 proofs with all Statements unchanged. Added needed scope: T16 raw g=η=1 and negative-tilt attenuation; T17 fixed-N amplitude growth with positive g/η bounds, not generic limits 1; T18 unweighted Gaussian local asymptotic widths, since the exact mass-law mean is infinite; T25 matching covariance/candidate blocks or conditional Schur reduction. T19's tail and T24's zero-law proofs cover arbitrary covariance/subspace. All 25 new focused tests pass; full suite: 1,869 passed, 26 skipped, 16 xfailed; audit findings unchanged.
- 2026-10-30 (Codex, B05): T23 now derives the scope of both claimed Gaussian-forcing routes. Ours30's positive-misfit weights give a Gaussian-world counterexample to L11 with fixed weak nonzero signal and N growing; Z admits an explicit non-Gaussian independent-channel model. Fixed-N amplitude consistency is proved for Gaussian and bounded-mixture models. O4 stays open and proof step 2 is marked a gap; production code, premises and historical numerical assertions are unchanged. Six focused T23 checks pass; full suite: 1,847 passed, 26 skipped, 16 xfailed; audit findings unchanged.
- 2026-10-30 (night, Claude): **O15, the latent measure:** the flat law is a profile likelihood with N incidental parameters
  (Neyman–Scott); its information identity fails, and η = 𝓗/J is the standard quasi-likelihood correction. Every non-hierarchical
  cure coincides with the flat law here (Cox–Reid, reference prior: the push's information is m-free in whitened arc-length) or does
  not exist (conditional, marginal); the hierarchical cure, a size law, restores Bayesian calibration (0.96/0.93/0.94 vs the flat
  law's 0.70/0.85/0.91; `tests/test_latent_measure.py`) and is forbidden by L10. So η's job is forced; B12's noise test was the wrong
  test for it; L24 proposed narrowed to the reading channel. One cure unchecked: the modified profile likelihood, brief B14.
- 2026-10-30 (evening, Claude): **coverage sorted into two regimes** (O15). The corner (signal → 0) is Gleser–Hwang: no always-finite
  law covers uniformly; brief B13 checks the hypotheses. N growing at fixed signal is Neyman–Scott: the flat factor gets worse with N
  (0.84 → 0.72 at signal 1), ours30 reaches nominal (0.93–0.95 at N = 80–200; `tools/ours30_coverage_vs_n.py`). Property N as ruled is
  consistent with both; η has a real target, its form is the problem (L24).
- 2026-10-30 (evening, Claude): **ours31's break re-attributed** (O18): ours27's raw law and ours30 without η fail the same weak-signal
  cells as badly (0.575–0.71), so the cause is the flat latent measure (L10's endpoint, T18), which η patched, not ours31's size
  posterior. So η corrected the latent measure, not the noise (consistent with B12). The conflict is L10 + property N + L24 at weak signal.
- 2026-10-30 (evening, Claude): **ours31, the fourteenth probe** (`met/ours31.py`, O18), beside ours30, not replacing it: T37's exact
  cut factor per reading with ν_eff declared, no η. Premise report (`tests/test_ours31.py`): passes L2 on B11's inputs, Z, all-zero
  → c, T30 (anti-parallel included), units, swap, L24. **Breaks** at weak signal in 3D with N = 20 (coverage 0.57–0.71; ours30
  0.81–0.88), as predicted: the misfit's law given the noise size depends on the undeclared signal size (L10). Study:
  `tools/ours31_coverage.py` (a script, not a preset kind, as composition_coverage).
- 2026-10-30 (Codex, B04): exact fixed-curvature Gaussian score identity checked; signed fitted-curvature cancellation gives target expectation -infinity and J/C infinite second moment (O14). New `eta_effective` preset ran 72 cells × 1,000 paired series, retaining η/η′ coverage and explicitly empirical ratio errors; no correction adopted. Full suite: 1,767 passed, 26 skipped, 16 xfailed; 36 focused tests pass and audit findings unchanged.
- 2026-10-30 (Claude): **B11 checked and merged.** Codex found the brief's premise false: the integrated common-scale law
  π·K^−(n/2+a−1) with an improper scale prior is improper on valid measured inputs (an exact 1D fit puts a pole at its slope;
  boundary fits; the all-zero series), failing L2's totality, so it stopped before the coverage study, as the protocol asks.
  The cause is the improper prior on the scale: a proper one (a declared ν_eff, T37 G20) keeps every factor bounded.
- 2026-10-30 (Claude): **B12 checked and merged.** Audit unchanged; suite 1807 passed. Codex corrected the sketch (Bernstein gives a
  measure; a proper noise-size law also needs a normalisable inverse tilt) and found: every capped weight min(1, b/Q) fails Bernstein
  (a plateau forces a point mass), so ours29's and ours30's g fail L24 in k ≥ 2 under both normalisations; the smooth form has no
  proper law; the floor fails both normalisations; inverse-gamma controls pass in their own normalisation; **η fails too**: equal
  precisions give the same plateau, unequal ones make J depend on residual direction, and a shared noise size is a joint
  declaration the type does not make. Checked by hand: the kink jump, the improper smooth tilt, the η counterexample.
- 2026-10-30 (Codex, B12): corrected the Bernstein criterion with the proper-prior recovery gate and both mean conventions; `met/admissible.py` gives analytic verdicts for the requested forms and a finite-grid diagnostic that remains unknown. The 57-case isolated preset and 76 tests check the smooth form's improper inverse tilt, floor/inverse-gamma controls and the shared-noise-size obstruction for η at N>=2 (O14). No production equation, premise row or ruling changed. Full suite: 1,807 passed, 26 skipped, 16 xfailed; audit findings unchanged.
- 2026-10-30 (Codex, B11): the proposed common-scale density fails totality on valid 1D readings (aligned, boundary and all-zero examples); O14 derives the scale integral and its conditions, O7 records a proper null-padding example whose median moves, and `tests/test_scale_branch.py` checks them (19 pass). Stopped before the coverage study under the brief protocol; no production equation or ruling changed. Full suite: 1,750 passed, 26 skipped, 16 xfailed; audit findings unchanged.
- 2026-10-30 (Codex, B03): historical ours29 composition coverage is now an explicit preset kind; the old tool is a compatibility wrapper, and raw replicate outputs, job seeds and effective inputs are retained. Both the untouched original and the migrated 400-replicate runs reproduce all 21 recorded coverage/overlap entries and six L14 defect entries, and their full-precision legacy payloads are identical. Seed layout, numerical core and scientific records are preserved. Focused checks: 60 passed; slow record check: 1 passed; full regression: 1785 passed, 27 skipped, 16 xfailed; audit unchanged.
- 2026-10-30 (Codex, B01, pressure): declared the robot's autocorrelated white budget and optional static rotation from calibration-side data only; seeded preset `robot_budget.yaml` retains all 48 ours30 rows with ours29 medians, tau bootstrap spreads and rotation covariance. O16 contains the table and four predeclared answers: the gap remains, width compatibility is mixed, and no autocorrelated group covers the reference at all three widths. Defaults, existing xfails and equation unchanged. Full regression run: 1785 passed, 26 skipped, 16 xfailed; updated CLI guards: 8 passed; audit unchanged.
- 2026-10-30 (afternoon, Claude): **G20 sorted** (T37): α = ν_eff/2, the effective degrees of freedom of the stated uncertainty
  (GUM Annex G), on calibration certificates; T30 is the GUM's "no uncertainty is exact". Correction: practice normalises the
  precision (E[1/v] = 1), not the covariance; so ours30's κ = k − ½ is a σ declared with ν_eff = ½, and the cap holds exactly
  in 1D, failing in k ≥ 2 by ν/ν_eff. L24's row and B12 note both normalisations.
- 2026-10-30 (afternoon, Claude): `proof.md` brought up to T37 and L24. **The rulings at steps 9–10 conflict:** R1, R-2026-09-29-8
  and R-2026-10-30-1 (the σ's believed) against R-2026-09-30-10 (O12's cap) and R-2026-10-29-1 (κ's meaning); by homogeneity alone
  g < 1 reads misfit as evidence the σ's were too small. Sorted, provisionally: O12's meaning is the mis-stated one (G18, Can rules).
  What is proved is restated as conditional on R1 not constraining g. New holes G18–G21.
- 2026-10-30 (afternoon, Claude): **L24 candidate** (the law may not alter the declared noise law; a tempering is
  admissible iff it is the cut posterior of a mean-1 noise-size law), from Can's "any degree of freedom in the law
  that changes sigma as a banned one", R1 and R-2026-09-29-8. The test briefed to Sol as **B12** (Bernstein criterion;
  ours30's g, the smooth form, the floor, T37 controls, and η).
- 2026-10-30 (later, Claude): **R-2026-10-30-1 and T37.** Can: a misaligned reading is possible under the declared σ's,
  only unlikely; it conveys low information, direction kept. Formalised as Σ the covariance, each reading's noise size
  its shared state (L8), mean 1. Then T30 forces a power-law noise size, tail weight (ν + 2α)/Q with α > 1, so above
  k + 1; ours30's κ = k − ½ needs a noise size with no mean, and its cap g ≤ 1 holds only for the fixed-size Gaussian.
  A break of ours30, provisional; at strong signal it costs width (3D: 0.093 vs 0.084), not coverage. α is an input.
  `tests/test_noise_size.py`.
- 2026-10-30 (Codex, B02, pressure): O13 now proves the positive-domain supremum k - 1/2 and the sign-blind supremum k - 1, with finite nonattainment and the k=1 exception; independent compact quadrature checks a 256-cell grid per dimension with explicit exact-arithmetic discretization bounds (`tools/positivity_supremum.py`, `tests/test_positivity_supremum.py`). No equation change. Full suite: 1748 passed, 26 skipped, 16 xfailed; audit unchanged.
- 2026-10-30 (Claude, pressure): **what g and η are** (O14, provisional). Both are noise scales (tempering by w is
  declaring Σ/w); their caps read Σ as a floor, a declaration ours29/30 has run on unwritten (O7 gets the row).
  G13 sorted: the power is a scale read once (L21's cut, standard name), bounded confidence follows from the floor.
  On a common 4× inflation in 3D they over-correct together (g·η 0.165 vs 0.25); η alone gets it in 1D; g catches one
  bad reading. Declarations per level (exact / floor / unknown) are the input. `tests/test_scale_reading.py`.
- 2026-10-30 (Codex, B09): marked the nine theorems about the comparison cloud readout, O5 and the two series-size/weight questions as not load-bearing for ours30; the audit retains all three untested-theorem findings, labels T21's scope from its Status, and shows it in `--table` (checked by `tests/test_audit.py`). Full suite: 1707 passed, 26 skipped, 16 xfailed.
- 2026-10-29 (night, Claude): briefs checked against T36: B11 added (the raw law on O7's "up to a scale" branch,
  a Student-type law in the one residual; the scale prior's exponent sorted as an input); frame pointers in B04, B06,
  B07; B08 told to leave T36's measure item alone. T36 gets the declared-subspace count (2d − k per reading on that branch).
- 2026-10-29 (night, Claude): GOAL.md standing rule 6 and a line in CLAUDE.md, on Can's feedback: bring the standard
  mathematics in before working a fork (T36 was textbook and he had to supply it).
- 2026-10-29 (night, Claude): **T36 and R-2026-10-29-3.** On Can's "start over, with Einstein notation...
  have the metric emerge": a reading is a vector in the stacked force–acceleration space, whose only
  metric is the noise's (the axes share no unit; the 10 Oct record's parked §8.5); a mass is a
  subspace; Hᵢ is projection and Eᵢ − Hᵢ the residual; k residual dimensions per reading. η's and the
  Q channel are one residual; the 26 Oct pooled scale's bias is the incidental-parameter count (O14).
  Kept central on his ruling: pointers from equation.md, proof.md, GOAL.md and this page. Equation
  unchanged. `tests/test_reading_space.py`.
- 2026-10-29 (late, Claude): `GOAL.md` at the root and `docs/existence_argument_audit_2026-10-29.md`
  added (both also project docs on claude.ai); `definition/ladder.md` §2 gets a bin column: every
  measurement-constitution premise sorted as Newton's / measurement's / the dictionary's / input,
  on Can's "have they always been in Newton?" (Claude's sort, provisional). The sort needs four
  bins, not three: the dictionary's bin (L10, L17, L19, L23, no-gate) is the project's own
  contribution. Read-first updated.
- 2026-10-29 (night, Claude): **R-2026-10-29-2.** Z at the point was never ruled: the 27 Sept
  property is about the law, and the ours27 record had recorded his position as the opposite
  ("the point prices it in"), "not yet as a ruling". The lemma list's extension was carried into
  L20, O2's R-b and the pooled-scale verdict as if ruled. Corrected: L20's row, O2, O7, O14 (the
  second noise channel reopened; the bias objection stands), proof.md steps 13, 16, 17 and §3.
  The median's replacement of the cloud readout rests on L19 and the no-go, not on Z.
- 2026-10-29 (evening, Claude): `definition/proof.md` started: the chain from the type to ours30
  in eighteen steps, each marked ruled / forced / forced (argument in archive) / input /
  provisional / gap, and sixteen holes typed as write, derive, sort, rule or VD-Newton. Findings
  from writing it: the switch to the median took T3, T4, T9–T11, T14, T15, T21, T29 and L12 off
  the load-bearing path; T5 now rests on the law's swap symmetry, not T4; η's finite-N form is
  the one unsorted freedom inside the law; T30's bounded-confidence requirement has no named
  premise; the 1D candidate factor rests on an unstated premise. Briefs B05–B10 cut from the
  holes table (O4; six law theorems; T6's argument; π's family; the demoted theorems'
  bookkeeping; four short proofs). The three sorts (η at finite N, T30's requirement, the 1D
  premise) stay Claude's.
- 2026-10-29 (Claude): **the switch to ours30** (R-2026-10-29-1). `met/full.py`: `ours30()` is the
  definition, `ours29()` kept; the batch pipeline takes `positivity: true` (closed form for
  isotropic noise, a positive-slope search for per-axis noise, 1D included);
  `tools/robot_run.py` defaults to ours30. `definition/equation.md`, T8, T30, T32, L8, L21, the
  ladder, O13, TASK's table switched. Equation note d3 (the explainer) in `outbox/VD-docs/`.
  Robot baseline median unchanged to 1e-4, interval [0.9145, 0.9282]. `tests/test_ours30.py`
  (parity with the batch pipeline, 1D, the validator, the robot row). No ours29 number moved.
- 2026-10-29 (Claude, pressure): O13's misfit grounded in R-2026-09-07-1 (smallest error under the
  law, m > 0 included: the 7 Sept record's anti-aligned infimum 6 is Q₊; ours29's Q is 0). η's
  whole-line evaluation checked under the same ruling: not the same slip (forced by Z and the
  stationary point; negative-φ̂ series undercover as much without η, and η raises them).
  `tools/eta_sign_check.py`, T31.
- 2026-10-29 (Claude, pressure): O13's numerator sorted. g is a function of Q₊ (L21 + L1),
  which excludes the two-factor form; κ is O12's meaning read size-free (L10), the supremum over
  sizes: k − 1 for Q (the ruled ν) and k − ½ for Q₊ (seeded grid; proof queued as B02). Candidate
  `ours29(..., positivity=True)` in met/full.py, default unchanged; T30's tilt bounded on
  anti-parallel pairs in 1D–3D; acute pairs discounted by (k − ½)/(k − 1) less. Changes the ruled
  ν = k − 1: Can's check owed. `tests/test_sign_numerator.py`.
- 2026-10-29 (Claude): `briefs/` added, the queue for Codex runs: one sorted fork and a named
  deliverable per file, each run on its own branch from `main`, checked and merged by Claude
  (protocol in `briefs/README.md`; CLAUDE.md points there). Queued: B01 robot budget (O16),
  B02 exact S_k (O13), B03 composition coverage as a preset (O2, Gaps), B04 J's bias against
  effective readings (O14). Not queued: the T32 example numbers (inputs not recorded; where the
  script goes is a ruling owed) and the three rotation xfails (a call about ZERO_BOUND's rule).
- 2026-10-28 (night, Claude, pressure): O16 checked before briefing the slot. The floor is the
  static fit's zero-mean residual, not a shared offset; the static rows show a 1.15° force–IMU
  misalignment that does not close the 1.4% floor/no-floor gap; a constant offset (lever arm)
  fitted across runs does not either; the rest recordings are autocorrelated (tau up to 19
  samples), so the white budget is understated 2–19×. Sorted: fix the declared budget from
  calibration-side data first (briefed to Codex), then the slot. `tests/test_robot_budget_checks.py`.
- 2026-10-28 (merge, Claude): `sorts-2026-10-27` and the Codex chain of 27–28 Oct
  (`codex/composition-measurement-bridge`, six runs) merged into main. Conflicts were
  appended text only (O2, O17, T04, this log); O2 carries a merge note placing the Codex
  candidate and bridge results against R-2026-10-28-1. No number moved.
- 2026-10-28 (later, Claude): R-2026-10-28-1, composition restated at the level of the law.
  `tools/composition_coverage.py` (seed 2810, 400 replicates per size): computed and measured
  laws of the lump and of the reduced mass cover at ~95% and overlap 99% wherever the parts
  cover; L14 on data, cloud and median fail alike. `met/full.py` returns `point` = the median;
  equation.md states it. No recorded number moved. The study is a tool script, not yet a
  preset kind (Gaps).
- 2026-10-28 (Codex, pressure): O2's physical-composition bridge and T4's scope:
  shared-channel covariance, omitted Gaussian contrast, special-split equality and
  all-positive-noise fine/coarse counterexample, checked in `tests/test_composition_bridge.py`.
  The 28 Sept archived derivation is credited; no equation/type change or domain closure proof.
  Serial regression: 175 passed, one existing strict xfail (source orientation count);
  final 21 bridge checks pass after adding the common-force dual. Audit unchanged.
- 2026-10-28 (Claude, pressure): O2's no-go. Under L19 the point is a functional of the law;
  no law functional meets point-level L5 and L14; on data neither the cloud readout nor the
  median meets L5 at finite noise (0.273% vs 0.273% strong, 21% vs 23% weak). Sorted: L5/L14
  as finite-noise point constraints are mis-stated; the rungs commit exact values, delivered by
  T1 and L11. L23 (parametrisation-free point) proposed; T35: with the swap it forces the
  median. Candidate readout: the law's median. `tests/test_point_composition.py`. Equation in
  `met/` unchanged.
- 2026-10-28 (Codex, pressure): O2 perpendicular-first six-candidate table, exact Gaussian
  point-Z proof (global RMS 1 → √2) and propagated finite-law composition counterexamples
  (conditional mean 2 ≠ 10/3); deterministic serial preset `presets/readout_candidates.yaml`.
  Serial regression: 521 passed, three existing strict xfails; 22 study/replay checks
  passed after provenance review, including one additional real replay test. Audit unchanged.
- 2026-10-27 (evening, Claude, pressure): L12 checked against the ladder. The series join is
  second order (under 0.2% across l_1 to l_inf at weak signal) and fixed by no rung: unknown
  yet, parked. O2's Z failure located: null readings replace the readout's weight by
  (1 + m²/s²)^(-1/2), a function of Σ alone (1000 nulls: 2.3931 against 2.3930). Sorted
  provisionally as outcome 3, T21's domain against L17's reason; the three conditions a repair
  must meet are in O2. `tests/test_readout_weight.py` (one slow case under MET_SLOW).
- 2026-10-27 (Codex, pressure): O17's excited-eigenspace criterion, conservative scalar
  compatibility diagnostic and concentrating-law counterexamples; paired tensor worlds
  in `presets/anisotropic_world.yaml`, with independent geometry/angle/world checks.
  Serial regression: 460 passed, three existing strict xfails; audit unchanged.
  L22 remains proposed; production type and equation unchanged.
- 2026-10-27 (Codex, pressure): O16's shared rotation field, observability counterexamples,
  and noise-aware robot excitation; serial seeded recipe `presets/shared_sensor_tilt.yaml`.
  Baseline resolves at least two directions under both budgets; fits remain descriptive.
  Source count 23 versus 24 retained as a strict xfail. Equation and robot loader unchanged.
  Serial regression: 402 passed, three strict xfails (sign, robot interval, source count);
  audit findings unchanged.
- 2026-10-27 (Codex, pressure): O14's general Q bias curve, finite-N moments and
  scale-only null-point counterexample, linked in O7; serial paired recipe
  `presets/pooled_noise_scale.yaml` and independent reference/replay tests. Serial regression:
  360 passed, one existing strict xfail; audit unchanged. Equation unchanged.
- 2026-10-27 (Codex, pressure): exact positivity-null moments, a finite counterexample
  to the proposed universal numerators, and the acute-preservation obstruction in O13;
  candidate checks in `tests/test_positivity_candidate.py`. Serial regression: 320 passed,
  one existing strict xfail; audit findings unchanged. Equation unchanged.
- 2026-10-27 (Claude, pressure, branch `sorts-2026-10-27`): the sign fork sorted as a wrong
  premise (L8's count; O13, T30, T32; `tests/test_sign_fork.py` with a strict xfail on T30);
  the Z split sorted as an input (O7); L22 proposed; the 26 Oct scratch session folded into
  T34 (tested), O17 (new), and attempts on O2, O14, O16. CLAUDE.md: how to brief Codex runs.
  Later: R-2026-10-27-1 (moves are forced or "unknown yet"; Claude's sorts carry the status
  *provisional (from the goal)*, not a request for a ruling) and R-2026-10-27-2 (no energy in
  this version; the estimator's form is a theorem of the commitments after the headword;
  TASK.md §7). O17's two ruling questions answered; L22 read as a clause of L1. Then
  `definition/ladder.md` from VD-Newton `61afb9e`: rungs R0–R6, the measurement constitution as
  a second column, every open freedom's status; findings: L5's readout form may sit at R5 (Newton
  III), not R3; E10 d4's "estimation policy" slot is what this work fills; R3 (NML2.2) is
  unwritten and R5 provisional, so the body is provisional on both.
- 2026-10-27 (Claude, merge): the Codex branch merged into main. Its five study paragraphs
  above became one pointer block; the findings stay in O13, O2 and T32. The flat-CDF median
  defect is fixed: on a run of nodes where the CDF equals the probability to 1e-12,
  met.full returns the run's midpoint in log m, the one plateau point that commutes with the
  swap and units (`_plateau_centre`). Both strict xfails pass and lost their marks; the
  inspector's reciprocal-median check now passes, with a test that it still fails on a wrong
  median; a swap test at c = 0.3 and 3. No recorded number moved.
- 2026-10-26 (Codex, pressure priors): inspected twelve fixed-input cases over three
  declared prior centres, added shared independent CDF/cloud-point references, and
  isolated prior multiplication from data-only information and cloud weighting.
  Exact perpendicular readout and reciprocal opposite limits recorded in O2/O13;
  known median defect retained for the preset's exact covariance. Audit unchanged.
  Serial regression: 281 passed, 2 strict xfails for the existing median defect.
- 2026-10-26 (Codex, pressure paths): inspected 48 cases through the modular tools,
  added callable path transforms and an independent angle-probability reference,
  and recorded the information flow in O13. All results/replays retained; native
  tail warnings and the known median defect remain visible. No equation change.
  Serial regression: 247 passed, 1 existing strict xfail; 32 focused follow-up checks
  cover close path coordinates and widely shifted priors. Audit findings unchanged.
- 2026-10-26 (Codex, pressure tools): added the composable general case inspector,
  independent restricted-subspace fits, source conversion with isolated truth, a
  catalogue of justified checks and self-contained reports. Eight replayable cases;
  known scientific/numerical failures remain visible. Existing equation unchanged.
  Regression checks: 217 passed, 1 existing strict xfail, with worker-spawning tests
  omitted. Includes all eight frame transformations and a native-density corruption
  check. Follow-up checks also guard exact-symmetry applicability. Audit unchanged.
- 2026-10-26 (Codex, pressure follow-up): derived positive-domain residual bounds and
  normalization identity; added a 20-cell symmetric/boundary study and independent
  tests. Stable point and mathematical median can coexist with probability escaping
  every finite band. Kept the SD 0.1 numerical median discrepancy as a strict xfail;
  estimator unchanged. Targeted checks: 72 passed, 1 strict xfail. The exact findings
  and remaining physical fork are in O13; the existing audit findings are unchanged.
- 2026-10-26 (Codex, pressure): fixed-reading misalignment diagnostics, 32 cells from
  `presets/misalignment_shrinking_noise.yaml`, through the existing `met run` command.
  Independent residual-covariance projection, positive-domain boundary infima and Rice
  cloud mean; full-precision curves/corrections, optional self-contained report and PNG/SVG.
  Observations recorded in O13, without adopting a new criterion or changing the equation.
  Added 45 tests using independent least squares, analytic limits, angle quadrature and
  reproducible output checks. Suite: 1,236 passed, none failed, 13 xfailed, 26 skipped.
  Existing audit findings unchanged (T6, T21, T27 and unused L3).
- 2026-10-25 (speed, 2): `python -m met run` runs cells side by side (`--workers`, default half
  the cores, `max` for all); output bit for bit the same for any count, checked on all 22
  presets (tests/test_parallel.py). Making that true found a defect: ratio_of_means_rss's
  spline table for many readings was widened on demand, so a cell's value moved by ~1e-13 with
  what ran earlier in the process; it is now a fixed ladder of tables (values moved <= 8e-14).
  met/full.py's readout integral: window +-60 with 401 nodes, replacing +-40 with 801: A(m)
  went from 6e-13 to 8e-16 relative error, with half the nodes; robot table identical, 8 s.
  Suite: 1,191 pass, none fail, 13 xfail.
- 2026-10-24 (night, speed): no numbers changed beyond rounding. The batch law no longer
  computes each reading's E[alpha | m] unless the plain ratio_of_means readout asks for it
  (bit for bit the same), and with one s per series the likelihood product is summed from
  three sums instead of reading by reading (every preset's readouts within 8e-14 relative of
  before; tests/test_summed_law.py). met/full.py's readout integral is bit for bit the same
  and 2.5 times faster. The ours29 study at 50 replicates: 50 s (the same cells took over
  10 minutes before); the robot table: 28 s to 12 s; the suite: 225 s to about 135 s
  (reference scripts now run side by side; test_stacked's oracle density written out).
  Found on the way: ours25's fallback is decided by rounding (Gaps). An independent review
  confirmed the equivalences and found two faults, both fixed: the side-by-side reference
  scripts were relaunched and orphaned, and the fast path was chosen per batch, not per
  series. Suite: 1,173 pass, none fail, 13 xfail.
- 2026-10-24 (night, last): the golden-output test checks printed zero differences against
  1e-7 instead of their digits (the old failure was one of them); requirements-lock.txt pins
  the versions last run. Suite: 1,114 pass, none fail, 13 xfail.
- 2026-10-24 (night, later): tests/test_theorems.py (25 tests) for T2–T4, T6, T7, T15–T20, T23,
  T26, T28; each file names its test. Found on the way: T15's condition is on g-weighted sums;
  T23's Z route needs independent channels, which no premise states (O4); eta's spread on one
  series of 400 is about 0.09 (O14). Suite: 1,112 pass, 1 fails (the old golden output), 13 xfail.
- 2026-10-24 (night): met/robot.py, tools/robot_run.py, tests/test_robot.py (7 tests, one
  strict xfail: the baseline interval misses the calibration mass), tests/test_window.py (T33's
  example; T33 now names its tests). O16 opened from the robot run. Suite: 1,087 pass,
  1 fails (the old golden output), 13 xfail.
- 2026-10-24 (evening): met/full.py, the full input type, with tests/test_full.py (34 tests:
  agreement with the reference and the batch pipeline; T1, T5, T13, T14, T22, T24, T25, T29, T32).
  Suite: 1,078 pass, 1 fails (the old golden output), 12 xfail.
- 2026-10-24 (evening): TASK.md added, the principle as the task (R-2026-10-24-3); CLAUDE.md
  and this page now send readers there first.
- 2026-10-24 (later): the living layer added: definition/ split from lemma list d4, problems/
  (O2 and O6 written out), rulings.md (62 entries extracted from the records, 28 quotes
  re-checked), tools/audit.py. docs/ relabelled as archive.
- 2026-10-24: page created from a full map of the tester, VD-docs and VD-Newton, then
  corrected after an independent fact-check (c = s qualifier on the cloud readout; the
  value c derived, not ruled; eta's J; the example replaced by one where the tempering
  acts). Tests: 1,044 pass, 1 fails (golden output, see Gaps), 12 strict xfails.
