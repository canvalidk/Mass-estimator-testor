# What success is: the true mass inside, not the measured masses

**Ruling record, 2 Dec 2026.** To be filed in VD-docs beside the mass estimator notes. Written by Claude from Can's
rulings of that evening (the tester's `rulings.md`: R-2026-12-02-3, R-2026-12-02-4, R-2026-12-02-5). The words in
quotation marks are his. Everything marked "Claude" is Claude's reading and is provisional.

## The change

> "we might have been going for the wrong target the whole time. The goal was never to make a range that would have
> all readings inside it. The goal was to have the true mass and only the true mass inside it 95% of the time."

> "i thought that we changed what success is. i thought we made it so the true mass needs to stay inside instead of
> the measured masses?"

| | Before 2 Dec | From 2 Dec |
| --- | --- | --- |
| What a range answers to | the readings it came from | the mass the readings came from |
| How a rule was judged | by what it returned on given readings: did the range reach far enough over readings that disagree | by how often it holds the true mass, over many simulated series |
| The level | the true mass kept at least as often as stated; more counted as safe | the stated share, not less and not more ("it shouldn't be over 95% either") |
| A step that takes the larger of two cuts | a safeguard | out ("we definitely remove the switch") |

## The test

1. Pick a true mass.
2. Simulate the forces and accelerations that give rise to it.
3. Add errors dictated by the σ's.
4. Run the method and ask one question: is the true mass in its range?
5. That is one count for the series, however many readings it has. Repeat over many series.

The share of series that say yes is the stated level, 95% at the 95% level. It has to hold "for alignment,
misalignment low push... high push": a rule that fails where the push is weak fails. And the range holds as little
else as possible: "the true mass and only the true mass".

## What follows

- Where the readings fall beside the range counts for nothing. "whether 100 readings of mass were made and many of
  them fell outside the estimators range doesn't matter."
- An example on given readings (5 and 6, each ± 0.1) has no true mass in it. It shows what a rule does. It cannot
  show that the rule succeeds or fails. (Claude.)
- A proof that a rule keeps the true mass at least as often as stated no longer closes anything. What is owed is
  equality. (Claude.)

## Where the probes stand (the tester's T88, `tools/success_test.py`)

One body, 3D readings, 54 combinations of true mass, push and number of readings, 40,000 series each.

| Rule | The true mass kept | Verdict |
| --- | --- | --- |
| ours37c | 96.0% to 100% | over the level everywhere |
| ours37d (ours37c without the switch) | 94.8% to 100% | at the level only where every reading is strong |
| a cut that does not widen when readings disagree, read from the energy along each candidate's line | 94.7% to 95.3% | at the level everywhere |
| a score against the leftover per component, wider when readings disagree and narrower when they agree | 94.7% to 95.2% | at the level everywhere |

Neither of the last two is the equation: the first gives 5 and 6 the width of 5.5 and 5.6, and the second keeps a
sliver of masses where the fit is worst.

## Still open, asked of Can

1. Does the requirement of 17 Nov, that a pair that disagrees is believed less than a pair that agrees, stand beside
   this, or was it the old idea? The test cannot see such a pair: under the declared σ's it turns up in about one
   series in a million million.
2. Is the share asked only with the errors as the σ's give them, or at every size of fluke? The two rules at the
   level part here.
3. With no push at all, the stated share and not more leaves every mass out of one series in twenty, though the
   readings say nothing about the mass. Does that stand, or is every mass kept there?
