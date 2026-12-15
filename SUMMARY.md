# E28 · What forces the Layer 1 cost?

[Stage A · Mathematical rewrite](explore/e28-path2-math.md) · 15 December 2026 · [Path 2 plan](explore/e28-antigravity/README.md)

**Part I** derives the cost and fitted proposal for any finite spanning family of sensor blocks. Earlier schedules turn out to be nonnegative. An unobserved direction can hide either the cost or the fit. The [assumption audit](explore/e28-path2-math.md#6-assumption-audit) separates what the instrument supplies from the requirements that force pooling and reuse.

**Part II** applies the proof to one body, independent bodies, shared acceleration, opposite net forces and isolated collisions. Two carts can agree on a total yet disagree about the split between them. A later labelled trial can expose that disagreement. Sections 9–10 add a [three-split test](explore/e28-path2-math.md#three-tests-for-exact-coupled-data) for uniform exclusion with exact data and varying independent isotropic precisions. Each test is needed in that class.

The [earlier clarifications](explore/e28-clarifications.md) and [three supporting arguments](explore/e28-layer1-one-body.md) explain where the changes came from.

- **§1 · Why that cost?** Change one display while keeping the old proposal available. The earlier charge cancels. Requiring a single proposal for both changes and zero cost on compatible readings determines the cost and fit. With separate proposals, even the rule that always charges zero passes the two comparisons.
- **§2 · What has to be kept?** At a common sensor deviation ratio, two sufficiently strong alternative readings with the channels swapped recover the two quantities governing future winners. Absolute correction budgets still need the third number. A fixed strength can fail on an unbounded class of histories.
- **§3 · What makes the measurement exact?** For exactly compatible isotropic readings, check the cost of twice the true mass. Its divergence is necessary and sufficient for uniform exclusion away from the truth. A single improving instrument is unnecessary. Independent total and reduced mass require the test for each body.

[One-body checks](tests/test_e28_layer1.py) · [Stage A checks](tests/test_e28_path2.py) · [Original base](https://github.com/canvalidk/Mass-estimator-testor/tree/b25d3fffd38c64072a981d3fca93e1a316fc162c)

Mathematical arguments for review. The Lean rewrite and kernel audit are Stage B. The working equation, Gaussian instrument model and coverage rules are unchanged.
