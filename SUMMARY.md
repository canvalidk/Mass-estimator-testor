# E28 · One body, two instruments and a persistent mass

[Start with the clarifications for the rewrite](explore/e28-clarifications.md) · Codex, 15 December 2026 · based on [tester main at b25d3ff](https://github.com/canvalidk/Mass-estimator-testor/tree/b25d3fffd38c64072a981d3fca93e1a316fc162c)

Two carts can agree on a total yet disagree about how that total is split between them. The same issue arises with one body when successive pushes favour different masses. The inventory shows where to bring each lesson back into the original argument and which steps the later experiments can reuse.

The [three supporting arguments](explore/e28-layer1-one-body.md) use the same reading, force $4$ and acceleration $2$.

- **§1 · Why that cost?** Change one display while keeping the old proposal available. The earlier charge cancels. Requiring a single proposal for both changes and zero cost on compatible readings determines the cost and fit. With separate proposals, even the rule that always charges zero passes the two comparisons.
- **§2 · What has to be kept?** At a common sensor deviation ratio, two sufficiently strong alternative readings with the channels swapped recover the two quantities governing future winners. Absolute correction budgets still need the third number. A fixed strength can fail on an unbounded class of histories.
- **§3 · What makes the measurement exact?** For exactly compatible isotropic readings, check the cost of twice the true mass. Its divergence is necessary and sufficient for uniform exclusion away from the truth. A single improving instrument is unnecessary. Independent total and reduced mass require the test for each body.

[Example checks](tests/test_e28_layer1.py) use the existing tester. The arguments are mathematical drafts for review. The Lean proofs, working equation, Gaussian instrument model and coverage rules are unchanged.

[Continue on E29](https://github.com/canvalidk/Mass-estimator-testor/blob/explore/e29-layer1-rewrite/SUMMARY.md) for [Gemini’s plan](https://github.com/canvalidk/Mass-estimator-testor/blob/explore/e29-layer1-rewrite/explore/e29-antigravity/README.md), [Stage A](https://github.com/canvalidk/Mass-estimator-testor/blob/explore/e29-layer1-rewrite/explore/e29-path2-math.md) and [the measurement arguments](https://github.com/canvalidk/Mass-estimator-testor/blob/explore/e29-layer1-rewrite/explore/e29-measurement.md).
