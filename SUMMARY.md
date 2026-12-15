# E28 · One body, two instruments and a persistent mass

[Read the three English proofs](explore/e28-layer1-one-body.md) · Codex, 15 December 2026 · based on [tester main at b25d3ff](https://github.com/canvalidk/Mass-estimator-testor/tree/b25d3fffd38c64072a981d3fca93e1a316fc162c)

The same reading, force $4$ and acceleration $2$, runs through the three arguments.

- **§1 · Why that cost?** Change one display while keeping the old proposal available. The earlier charge cancels. Requiring a single proposal for both changes and zero cost on compatible readings determines the cost and fit. With separate proposals, even the rule that always charges zero passes the two comparisons.
- **§2 · What has to be kept?** At a common sensor deviation ratio, two sufficiently strong alternative readings with the channels swapped recover the two quantities governing future winners. Absolute correction budgets still need the third number. A fixed strength can fail on an unbounded class of histories.
- **§3 · What makes the measurement exact?** For exactly compatible isotropic readings, check the cost of twice the true mass. Its divergence is necessary and sufficient for uniform exclusion away from the truth. A single improving instrument is unnecessary. Independent total and reduced mass require the test for each body.

[Example checks](tests/test_e28_layer1.py) use the existing tester. The arguments are mathematical drafts for review. The Lean proofs, working equation, Gaussian instrument model and coverage rules are unchanged.
