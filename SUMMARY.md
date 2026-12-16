# E29 · Layer 1 rewrite and measurement premises

**16 December 2026** · [E28 background](https://github.com/canvalidk/Mass-estimator-testor/blob/703acc2d27ffbeeaca313590b9adfabd058036bb/SUMMARY.md)

1. [Gemini’s plan](explore/e29-antigravity/README.md) covers the mathematical rewrite, the Lean migration and the later English presentation. The inventory preserves its references to the earlier E28 arguments.
2. [Stage A](explore/e29-path2-math.md) derives the cost and the fitted proposal for spanning sensor blocks, then applies the result to one body, independent bodies, shared acceleration, opposite forces and isolated collisions. The [assumption audit](explore/e29-path2-math.md#6-assumption-audit) separates instrument facts from measurement requirements.
3. [Stage B requirements](explore/e29-path2-math.md#what-stage-b-has-to-preserve) match the 45 baseline claims to the proofs, specify the original upgrades and resolve the import order for Lean. The general refactor and audit are pending.

The original Path 2 work stops here. The conditional last charge and a common fitted proposal are measurement premises. The later investigations below are separate from the refactor.

## Separate investigations

1. [What would Newton have to predict wrongly?](explore/e29-measurement.md) shows that the worst standardised linear miss gives the least allowance for one compatible history. The open question is why an independent part of the record that agrees exactly may be set aside. L1, L13, L18 and declarative replay still allow a fourth-power rule with a different winner.
2. [Why square the corrections?](explore/e29-measurement.md#8-why-square-the-corrections) traces the origins of chi-squared and asks when a common independent observation must leave a cost difference unchanged.
3. [What remains after settling one prediction?](explore/e29-finite-progress.md) asks whether resolving an independent discrepancy must reduce the correction still owed. For one scalar pair this premise fixes the fit and, with continuity and the stated assumptions, the mass ranking. The numerical scale remains open.
4. [What must an estimator remember?](explore/e29-update/README.md) derives the scalar cost and precision weights if the previous fit and calibrations determine both the next fit and the cost increment. A separate Lean proof checks this and shows how ordinary updating can change the winning mass.
5. [Why does the discrepancy get squared?](explore/e29-gaussian/README.md) compares three Newtonian proposals on one record. Preserving numerical score differences under Gaussian sufficiency forces the square. Lean also checks a repeated-gauge argument for the full history and a fourth-power rule that keeps every ranking.
6. [Classical Layer 1 without assuming Gaussians](explore/e29-antigravity/04_nongaussian_layer1_overview.md) drops the Gaussian stipulation by taking the sensor error cost $\ell_i(e)$ as a declared instrument input. It gives worked hard-box, Laplace and Cauchy examples, separates Gaussian-free Layer 1 theorems from Gaussian-only bonuses (such as finite-dimensional Gram compression), maps the five squared-error investigations onto the same boundary, and scopes the structural parallel to quantum state functions.

[Stage A checks](tests/test_e29_path2.py) · [Measurement checks](tests/test_e29_measurement.py) · [Earlier E28 examples](tests/test_e28_layer1.py)

The working equation, calibration and coverage rules are unchanged.
