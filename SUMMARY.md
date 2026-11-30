# E22. What can be proved about ours37

Ours37 is the E21 positive-mass sublevel rule at `77f4c98`. Its continuous mathematical rule always keeps a neighborhood of every best physical mass. Its single-body 95% confidence promise fails across different instrument geometries.

| Question | Result |
| --- | --- |
| Does the original cover at each shared error size? | Two scalar instruments can supply two competing fits when the true mass is 3. A proven rejection event bounds coverage by **92.8474%** at radius 100 and **94.0395%** in a second experiment at radius 4. The limiting rejection probability can approach **10%**. [Construction, finite bounds, and necessary limiting cutoff](explore/e22_heterogeneous_certificate.md) |
| Does the point respect the swap? | The set and a unique minimizing point do. Twelve symmetric, opposed vector readings have best masses zero and infinity and exclude the reciprocal fixed point 1. No frame-invariant, reciprocal-equivariant scalar can belong to that set. [Tie obstruction and set-valued repair](explore/e22_ours37_proof.md#symmetries-and-a-tied-point) |
| Where does its calibration work? | On a common whitened rotation, the mathematical calibration covers at every signal and radius for any fixed comparison count from 1 to the physical dimension. This includes the original one-block common-geometry rule at zero signal. The general data-dependent count needs an additional argument. [Coverage proof](explore/e22_common_signal.md) |
| Which strong-signal result survives? | On any fixed positive-definite design with growing signals in every reading and at least two retained dimensions, the literal mathematical rule contracts to truth. The sharp interior Student width and the distinct one-sided endpoint limits follow by a local projection expansion. [Derivation](explore/e22_ours37_proof.md) |
| Is there a continuous covered adaptive repair? | Yes on the common geometry. A monotone upper bound for the calibration and a floor that grows as the effective count approaches one give finite-sample coverage, exact zero neutrality, continuous clipped cost and sharp interior width. Two allowed repairs still give opposite answers on mass 0.6. [Rule, code and checks](explore/e22_ours37_proof.md#a-continuous-covered-repair-for-a-common-instrument) |
| Can one restore coverage on different instruments? | Re-fit every competing mass under a conditional rotation of the residual at each candidate, account for the relative fitted and residual lengths, and take a physical-cost sublevel. This gives finite-sample coverage across all declared covariance blocks and strong-signal contraction for the stated fixed designs. The two-scalar implementation includes outward interval enclosures and recovers the one-row result continuously as a reading fades. [Proof and numerical scope](explore/e22_conditional_repair.md) |

The finite cutoff, a sufficient compact carried state for the general repair, and equal precision under two-body composition remain open. The confidence promise throughout conditions on one shared spherical error size. Coverage averaged over Gaussian error sizes is a separate claim.

[Proof overview and obligations](explore/e22_ours37_proof.md) · [Original E21 rule](explore/e21-positive-sublevel.md) · [E20 proofs used here](https://github.com/canvalidk/Mass-estimator-testor/blob/ca5a26a/SUMMARY.md)

Run `python -m pytest -q -k "e22 or e21 or ours36"` from this branch.
