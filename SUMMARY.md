# E24 · Proofs and fast evaluation of ours37e

Branch `explore/e24-ours37e-speed` starts at pull request #8, commit `611e7ee`. The target is the original positive-mass conditional likelihood-ratio rule. Disagreement widening was dropped as a requirement.

## Proof results

- With one body, a fixed nonempty design, independent readings and their declared Gaussian error laws, the ideal set has **exactly 95% coverage at every mass and every fixed push**, including zero signal and the endpoints. If a mass inherits the relative likelihood of its best Newtonian push history, its support is $\exp[-(K-k)/2]$. This selects the ranking. Exact coverage at every push then fixes the conditional cutoff up to probability-zero differences. [One-body derivation and coverage proof](explore/e24_one_body.md)
- With a common instrument the entire set contracts when the whitened signal energy grows faster than the square root of the component count. Its interior limiting half-width is 1.96 standard errors. Coverage, symmetries and retaining the best fit still admit competing orderings at finite signal. [Concentration, limiting width and nonuniqueness](explore/e24_concentration.md)
- With two independently measured bodies of total mass 1, calibrating at their observed best split can exclude the true total too often, even at finite pushes with both masses positive. In one limiting example coverage is about **94.14%**. The cost curve still composes by minimizing over possible splits. Exact calibration requires one decision meeting the conditional size equations for **every** true split. Taking the supremum of valid split-specific p-values guarantees at least the stated coverage. [Short counterexample and its 94.14% limit](explore/e24_total_boundary.md) · [Second counterexample and the constraint on repairs](explore/e24_total_mass.md)
- The one-body proof exposed numerical decisions that disagreed with the ideal rule near the endpoints. The branch includes corrections and reproducible examples. Finite quadrature, interval inversion and fixed-seed mixed-instrument simulations have separate numerical limits. [Arc audit and corrections](explore/e24_arc_calibration.md)

## Running a proof check

- For a full result, call `met.ours37e.ours37e(readings)`. For a single proposed mass, call `p_value(readings, mass)`. To sweep candidate masses on one dataset, build `at = prepare_p_value(readings)` once and call `at(mass)`. The latter two paths skip interval inversion.
- For repeated one-body Gaussian trials with common unit noise, run `python tools/ours37e_coverage.py --readings 1 10 1000 --push 0 10 1000 --mass 1 --series 2000`. The output includes the seed, sampling error and inclusion count per cell. The tool samples sufficient statistics directly, so the amount of data allocated per trial stays fixed as the number of readings grows. Use full reports on raw readings to check interval extraction.
- For custom common-geometry experiments, `exact_clr_p_arc_many` broadcasts the observed rises, along-line energies and candidate angles. This path and the coverage tool use NumPy and SciPy. Ordinary scalar calls also work with the standard library.

## What changed

A common instrument's evidence curve, fitted extrema, curvature and along-line energy can be evaluated from two whitened columns reduced once per series. Accumulating the orthogonal residual directly retains precision at high push. Mixed-instrument calculations batch the seeded conditional draws and reuse projection bases. Two-body calculations cache splits and batch the refits. Both still use numerical searches.

Numerical findings that matter when using the implementation for proofs:

- Two scalar readings of (2000, 1000), with channel standard deviations (1, 1) and (2, 1), give a mixed-instrument example. At mass 2.001 with 99 draws and seed 7341, the original yielded 0.01. Trial fits at 2.000 and 2.002 establish a lower bound of 0.58 on those draws. Refining near the candidate recovers 0.58. The regression runs both numerical backends.
- With many components the conditional chi-square tail can change across a very narrow part of the quadrature interval. At 30,000 components, rise 3.84, energy 33,000, candidate angle 0.785 and arc 1.57, the previous quadrature gave about 0.55186. Adaptive integration gives 0.55478. Splitting panels at the chi-square transition resolves the discrepancy.

- At extremely high push, converting a mass to an angle and back can move it outside its interval. Candidate queries on the compact common-instrument curve now evaluate the residual directly in mass units. The code tests individual representable masses when a residual bound confines an interior fit to a handful of floating-point neighbours. A singleton at this resolution, or an enclosure of a continuous interval between representable masses, sets `unresolved_float_edges` on the one-body report.

Regression checks are in `tests/test_ours37e*.py`, including raw-vector, symmetry, endpoint, seeded-refit and quadrature comparisons.
