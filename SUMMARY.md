# E20. What can be proved about ours36

The exact, single-body rule keeps the true mass at least 95% of the time at each shared fluke size, yet can reject every mass on a valid reading. The intervals returned by the current Python implementation can also miss the truth with probability approaching one at strong signal. These are three distinct statements. Base revision of the probe: 12d121685be979be6e5f8c6b5d30ed1af1e44d55.

| Proof obligation | Result |
| --- | --- |
| Some mass survives on every observation (R-2026-11-24-4) | In the continuous rule a best mass passes both score checks. The whole set is empty exactly when its hill check rejects that best mass. One correlated 3D reading gives a best possible hill p-value of 1/100 against a cut of 1/80. Orthogonal force and acceleration endpoint spaces guarantee a survivor. [T82 (19)](definition/theorems/T82.md) |
| The reported set covers the true mass | A fixed angle grid can miss the entire compatible interval. For an off-grid true mass, increasing the excitation of a single 3D reading with independent unit Gaussian errors drives coverage of the exported set to zero. [T82 (20)–(21)](definition/theorems/T82.md) |
| The mathematical rule covers the true mass | At each shared spherical error radius and every fixed signal, the exact-curve default rule covers at least 95%. A shifted-ball bound calibrates the hill check. The adaptive cutoffs give a set containing the one from the fixed dimension on every data set. [Radius argument](explore/e20_shared_radius.md) and [cutoff proof](explore/e20_adaptive_coverage.md) |
| Coverage and nonemptiness select a unique repair (F2) | Two comparison rules keep a neighborhood of every best mass and have the coverage guarantee, yet disagree about a finite mass on the same opposed readings. How disagreement should determine width remains open. [Comparison family](explore/e20_shared_radius.md) |

The production probe remains available for reproducing its failures. Two strict expected failures record the broken nonemptiness promises. The coverage proofs apply to a single body, with exact curves and jointly spherical errors across its readings. Two-body composition and independent heavy-tailed errors per reading have separate calibration questions.

Run the checks from this branch with `python -m pytest -q tests/test_e20* tests/test_ours36.py` in a shell that expands globs. With PowerShell use `python -m pytest -q -k "e20 or ours36"`.
