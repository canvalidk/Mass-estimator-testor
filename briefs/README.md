# Briefs: work queued for other agents

One file per brief. A brief is **one sorted fork and a named deliverable** (CLAUDE.md): a test, a
counterexample, a derivation or code, written into a named theorem or problem file. Claude writes a
brief only after sorting the fork; a question that is not sorted stays in its problem file. Can may
add, reorder or strike any brief.

## How a brief moves (provisional, 7 Nov 2026, R-2026-11-07-2)

1. **Claude writes it:** the fork, the deliverable, the file and slot it goes into, and about how
   long. A brief branches from `main`; material it needs that exists only on an exploration branch
   is harvested to `main` first (`../explore/README.md`).
2. **Codex runs it** on `codex/<id>` and pushes (below, "For the agent running a brief").
3. **Claude merges it as delivered:** resolves conflicts so it sits with what is there, runs the
   audit and the suite, writes the brief's status line and one `docs/STATE.md` log line (what it
   found, which premise or hole it names), and marks it `merged <date>`. Claude owns where the
   result sits and what links to it. A result nobody has checked says so in its status line
   ("Codex, Bnn; not checked by Claude").
4. **`returned`** only when the branch cannot be merged: it breaks `main`'s suite, or writes outside
   the files the brief names.

## The queue

| Brief | Item | Deliverable, in one line | Status |
| --- | --- | --- | --- |
| [B01](B01-robot-budget.md) | O16 | The robot's noise budget declared from calibration-side data, then the rerun | merged 2026-10-31: the calibration-side budget does not close the gap (all four answers no or mixed); the robot is a phase-one testbed (R-2026-10-31-1) |
| [B02](B02-positivity-supremum.md) | O13 | Prove S_k = k − ½ and sup E[Q] = k − 1 (the sorted numerator rests on both) | merged 2026-10-31: both proved (not attained at finite strength), T38; load-bearing for ours30 only if G18 keeps O12's meaning |
| [B03](B03-composition-preset.md) | O2, Gaps | `tools/composition_coverage.py` as a `met run` preset kind, same numbers | merged 2026-10-31: the preset reproduces the 28 Oct ours29 study exactly (same JSON as the original script); locked to that historical run |
| [B04](B04-eta-effective-readings.md) | O14 | Is J's finite-N bias a function of effective readings under the law? | merged 2026-10-31: the n_eff identity holds only for fixed nonnegative curvatures; ours30's are signed (target mean −∞); η′'s coverage reported, not adopted |
| [B05](B05-gaussian-consistency-route.md) | O4, T23 | The consistency route to the Gaussian model under the tempered evidence, written out | merged 2026-10-31: neither route forces the Gaussian as stated; the consistency route found ours30 fails L11 (G22) |
| [B06](B06-write-out-the-law-theorems.md) | T16–T19, T24, T25 | The proofs of six theorems about the law, written into their files | merged 2026-10-31: all six written; T16, T17, T25's statements need conditions (scope lines added); T17 holds for fixed N only |
| [B07](B07-t6-argument-into-the-file.md) | T6 | The per-reading factor's argument moved from the O3 record into T06.md, with its two stated limits | merged 2026-10-31: written; the brief's L7 citation for the coefficient was mis-sorted (L7 calibrates a point); the remainder attaches to G18 via T36's homogeneity |
| [B08](B08-starting-law-family.md) | O6, T28 | The family of the starting law derived in one place (L3, L4, properness) | merged 2026-11-01: the family derived (density and general-law forms); T28 written; no member selected |
| [B09](B09-demoted-theorems-bookkeeping.md) | audit, O2, O5, ladder | The nine theorems and L12 that the median took off the path, marked as such; the audit reports it | merged 2026-11-04: the nine comparison-readout theorems, L12 and O5 marked, not removed; the audit tags T21 as not load-bearing |
| [B10](B10-short-proofs.md) | T5, T12, T13, T22 | Four short proofs written into their files; T5 re-derived for the median | merged 2026-11-04: T5 (for the median), T12, T13, T22 written; statements unchanged |
| [B11](B11-scale-branch-law.md) | O14, O7 | The raw law on the "Σ up to a scale" branch, π·K^−(n/2+a−1): derived, tested, coverage against ours30; null readings | merged 2026-10-30: the law is improper on valid inputs (false premise, stopped correctly) |
| [B12](B12-admissible-tempering.md) | L24, O14 | Which temperings are cut posteriors of a mean-1 noise-size law (Bernstein test): ours30's g, the smooth form, the floor, T37 controls; and η | merged 2026-10-30 |
| [B13](B13-gleser-hwang-hypotheses.md) | O15, property N | Gleser–Hwang's hypotheses checked against the type; the corner's corollary proved; one test | merged 2026-11-04: infimum coverage 0 at every finite N; the planted ce^{±3} floors are positive (not 0), and under ours30 they erode with N (G22) |
| [B14](B14-modified-profile-likelihood.md) | O15 | Barndorff-Nielsen's modified profile likelihood for the latent pairs: the one non-hierarchical cure not yet checked; m-free or not | merged 2026-11-04: not flat (Jacobian 1/|cos(θ − θ̂)|) but not a law: poles at positive masses on anti-parallel readings; O15's table closed |
| [B20](B20-anchor-line-bookkeeping.md) | T54–T65, G24, G27 | The score-law and anchor constructions marked as benchmarks | struck 2026-11-04: moot; exploration branches are never merged (`../explore/README.md`) |
| [B15](B15-eta-with-the-conditional-score-variance.md) | O14, O18, G3, G26 | η with T45's exact conditional score variance in place of the fitted J: does it reach the target Δ/(Δ+M) at small N and under leverage (T43), and on T39's pair? | merged 2026-11-07, as delivered (not checked by Claude): T45 gives the working-model conditional score variance; η_C (opt-in in ours33, default unchanged) improves the flat leverage benchmark but misses the small-N target Δ/(Δ+M), and on T39's pair η_C = 0.036, not 1; G3 and G26 stay open |
| [B16](B16-the-width-without-the-starting-laws-tails.md) | O18, step 18, R-2026-09-29-3 | The quoted width computed on the evidence L alone: when it is proper, its coverage, and the fraction "unresolved"; beside ours33's π·L width | merged 2026-11-07, as delivered (not checked by Claude): false-premise stop; ours33's evidence alone is improper in mass and in log mass on every finite valid series, disagreeing readings included, so no width exists without π; no study run |
| [B17](B17-what-fixes-t48s-latent-measure.md) | T48, T36, G19 | What singles out T48's latent measure (b = 0, exponent (ν+k)/2): T36 and L13, an input, or nothing | merged 2026-11-07, as delivered (not checked by Claude): my provisional T36 forcing of T48's latent measure is refuted (b = −1 also gives a unit-total residual law); fixed-v normalization would select b = 0 but is an extra rule; G19 stays a sort/rule hole |
| [B18](B18-composition-coverage-under-ours32-and-ours33.md) | O2, L5, L14 | Composition at the level of the law under ours30, ours32, ours33 (clause (c) as coverage), truth at c and 4c; warp before or after the pushforward | merged 2026-11-07, as delivered (not checked by Claude): presets for ours30/32/33, 400 replicates, truth at c and 4c: weak centred sums under-cover on every probe; under ours33 the warp's order matters (composite coverage 87.75% warp-before against 91.75% after), as T51 predicts; no order or dependence model adopted |
| [B19](B19-l11-against-the-tls-consistency-literature.md) | O19, L11, G25 | L11's growth condition translated from Gleser, Gallo, Kukush–Van Huffel and Shklyar; which is T42/T53's threshold | merged 2026-11-07, as delivered (not checked by Claude): the literature's scalar rate is Δ_N/√N → ∞ (Gallo, Kukush–Van Huffel, Shklyar), equal to T42's and T53's threshold; T41's Δ_N ~ log N fails it; L11 unchanged (a rule, G25) |
| [B24](B24-the-width-and-eta-against-the-weak-instrument-literature.md) | G28, G3, G26, O15, O14 | The quoted width and η against the weak-instrument literature (Moreira, Chao–Swanson, Mikusheva–Sun, Dufour): the mapping checked, the threshold, the test-inversion sets and the variance corrections in the type's terms, each against the premises | merged 2026-11-17, as delivered (not checked by Claude): corrected canonical mapping and threshold quantifiers; AR/LM/CLR premise and exact null-shape audit, with T45 identified; Bekker/HHN/MS variance targets distinguished in O14/O15 and deterministic checks supplied (Codex, 10 Nov 2026; unverified original statements marked). **Read by Claude 17 Nov** (`problems/O14.md`, 17 Nov, point 7): Dufour's bound, the Z verdicts and the variance table used; its shape tables and source citations not checked. |
| [B25](B25-which-reading-factors-keep-the-truth.md) | G19, G22, T46 | Which per-reading factors keep the truth as the population optimum at every signal size (Fisher consistency; Zamar, Cheng–Van Ness), and what bounded confidence then forces; T72 with tests | merged 2026-11-17, as delivered; checked by Claude 17 Nov, no error (`problems/O18.md`): T72 proves a residual-increasing, sign-dependent Fisher-consistent counterexample, with deterministic quadrature and T30-failure checks; explicit counterexample stop before tail-family classification (Codex, 10 Nov 2026; not checked by Claude). |
| [B21](B21-maximal-invariant-likelihood.md) | O15, G3, O14 | Moreira's maximal invariant likelihood: the groups (per reading, and $O(Nk)$ across readings on one instrument), the noncentral-Wishart law of mass, its tempering against η's target, checked against the premises | merged 2026-11-17, as delivered (not checked by Claude): T69 derives the groups, invariant laws and profile curvature target; both laws fail Z and T30. O15 records the 2,400-series coverage comparison; L10/L19 permission and full property N remain open. Delivered 2026-11-10, Codex. **Read by Claude 17 Nov** (`problems/O14.md`): spot-checked, not fully; it does η's weak-signal job from the declared noise and gives no discount. |
| [B22](B22-eta-from-the-gram.md) | G3, O14, T70 | ours30 with η_G = 1 − Q/H (the series' Gram) in place of the Bartlett η: premises (Z, L3, swap, T30, L11) and coverage beside ours30 | merged 2026-11-17, as delivered (not checked by Claude): opt-in Gram eta on both bases, 21 premise/option tests and 28-cell paired coverage study; G22 persists, sign-blind T30 fails, and full-type negative eta leaves G3 open (Codex, 2026-11-17). **Read by Claude 17 Nov** (`problems/O14.md`): the coverage table reproduced from its tool; the premise table and the negative-η example not rechecked beyond their tests. |
| [B23](B23-what-makes-mass-real.md) | G10, O17, T70 | What makes mass real: the commutant of SO(k) and O(k) for k = 1, 2, 3 (Schur); in 2D rotations leave a phase and parity removes it; T71 with tests | merged 2026-11-17, as delivered (not checked by Claude): T71 derives the real commutants and their misfits. The true-push stabilizer retains scalar $Q$, while an independent axis gives zero misfit. Seeded tests and the O17 scope comparison are included (Codex, 17 Nov 2026). **Read by Claude 17 Nov** (`problems/O17.md`): T71 sound by inspection; it corrects the brief's sort (frame bookkeeping forces nothing). |
| [B26](B26-the-starting-law-under-lumping.md) | O6, G27, O2 | Is the starting law's family closed under the sum and the parallel sum (stable laws against L4); and how much of B18's weak-signal under-coverage the starting law alone accounts for | merged 2026-11-17, as delivered (not checked by Claude): closure at equal centres forces a point mass for both operations. Half-Cauchy quantiles and the 18 matched B18 weak cells are in O6 and O2 (Codex, 2026-11-17). **Read by Claude 17 Nov** (`problems/O6.md`): the closure proof checked line by line, the quantiles by simulation; the B18 replay table not checked beyond its tests. |
| [B27](B27-the-identifying-rate-on-vector-readings.md) | G25, O19 | L11's rate on vector readings: what replaces N (claimed: the noise dimensions Σkᵢ) with a lower bound and an attaining estimator; then unequal noise ratios, correlated channels, proper subspaces | merged 2026-11-17, as delivered (not checked by Claude): O19 gives the sharp component-count rate for common ratios and uniformly conditioned effective covariance, the sharp weighted rate for unequal independent channels, and a fixed-history obstruction when covariance geometry degenerates. Finite identities are checked in tests/test_vector_identifying_rate.py (Codex, 17 Nov 2026). **Read by Claude 17 Nov** (`problems/O19.md`): two claims checked independently; the lower bounds and the degenerate counterexample not checked. |
| [B28](B28-tropical-point-uniqueness.md) | O20, O2, G6 | Does `T74` infimal-convolution composition (`L5` + `L14` on `T73` curves) uniquely force $\arg\min_{m>0} K(m)$ on interior-minimum curves, and what obstruction or extension arises at boundary minima (`0`/`∞` on one-sided sets) and ties? | struck 2026-11-23 (Claude): delivered by the harvest of `explore/e14-ours34-walls` as T81 (uniqueness holds on interior-least curves given composition at the point, units and consistency; no positive value works at a one-sided curve; the endpoint numbers in `tests/test_curve_point.py`) |
| [B29](B29-the-leftover-held-rule-checked.md) | T116, R-2026-12-18-1 | T116's proof broken or confirmed step by step; an evaluation of the tail that shares no code with Claude's; the level by fifths of leftover at four levels | open |
| [B30](B30-is-the-leftover-held-rule-forced.md) | T116 (7)–(8), T90 | Is the rule forced once the share is asked at each size of leftover: (8) proved or refuted, the class in which it is unique named, and what the leftover carries about the mass | open |
| [B31](B31-the-leftover-held-on-mixed-geometries.md) | T116, T89, T91, O18 | The leftover held when readings do not share one error shape: the level, a calculation of the tail, opt-in code and tests, what has to be carried | open |
| [B32](B32-the-leftover-held-for-two-bodies.md) | T92, T93, O20 | Two bodies and only their total: T93's tails taken given both leftovers; T92's 94.14% and T93's screens recomputed | open |

Order is priority. Since 29 Oct briefs are cut from the holes table in `../definition/proof.md` §5 (the *derive* rows); a brief names its hole. Several can run at once: each writes to different files, except the one log line each adds to `docs/STATE.md`.

## For the agent running a brief

1. Read `CLAUDE.md`, `TASK.md`, the brief, and the problem file it names.
2. Branch from the current `origin/main` as `codex/<brief id>` (for example `codex/b02`).
   One brief per branch. Never branch from another agent's branch.
3. Do what the brief says, nothing outside it. The brief's "Do not" list is binding. If the
   brief turns out to be mis-sorted (its premise is false), stop, write why into the problem
   file's attempts, and finish as below: that is a result.
4. Run `python tools/audit.py` and the full suite. Both must pass; audit findings unchanged
   unless the brief says otherwise.
5. Last commit: set this brief's status line to `done: <one line of what was delivered>` on
   your branch. Push the branch. **Never push to `main`, never merge.**

## For Claude, at each catch-up

`git fetch`; every `codex/<id>` branch marked `done` is merged (How a brief moves, 3–4). Then sort
what has come up since and add briefs.

## Status values

`open` · `done: …` (agent, on its branch) · `merged <date>` (Claude) ·
`returned <date>: <reason>` (Claude) · `struck <date>: <reason>` (Can or Claude)
