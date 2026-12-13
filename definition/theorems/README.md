# Theorems

One file per theorem. Each names the premises and theorems it rests on,
the test that checks it (or `none yet`), and its status. `[flat]` marks results that hold
only for the flat push; `[one pair]` marks results that need one noise pair.

| id | name | from | test | scope |
| --- | --- | --- | --- | --- |
| [T1](theorems/T01.md) | Exact branch | L1 | none yet | |
| [T2](theorems/T02.md) | Candidates | L1 | none yet | |
| [T3](theorems/T03.md) | Separation | L5, L14, L7 | none yet | comparison readout only, since 28 Oct |
| [T4](theorems/T04.md) | Ratio of means | T3, L5, L14, T21, L7 | partial | comparison readout only, since 28 Oct |
| [T5](theorems/T05.md) | Swap, readout half | T4 | yes | |
| [T6](theorems/T06.md) | Push weight | L8 (conditional form), L9, L10, L7, **T7** (sweep E2) | partial | |
| [T7](theorems/T07.md) | Prior once | L11 | none yet | |
| [T8](theorems/T08.md) | The law (ours29; ours30 since 29 Oct) | L1, L13, T6, T7, L10, L21, T31 | yes | |
| [T9](theorems/T09.md) | Stacked size | L12, L18 | yes | comparison readout only, since 28 Oct |
| [T10](theorems/T10.md) | The readout | T4, T8, T9 | yes | comparison readout only, since 28 Oct |
| [T11](theorems/T11.md) | Sufficiency | T8, T9, T6 | yes | comparison readout only, since 28 Oct |
| [T12](theorems/T12.md) | Combination | T8 | yes | |
| [T13](theorems/T13.md) | Totality | T8, T10, L2 | yes | |
| [T14](theorems/T14.md) | Zero readings give $s$ | L2, L3′, L4, T5 | yes | comparison readout only, since 28 Oct |
| [T15](theorems/T15.md) | Equal energies | T11, T5, L4 | none yet | comparison readout only, since 28 Oct |
| [T16](theorems/T16.md) | A tilt is an unseen reading | T8 | none yet | |
| [T17](theorems/T17.md) | Convergence | T8, T7 | none yet | |
| [T18](theorems/T18.md) | Width | T8 [flat], L13 | partial | |
| [T19](theorems/T19.md) | No mean | T8 | none yet | |
| [T20](theorems/T20.md) | Mixed-instrument no-go | T8, T14 | none yet | |
| [T21](theorems/T21.md) | C3 | L15, L16, L17, L18, composition | none yet | comparison readout only, since 28 Oct |
| [T22](theorems/T22.md) | Full covariance | L16 | none in met/ (only reference/noise_vs_signal/ours29_reference_checks.py rotates a covariance) | |
| [T23](theorems/T23.md) | Gaussian noise forced | L11, L20 | none yet | |
| [T24](theorems/T24.md) | Z holds for the law | T8 | yes | |
| [T25](theorems/T25.md) | Zero components carry nothing; $k$ does | T8 | yes | |
| [T26](theorems/T26.md) | Limits of per-reading rules | L19, T8 | none yet | |
| [T27](theorems/T27.md) | Own-world calibration | T8 (ours28) | none yet | |
| [T28](theorems/T28.md) | Mass and push scale are orthogonal | T8 (ours28) | none yet | |
| [T29](theorems/T29.md) | The readout fails Z | T10, L20 | yes | comparison readout only, since 28 Oct |
| [T30](theorems/T30.md) | The tempered law's two ends | C_i | yes | |
| [T31](theorems/T31.md) | The Bartlett power | L19 (scope), L20, L1, property N | yes | |
| [T32](theorems/T32.md) | The misfit is the pairings' disagreement in noise units | T8, L21, T30, the 30 Sept eigenvalue dictionary | partial | |
| [T33](theorems/T33.md) | Same window | the units build-up (units-and-axes record §6), L18, L19 | none yet | |
| [T34](theorems/T34.md) | Gain is the geometric mean of the pairings | L1, T1 | yes | |
| [T35](theorems/T35.md) | The parametrisation-free point is the median | L23 (proposed), T5 | yes | |
| [T36](theorems/T36.md) | The reading space, its metric, and one residual | the type, L3, L1, L22, L13 | yes | |
| [T37](theorems/T37.md) | The per-reading noise size: what believing Σ and T30 force | L18, L13, L8, L21, T30 | yes | |
| [T38](theorems/T38.md) | The supremum of the expected positive-mass misfit is k − ½ | T32, L13, L9, L10 | yes | |
| [T39](T39.md) | Ours32: repeated-signal consistency and the global-power tail obstruction | L1, L11, L13 (conditional noise), L18, T31, T36, T37 | yes | harvested 7 Nov from `codex/ours32-consistency`; not checked by Claude |
| [T40](T40.md) | Local curvature, tail preservation and experiment state | T31, T39, L11, L20, L3, L16; stated Gaussian-local benchmark | yes | harvested 7 Nov from `codex/ours32-consistency`; not checked by Claude |
| [T41](T41.md) | Divergent total signal need not identify mass | L1, L2, L13, L18, unrestricted type/L19; L11 under test; L16 for corollary | yes | harvested 7 Nov from `codex/ours32-consistency`; not checked by Claude |
| [T42](T42.md) | Sharp information growth for the flat Gaussian Bartlett law | T18, T31, T40, T41; stated Gaussian submodel and fixed-prior conditions | yes | harvested 7 Nov from `codex/ours32-consistency`; not checked by Claude |
| [T43](T43.md) | Leverage-sensitive interval calibration and a Z-safe spectral control | T18, T31, T41, T42; stated Gaussian/prior conditions | yes | harvested 7 Nov from `codex/ours32-consistency`; not checked by Claude |
| [T44](T44.md) | Factor averaging versus normalized whole-series cuts | T37, T39, provisional L21 cut; L19, L20; specified frozen noise module | yes | harvested 7 Nov from `codex/ours32-consistency`; not checked by Claude |
| [T45](T45.md) | Exact Gaussian score sets and the proper-law coverage boundary | L1, L13, L18, full Gaussian type; T43; proper positive output law | yes | harvested 7 Nov from `codex/ours32-consistency`; not checked by Claude |
| [T46](T46.md) | Positive-misfit quadratic weighting creates weak-signal bias | L13, L18; specified fixed weight class, T30, T42, T44 | yes | harvested 7 Nov from `codex/ours32-consistency`; not checked by Claude |
| [T47](T47.md) | Normal-score CDF recalibration and its tail boundary | T39–T40, T43, T45; explicit law-only/naturality class and Gaussian benchmark | yes | harvested 7 Nov from `codex/ours32-consistency`; not checked by Claude |
| [T48](T48.md) | Normalized Gaussian residual mixing and the latent-volume fork | T36–T37, T39; specified variance-independent declared-metric latent measure | yes | harvested 7 Nov from `codex/ours32-consistency`; not checked by Claude |
| [T49](T49.md) | Graph geometry, scalar curve volume and measure distinctions | T36, T45, T48; canonical Grassmann metric, fixed declared covariance | yes | harvested 7 Nov from `codex/ours32-consistency`; not checked by Claude |
| [T50](T50.md) | Gaussian operator graphs, TLS/Bingham profile and a vector score test | T45, T49; specified matrix experiment, full subspaces and selected tangents | yes | harvested 7 Nov from `codex/ours32-consistency`; not checked by Claude |
| [T51](T51.md) | CDF recalibration, independent composition and joint covariance | T47; explicit additional universal interchange axiom; specified centered-Gaussian benchmark | yes | harvested 7 Nov from `codex/ours32-consistency`; not checked by Claude |
| [T52](T52.md) | Infinite active information does not reveal an unknown signal allocation | T41; unrestricted fixed positive supports; proof-only sparse Gaussian mixtures | yes | harvested 7 Nov from `codex/ours32-consistency`; not checked by Claude |
| [T53](T53.md) | Sharp uniform energy-class consistency in rank-one Gaussian estimation | T42, T52; specified exact-energy Gaussian nuisance classes | yes | harvested 7 Nov from `codex/ours32-consistency`; not checked by Claude |
| [T69](T69.md) | The maximal-invariant likelihood and its limits | L13, T36; one-instrument Gaussian experiment (Moreira's reduction to a noncentral Wishart) | yes | B21, merged 17 Nov as delivered; not checked by Claude |
| [T70](T70.md) | The reading as a qubit; misalignment is imaginarity | T36, L9, L13, T30, L20; exact identities on 1D–3D readings, a no-go in the limit | yes | Claude, 7 Nov; row added 17 Nov (missed then) |
| [T71](T71.md) | What makes inertia a real scalar | L16, L22 (provisional), T36, T70; a linear inertia commuting with the stated symmetries | yes | B23, merged 17 Nov as delivered; not checked by Claude |
| [T72](T72.md) | Fisher consistency does not force sign-dependent reading statistics to cancel | L13, L18, L3, L16, T36, T39, T46; independent Gaussian scalar slice; a counterexample, not an adopted factor | yes | B25, merged 17 Nov as delivered; checked by Claude 17 Nov (O18) |
| [T73](T73.md) | The evidence curve with no starting law | T36, L13, L18, L2, L20, T24, T12 | yes | harvested 22 Nov from `explore/e13-unnormalized-evidence` (Can); checked by Claude |
| [T74](T74.md) | Evidence curves of two bodies compose with no starting law | T73, L5, L14, T5, T12 | yes | harvested 22 Nov from `explore/e13-unnormalized-evidence` (Can); checked by Claude; (6), the composite with a kept promise, from its insight 7; (7) harvested 29 Nov (E14-4, `ours35`'s `lump`, E19's probe), checked |
| [T75](T75.md) | Exact conditional tests of a candidate mass on the full type; the scale-free null; the two joined | T36, T45, T73, L13, L18, L20, L19, L10 | yes | harvested 22 Nov from `explore/e13-unnormalized-evidence` (Can); reimplemented and checked by Claude; a research reference, not in `equation.md`; (8)–(10) harvested 29 Nov from `explore/e18-door-b-spherical` (its E18-1, E18-2), checked |
| [T76](T76.md) | The weighted conditional scores: one exact family, two closed forms, no best member | T45, T75, L19, L10, L20, L11 | yes | harvested 22 Nov from `explore/e13-unnormalized-evidence` (Can; insight 9); checked by Claude |
| [T77](T77.md) | Noise-only readings beside a fixed result: what cannot be promised, and what must be carried | L11, L13, L18, T45, T76 | yes | harvested 22 Nov from `explore/e2-null-combination` (Codex); checked by Claude, the fixed-history form read only |
| [T78](T78.md) | On one scalar instrument four requirements have a model, and a family of them | L20, L11, T30, T45, T42, T43, L3, L4 | yes | harvested 22 Nov from `explore/e12-scalar-mass-proof` (Codex; its scalar proof); rewritten and checked by Claude, the limit theorem read and simulated; a witness, not an equation |
| [T79](T79.md) | T45's signed ranks are not one CDF: how much of a law the readings alone supply | T45, T73, L13, L18 | yes | harvested 22 Nov from `explore/e12-scalar-mass-proof` (Codex; the conditional-ranks note, first two sections); checked by Claude |
| [T80](T80.md) | A true statement about mass must be able to keep every large mass: what forces the kind of output | L2, L10, property N (R-2026-09-29-4), T45, T73, T75 | yes | Claude, 22 Nov, on R-2026-11-22-2; (1) is T45 §4 with its proof checked; the sort is provisional; sorts G28 |
| [T81](T81.md) | The point read off the curve: the least composes, composition at the point forces it, and it can sit at zero or infinite mass | T73, T74, L5, L14, L3, L11 | yes | harvested 23 Nov from `explore/e14-ours34-walls` (Antigravity with Can; its E14-1 and E14-2); proofs read and numbers recomputed by Claude; not adopted in `equation.md` |
| [T82](T82.md) | The discount under one unknown common scale: forced there and only there; what it costs where the declared σ is right | T45, T73, T76, T77, T81; R-2026-11-17-3 | yes | harvested 24 Nov from `explore/e14-ours34-walls` (its E14-5, E14-6, E14-7), checked by Claude on main's code; (5)–(8) and the sorts are Claude's, provisional; (9)–(12) harvested 29 Nov from `explore/e19-door-b-shared-fluke` (its E19-1, E19-2), checked; (13) Claude's, on R-2026-11-29-1; (14)–(16) from the same branch (E19-4, E19-7 to E19-10), (15) Claude's check; (17), (18) Claude's, on its final rule |
| [T83](T83.md) | Combining results in any order: what it forces on what is carried, and what it does not; with the curve alone, the unweighted score | L25, L20, T73, T77, T82; R-2026-11-24-1 | yes | harvested 24 Nov from `explore/e17-l25-and-g25` (its E17-L1, E17-L2), checked by Claude; (4) is Claude's reading; (5) harvested 29 Nov from `explore/e15-door-a-uniqueness` (its E15-1), the proof read. The rows were missing from this index until 29 Nov |
| [T84](T84.md) | The curve's least when the errors are not Gaussian, and on the whole arc: where L11's rate holds and where it stops | T81, T73, L11, L13, L18; B27 | yes | harvested 24 Nov from `explore/e17-l25-and-g25` (its E17-G1 to E17-G3), checked by Claude |
| [T85](T85.md) | The cut of the curve over positive masses keeps its level at every push and every size of fluke, with readings that share one noise shape | T73, T81, T82 (9); R-2026-11-24-4, R-2026-11-24-5, R-2026-11-29-1, R-2026-11-30-1 | yes | harvested 2 Dec from `explore/e22-ours37-proof` (Codex; the rule from `explore/e21-positive-sublevel`); checked by Claude in part: one step of the proof measured and not re-derived; measured on the unit noise shape only |
| [T86](T86.md) | What has to be carried: the curve, more than the curve, and more than the curve and the count | T85, T87 (6), T73, T74, T77, T83, T82 (10), (18); L20; R-2026-11-30-1, R-2026-12-02-2 | yes | harvested 2 Dec from `explore/e22-ours37-proof` (Codex, 1 Dec) and, for (7), (8) and the price of (6), from `explore/e20-ours36-nonemptiness` (Codex, 30 Nov); checked by Claude in part: E22's witness reproduced, the limiting step of its impossibility read and not checked; the comparison's level re-derived and measured, its kept sets not computed, its price at the ends of the range re-derived and measured; that the kept sets give away the curve, followed and run; that every curve is one reading's, Claude's 3D form of E20's scalar witness |
| [T87](T87.md) | What the cut of the curve leaves open, what is forced in it, and where it fails: the allowance's free parts, a tied least, two noise shapes, the coefficient on the least | T85, T82 (9), T81, T73; L3, L4, L16; R-2026-11-22-2, R-2026-11-29-1, R-2026-11-30-1, R-2026-11-30-2 | yes | harvested 2 Dec from `explore/e22-ours37-proof` (Codex, 30 Nov) and, for (6), from `explore/e20-ours36-nonemptiness` (Codex, 30 Nov); checked by Claude in part: the exponent and the tied least re-derived, the least coefficient on one instrument measured, two noise shapes reproduced, the forced coefficient re-derived and its law measured; the shape of the last part read only |
| [T88](T88.md) | The stated level, neither under nor over: which rules meet Can's test of success, and what meeting it costs | R-2026-12-02-3, R-2026-12-02-4; T75 (1), (2), (5), (6), T82 (13), T78 (6), T85, T87, T73; L13, L18 | yes | Claude's, 2 Dec, at Can's word; (2) and (5) proved for one noise shape, the rest measured on one body with one noise shape (54 cells, 40,000 series each) |
| [T89](T89.md) | Exact one-body coverage of the conditional rise test on the physical arc, endpoint atoms, contraction and the freedom of ordering | T73, T75 (1), T88 (2), (5), L13, L18 | yes | Codex, 12 Dec 2026, from E24 and PR 8. Ideal rule proved for fixed Gaussian designs. Numerical limits and scores in [O18](../../problems/O18.md). |
| [T90](T90.md) | When the rise is forced as a ranking. Two distinct instrument geometries suffice under score additivity. One leaves alternatives. | T73, T83 (1), T89 (3)–(4) | yes | Codex, 12 Dec 2026, from E25. Includes the physical boundary reversal, conditional power tradeoff and the extra premises needed for uniqueness. |
| [T91](T91.md) | Information needed for later pooled decisions. The absolute curve and count characterize one common geometry. A mixed sum can lose the rejection decision. | T73, T77 (6), T83, T86 (7)–(8), T89 | yes | Codex, 12 Dec 2026, from E26-4. Future pooling proof and measured examples in the ideal one-body model. |
| [T92](T92.md) | A fitted split can undercover at positive masses. Exact similarity forces rejection at size alone beside a measured resting body. | T73, T74, T89, T90 | yes | Codex, 12 Dec 2026, from E24 and E25. Two boundary proofs, a power bound near rest and the growth condition for quadratic score composition. |
| [T93](T93.md) | Conditional screening and the cost of preserving one-sided component exclusions | T74, T89, T92 | yes | Codex, 12 Dec 2026, from E25 and E26. Ideal lower coverage guarantee, repaired boost bound and counterexample to E26's first boundary claim. |
| [T94](T94.md) | Which paired experiments reduce to one slope and which quantity each identifies | T73, T89, T90, T92 | yes | Codex, 12 Dec 2026, from E26. Projection of joint errors for a total, reduced mass or ratio. Conditional on the stated physical design. |
| [T95](T95.md) | Coverage at every shared error radius, selection on nearly identical observations and the obstruction to equality | T82, T85, T88, T89 | yes | Codex, 12 Dec 2026. E20's ideal ours36 proof and E22's all-radius condition. |
| [T96](T96.md) | Positive mass cut versions, the finite calibration shortfall, the spread correction and composition beside a missing body | T74, T85, T87, T92, T95 | yes | Codex, 12 Dec 2026. E21 and E22. T74 running minimum restored in `ours37e` for an absent component. |
| [T97](T97.md) | What pooled evidence loses about repeat precision, and a five-sum construction for scalar and full isotropic 3D rows | T83, T85, T86, T91, T95, T96 | yes | Codex, 12 Dec 2026. E20 and E22. Includes the contiguity step and a separate experimental bound. |
| [T98](T98.md) | Conditional score optimality on the local triple, alternative linear weights across instruments and the cost of weighting the rise | T45, T73, T75, T76, T81–T83, T89–T91 | yes | Codex, 12 Dec 2026. E15–E17. |
| [T99](T99.md) | Spherical conditioning at a maximum, a two-row rejection bound and the limits of the shared-scale checks | T75, T82, T83, T88, T95 | yes | Codex, 12 Dec 2026. E17–E19. |
| [T100](T100.md) | What binary comparisons and added noise determine, and when four real coordinates are minimal on one scalar instrument | T36, T73, T78, T79, T83, T89–T91, T97 | yes | Codex, 12 Dec 2026. E12. |
| [T101](T101.md) | Information in a join, two labelled precisions, a persistent false total and the distinction between a pair and its projections | T31, T51, T74, T81, T92–T94 | yes | Codex, 12 Dec 2026. E12–E14. |
| [T102](T102.md) | A specified Student error and a positive definite metric. Conditional calibration, composition and an isotropy search failure | T36, T48, T50, T71, T73–T76, T89, T99 | yes | Codex, 12 Dec 2026. E13. |
| [T103](T103.md) | Correlated channels give different thresholds for mean misfit and tail calibration | T36, T38, T89, L13 | yes | Codex, 12 Dec 2026. E12. |
| [T104](T104.md) | When known masses and indifferent readings force the order or the rise on one instrument, and why confidence decisions cannot travel the same way | T36, T73, T89, T90, T101 | yes | Codex, 12 Dec 2026. Conditional on extra comparison requirements. |
| [T105](T105.md) | Counts by noise geometry, what later best fits identify and when adding separate scores forces the rise | T36, T73, T74, T83, T89, T91, T104 | yes | Codex, 12 Dec 2026. Full measurement record. |
| [T106](T106.md) | Exact calibration, precision at strong signal and spread on fixed conflict can hold together | T30, T89, T91, T105 | yes | Codex, 13 Dec 2026. One-body counterfamily. |
| [T107](T107.md) | Conditional uniqueness at weak signal and incompatible optimal decisions at two fixed strengths | T89, T90, T105, T106 | yes | Codex, 13 Dec 2026. Uniform power interpretation of S. |
| [T108](T108.md) | Exact coverage, stable inclusion and a single symmetric point inside the set conflict | T87, T89, T95 | yes | Codex, 13 Dec 2026. Opposition and the stronger sphere promise. |
| [T109](T109.md) | When opening force or acceleration last forces the full least squared correction | T36, L1, L13, L18, L19 | yes | Codex, 13 Dec 2026. Two alternatives for sensor agreement. |
| [T110](T110.md) | Six ordinary readings compare support across two records by the winning assignment | T36, T73, T105, T109, L5 | yes | Codex, 13 Dec 2026. No exact total or standard. |
| [T111](T111.md) | Decisive replication selects the conditional rise among exact quotes, a weak repeat can reverse it | T73, T89, T106, T107, T110 | yes | Codex, 13 Dec 2026. Extra objective for retained true claims. |
| [T112](T112.md) | Universal spread at fixed conflict allows avoidable false inclusions | T89, T106, T107, T111 | yes | Codex, 13 Dec 2026. Two explicit conditional improvements. |
| [T113](T113.md) | A smooth score preserving the mass order and C improves the saturated T106 rule | T89, T106, T107, T112 | yes | Codex, 13 Dec 2026. Existence at 95%, with a numerical section. |
| [T114](T114.md) | Exact coverage and comparison C conflict with unbiased testing off the midpoint | T89, T107, T111 | yes | Codex, 13 Dec 2026. One 3D row and a calibrated rival. |
| [T115](T115.md) | Agreement across all future fits amounts to pointwise order, leaving the quote open | T36, T89, T106, T110, T111 | yes | Codex, 13 Dec 2026. Deterministic and noisy continuations. |
