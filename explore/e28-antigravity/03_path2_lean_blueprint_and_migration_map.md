# 03 · Path 2 Lean Blueprint, 52-File Migration Map & Execution Checklist

This document translates the goals (`01`) and triaged ideas (`02`) into a concrete, tightly scoped target layout for `VD-mass-estimator-lean` (pinned baseline: `1a98105`, 52 modules in `VDMass/`, 7,376 lines + `Audit.lean`, 780 lines).

---

## 1. Target Path 2 Module Architecture

Organize `VDMass/` cleanly into **two logical layers** (either via subfolders `VDMass/Core/` and `VDMass/Newton/` or clearly prefixed modules — choose whichever keeps `lake build` and per-module `leanchecker -v` cleanest and fastest):

### Part 1 · Core Declarative Constraint-Cost Engine *(zero mention of force, acceleration, or mass)*

| Module | Contents & ideas implemented | Replaces / consolidates |
| --- | --- | --- |
| `Core/Precision.lean` | `Precision V`, `sq`, `fit`, `cost`, `split`, `unique_fit`, `shift`, `in_span` (`FiniteDimensional ℝ V`). | `Precision.lean` (kept essentially intact). |
| `Core/PrecisionSlope.lean` | `eq_fit_direction` (55 lines — works for arbitrary correlated precision and any $k$). | `PrecisionSlope.lean` (kept intact). |
| `Core/Transport.lean` | Generic linear-equiv transport of `Precision`, `sq`, `cost`, `fit`, and `BlockReveals` (`cost_transport`, `fit_transport`). *(Newton-specific unit/frame/swap corollaries move to `Newton/OneBody/`.)* | Generic half of `Transport.lean`. |
| `Core/Covariance.lean` | Full-row-rank matrix residual formula `cost_eq_residual` and `residual_posDef` for any linear constraint matrix $N$ and positive-definite $\Sigma$. *(Newton-specific `newtonRow` moves to `Newton/OneBody/`.)* | Generic half of `Covariance.lean`. |
| `Core/Parametric.lean` | Continuity of `M.cost (range (f x)) z` for continuously varying injective linear embeddings `f : X → (U →ₗ[ℝ] V)`. | `Parametric.lean` (kept intact). |
| `Core/ZeroSumSupports.lean` | **`I3`:** General $k$-coordinate `ZeroSumSupports` on `Fin k → ℝ` using the local $[-1, 1]^k$ box-chord bound + $k$-branch averaging (`k(k-1)r^2` variance growth) $\implies H(0\mathbf{1}) = H(1\mathbf{1})$ with **no** global cap and **no** `0 ≤ P`. | Replaces **both** `Diagonal.lean` (158 L) and `ThreeSupports.lean` (146 L). |
| `Core/MultiSensors.lean` | **`I1` + `I2` + `I3`:** `finalCharge`, `BlockStep` (single-display comparison front-and-center), `Route` (blind earlier schedule, no `0 ≤ f`), `BlockReveals` on any spanning `A : Fin k → Submodule ℝ V`. Proves `step_uniqueness`, `step_common_fit`, `route_step`, `blockReveals_iff`, `common_block_fit`, and recovery of earlier schedule values at reached fits. Plus block-diagonal `independent` precision + `independent_cost` + `independent_reveals_iff` (for $k=2$ or $k=4$!). | Replaces `Conditional.lean` (162 L), `Witness.lean` (50 L), `ThreeSensors.lean` (183 L), `Reveal.lean` (116 L), and absorbs `Independent.lean` (84 L). |
| `Core/History.lean` | **`I5` + `I15`:** Generic `Admissible` / `total` / `admissible_iff` / `unique_rule` (`List.reverseRecOn` telescope induction), `total_append`, `total_perm`, `total_null`, plus generic **persistence-cost equality** (`minima_sum_eq_iff`: $\min(f_1 + f_2) = \min f_1 + \min f_2 \iff \text{minima } f_1 \cap \text{minima } f_2 \ne \varnothing$ on compact domains). | Replaces the 5 duplicated history inductions in `Series`, `Restricted`, `SharedReveal`, `ActionFit`, `Collision`. |
| `Core/Feasibility.lean` | **`I8`:** Generic `attainable`, `least_attainable`, `PreservesBudgets`, `budgets_iff`, `PreservesBudgets.attained`, `PreservesBudgets.minima_eq` over any trial charge family and any compact-fibre surjection `g : X → Y`. | Replaces verbatim copies in `Feasibility.lean` (96 L), `GeneralFeasibility.lean` (119 L), and `SharedTotal.lean` L52–105. |
| `Core/Profiling.lean` | Compact-space profiling (`profile`, `minima`, `profile_attained`, `profile_iff_budgets`, `minima_profile`, `profile_closedCosts`, `lump`/`commonForce` associativity & commutativity on `Arc`), `Supports` (`common_probe_increments`), `Future` (`probe_bound`, `future`, `level`), `ExactLimit` (`Sharpens`, `Sharpens.compose`). | Keeps `Composition.lean`, `CompositionLaws.lean`, `Supports.lean`, `Future.lean`, `ExactLimit.lean` cleanly grouped. |
| `Core/Winners.lean` | `Probe` (scalar reading probes on `Arc`), `SharesWinner`, `winner_determines_rise`, `profile_iff_winners`, **plus `I9`** (small homeomorphism/involution conjugation lemma for `SharesWinner` and `AgreeOnTotals`), **plus `I7`** (`id_winner_determines_rise` / `id_reusable_iff` specialization at `g = id`). | Keeps `Probe.lean` + `Winners.lean`, adds `I7` & `I9` helpers. |

### Part 2 · Newtonian Protocols *(every protocol follows the 4-beat spine `I12`: Row cost $\to$ History & arc $\to$ Reuse $\to$ Compression)*

| Protocol | Modules & what each proves |
| --- | --- |
| **1. One body** | - `Newton/Exact.lean`: exact trichotomy for $F = ma$ (`Exact.lean`, 56 L — unchanged).<br>- `Newton/OneBody/Model.lean`: `Mass`, `Design E` (`metric`, `allowed`, `graph`, `plane`, `floor`, `K`), isotropic `Instrument` as algebraic specialization (`\|F - ma\|^2 / (v_F + m^2 v_a)` from `Measured.lean`), `newtonRow` matrix covariance formula (from `Covariance.lean`), **Beat 1 (Row cost)** via `MultiSensors` ($k = 2$), **Beat 2 (History & arc)** via `History` + `GeneralArc` + `Transport` (units, frame, swap, covariance scaling) + `I15` 1-body persistence-cost equality + `(4,2)+(2,4)` witness.<br>- `Newton/OneBody/Reuse.lean`: **Beat 3 (Reuse & Limits)** — **`I7`** 1-body future-winner & budget equivalence via `Winners` at `g = id` + `Core/Feasibility`; **`I11`** necessary-and-sufficient exact-data limit $K_n(2m) \to \infty$ (with old `Identifying` & repetitions as corollaries).<br>- `Newton/OneBody/Gram.lean`: **Beat 4 (Compression)** — 2×2 scatter recovery from 3 slopes (`Gram.lean`, trimmed), **`I14`** 3-vs-2 theorem + constructive 2-continuation swapped recovery $(2r, r)$ / $(r, 2r)$ + orthogonal shift witness $(4,2)+(2,-4)$, and explicit count-loss / level-loss counterexamples. |
| **2. Two independent bodies** | - `Newton/TwoBody/Independent.lean`: **Beats 1–3** — block-diagonal split cost (`MultiSensors.independent`), `lump` ($x+y$) and `commonForce` ($(x^{-1}+y^{-1})^{-1}$) via `Core/Profiling` + `Core/Feasibility` + `Core/Winners` (`TwoBody.lean`), **`I11`** iff composite exact-data limit ($\min\{K_1(2m_1), K_2(2m_2)\} \to \infty$), and `Boundary.lean` (constrained quadratic-in-mass Gaussian example: 5 vs. $9/2$). |
| **3. Shared acceleration** | - `Newton/Shared/Model.lean`: `Weights`, `Obs E`, `graph E x y`, explicit 3-term formula (`Shared.lean`), **Beat 1 (Row cost)** via `MultiSensors` ($k = 3$, general correlated precision + isotropic specialization, replacing `SharedPrecision` + `SharedReveal`), **Beat 2 (History & SplitArc)** via `History` + `SharedArc` (retaining fraction $t$ at $M = \infty$, corner discontinuity $(0,1,0)$) + `SharedTotal` (profiling over split, common-split equality `lump_append_eq_iff`, pooling counterexample).<br>- `Newton/Shared/Reuse.lean`: **Beat 3 (Reuse & Shortcuts)** — `SharedWinners` (total-only reuse + finite budget equivalence), `SharedReuse` + `SharedRises` + `SharedTests` (full surface up to constant via extra shared trial + total winner), `SharedSum` (force-sum lower bound & $(0,1,-1)$ counterexample), `SharedExample` (separate 1-body curves miss relative force sign).<br>- `Newton/Shared/Gram.lean`: **Beat 4 (Compression)** — 3×3 scatter matrix 6-vs-5 recovery (`SharedGram` + `SharedShape`), recovering missing $\sum F_i \cdot G_i$ from one extra positive split. |
| **4. Newton III & Isolated Collision** | - `Newton/Action/Model.lean`: signed channel equivalence `channels : (F, a₁, a₂) ↦ (F, a₁, -a₂)`, **Beats 1–2** directly by `Core/Transport` + `MultiSensors` ($k = 3$) + `History` (`Action` + `ActionFit`), explicit signed 3-term formula.<br>- `Newton/Action/Reuse.lean`: **Beat 3** — `ActionWinners` shortened via `I9` (`μ = H⁻¹` conjugation of `SharedWinners`/`SharedTests`), `ActionPooling` (early-profiling & separate-curve counterexamples), `ActionDifference` (acceleration-difference lower bound & $(0,c,c)$ counterexample).<br>- `Newton/Action/Gram.lean`: **Beat 4** — raw-channel 6-vs-5 Gram entries with positive $+\sum a_{1i} \cdot a_{2i}$ cross term (`ActionGram`).<br>- `Newton/Collision.lean`: signed permutation `(a₁, a₂) ↦ (-a₂, a₁)`, **Beats 1–3** directly by `Core/Transport` from 1-body + `MultiSensors` ($k = 2$) + `History` + full-covariance matrix formula (via `Core/Covariance`), ratio-only identifiability (`Collision.lean`, streamlined). |

### Part 3 · Concrete Audit Layer (`Audit.lean` & `VDMass.lean`)

- **`Audit.lean` (`I13`):** Keep every physical contract stated directly in raw coordinates without hiding behind abstract wrappers. Update imports/symbol calls to the refactored modules, and **add concrete audit contracts for the new results**:
  1. 1-body finite-dimensional isotropic + full-covariance reveal contracts (matching existing `contract_iff`, `covariance_contract`, `history_contract`, now without unused `0 ≤ f, g`!),
  2. 1-body reuse contract (`I7`: `g = id` winner & budget equivalence) + 1-body persistence equality (`I15`) + constructive 2-continuation Gram recovery (`I14`),
  3. Exact-data iff limit contract (`I11`: $K_n(2m) \to \infty$ for 1-body and independent 2-body),
  4. All existing independent 2-body, shared-acceleration, Newton III, and isolated-collision contracts (including cross-terms, corner limits, force-sum / accel-difference counterexamples),
  5. `#print axioms` checks confirming only `propext`, `Classical.choice`, `Quot.sound`, verified by `Verify.ps1` and per-module `lake env leanchecker -v`.

---

## 2. Exhaustive 52-File Migration Map (`VDMass/` @ `1a98105`)

Every single file in the current repo is accounted for below so zero theorems are accidentally dropped during the refactor:

| # | Current file (lines) | Disposition in Path 2 | Target location / notes |
| --- | --- | --- | --- |
| 1 | `Exact.lean` (56) | **Keep** | `Newton/Exact.lean` (unchanged). |
| 2 | `Measured.lean` (98) | **Keep as corollary** | `Newton/OneBody/Model.lean` (isotropic algebraic specialization of `Precision` under `I6`). |
| 3 | `Diagonal.lean` (158) | **Replace** | Replaced by `Core/ZeroSumSupports.lean` (`I3`, arbitrary $k$, no `0 ≤ P`). |
| 4 | `Reveal.lean` (116) | **Retire** | Subsumed by `Core/MultiSensors.lean` ($k=2$) + isotropic specialization (`I1`, `I6`). |
| 5 | `Series.lean` (76) | **Retire** | `Mass` moves to `Newton/OneBody/Model.lean`; history induction subsumed by `Core/History.lean` (`I5`, `I6`). |
| 6 | `Precision.lean` (137) | **Keep** | `Core/Precision.lean`. |
| 7 | `PrecisionSlope.lean` (55) | **Keep** | `Core/PrecisionSlope.lean` (keep over E28's special-case `I16`). |
| 8 | `Conditional.lean` (162) | **Replace** | Subsumed by `Core/MultiSensors.lean` ($k=2$, dropping unused `0 ≤ f, g`; `I1`, `I2`, `I3`). |
| 9 | `Witness.lean` (50) | **Replace** | Subsumed by `Core/MultiSensors.lean` (`common_block_fit` + earlier-schedule recovery; `I1`). |
| 10 | `Covariance.lean` (126) | **Split cleanly** | Generic full-row-rank matrix formula $\to$ `Core/Covariance.lean`; `newtonRow` $\to$ `Newton/OneBody/Model.lean`. |
| 11 | `Restricted.lean` (128) | **Simplify** | `Design`, `graph`, `plane`, `floor`, `K_project`, `increment_iff` $\to$ `Newton/OneBody/Model.lean`; history induction $\to$ `Core/History.lean` (`I5`). |
| 12 | `Invariance.lean` (177) | **Retire** | Subsumed by `Core/Transport.lean` + 1-body corollaries (`I6`). |
| 13 | `Transport.lean` (195) | **Split cleanly** | Generic `Precision.transport` + `cost_transport` + `fit_transport` + `blockReveals_transport` $\to$ `Core/Transport.lean`; 1-body units/frame/swap $\to$ `Newton/OneBody/Model.lean`. |
| 14 | `Parametric.lean` (112) | **Keep** | `Core/Parametric.lean`. |
| 15 | `Arc.lean` (163) | **Retire / extract `coord`** | `coord` + `coord_continuous` move into `Core/Profiling.lean` (or `Arc` definitions); isotropic closed arc becomes specialization of `GeneralArc` (`I6`). |
| 16 | `GeneralArc.lean` (205) | **Keep** | `Newton/OneBody/Model.lean` (or `Newton/OneBody/Arc.lean`). |
| 17 | `Gram.lean` (338) | **Trim + extend** | `Newton/OneBody/Gram.lean`, adding `I14` (3-vs-2 theorem + constructive 2-continuation recovery). |
| 18 | `Independent.lean` (84) | **Merge** | `Core/MultiSensors.lean` (generic block-diagonal precision + `independent_reveals_iff`, supporting both $k=2$ and $k=4$ sensor-by-sensor!). |
| 19 | `Composition.lean` (197) | **Keep** | `Core/Profiling.lean`. |
| 20 | `CompositionLaws.lean` (117) | **Keep** | `Core/Profiling.lean` (or `Newton/TwoBody/Independent.lean` for `lump`/`commonForce` laws). |
| 21 | `Feasibility.lean` (96) | **Retire** | Subsumed by `Core/Feasibility.lean` (`I6`, `I8`). |
| 22 | `GeneralFeasibility.lean` (119) | **Factor & simplify** | Generic `attainable`/`PreservesBudgets` $\to$ `Core/Feasibility.lean`; 1-body & 2-body instantiations shrink to ~25 lines each (`I8`). |
| 23 | `Probe.lean` (61) | **Keep** | `Core/Winners.lean`. |
| 24 | `Supports.lean` (64) | **Keep** | `Core/Profiling.lean` / `Core/Winners.lean`. |
| 25 | `Future.lean` (88) | **Keep** | `Core/Profiling.lean` / `Core/Winners.lean`. |
| 26 | `Winners.lean` (161) | **Keep + extend** | `Core/Winners.lean`, adding `I7` (`g = id`) and `I9` (involution conjugation). |
| 27 | `TwoBody.lean` (64) | **Keep** | `Newton/TwoBody/Independent.lean`. |
| 28 | `ExactLimit.lean` (97) | **Keep** | `Core/Profiling.lean` (`Sharpens` + `Sharpens.compose`). |
| 29 | `ArcLimit.lean` (135) | **Upgrade (`I11`)** | Replace sufficient-only `Identifying` proof with E28 §3's iff $K_n(2m) \to \infty$ theorem (`Newton/OneBody/Reuse.lean` & `Newton/TwoBody/Independent.lean`), keeping `Identifying` as a 3-line corollary. |
| 30 | `Boundary.lean` (120) | **Keep** | `Newton/TwoBody/Independent.lean` (note quadratic-in-mass scope clearly in docstring per `I21`). |
| 31 | `ThreeSupports.lean` (146) | **Replace** | Replaced by `Core/ZeroSumSupports.lean` (`I3`, arbitrary $k$, no `0 ≤ P`). |
| 32 | `ThreeSensors.lean` (183) | **Generalize** | Replaced by `Core/MultiSensors.lean` (`I1`, `I2`, `I3`). |
| 33 | `Shared.lean` (179) | **Keep** | `Newton/Shared/Model.lean` (explicit isotropic 3-term formula). |
| 34 | `SharedPrecision.lean` (145) | **Simplify** | Instantiates `Core/MultiSensors` ($k = 3$) directly in `Newton/Shared/Model.lean`. |
| 35 | `SharedReveal.lean` (148) | **Simplify** | History induction moves to `Core/History.lean` (`I5`); single-row `LastSensors` shrinks to a ~30-line wrapper over `Core/MultiSensors` ($k=3$). |
| 36 | `SharedTotal.lean` (196) | **Simplify** | Feasibility moves to `Core/Feasibility.lean` (`I8`); keeps `lump`, `lump_append_eq_iff`, pooling counterexample. |
| 37 | `SharedArc.lean` (209) | **Keep + tidy `splitAt`** | `Newton/Shared/Model.lean` (consolidate `ℝ≥0×ℝ≥0 ↔ SplitArc` helper once per `I9`). |
| 38 | `SharedWinners.lean` (153) | **Keep + tidy** | `Newton/Shared/Reuse.lean` (reuses shared `splitAt` helper). |
| 39 | `SharedReuse.lean` (130) | **Keep** | `Newton/Shared/Reuse.lean` (already calls `probe_bound` — `I17`). |
| 40 | `SharedRises.lean` (99) | **Keep** | `Newton/Shared/Reuse.lean`. |
| 41 | `SharedTests.lean` (117) | **Keep** | `Newton/Shared/Reuse.lean`. |
| 42 | `SharedGram.lean` (274) | **Keep (aligned)** | `Newton/Shared/Gram.lean` (explicit 3×3 scatter; keep readable per `I10`). |
| 43 | `SharedShape.lean` (124) | **Keep (aligned)** | `Newton/Shared/Gram.lean` (5-vs-6 classification). |
| 44 | `SharedSum.lean` (165) | **Keep** | `Newton/Shared/Reuse.lean` (force-sum lower bound + `(0,1,-1)` witness). |
| 45 | `SharedExample.lean` (115) | **Keep** | `Newton/Shared/Reuse.lean` (separate curves miss relative force sign). |
| 46 | `Action.lean` (83) | **Keep** | `Newton/Action/Model.lean`. |
| 47 | `ActionFit.lean` (196) | **Simplify** | Uses `Core/Transport` + `Core/MultiSensors` ($k=3$) + `Core/History` (`I1`, `I5`). |
| 48 | `ActionWinners.lean` (227) | **Simplify (`I9`)** | Uses `Core/Winners` involution conjugation lemma to cut boilerplate against `SharedWinners`/`SharedTests`. |
| 49 | `ActionGram.lean` (175) | **Keep (aligned)** | `Newton/Action/Gram.lean` (explicit raw-channel 3×3 scatter with $+\sum a_{1i}\cdot a_{2i}$). |
| 50 | `ActionPooling.lean` (164) | **Keep** | `Newton/Action/Reuse.lean`. |
| 51 | `ActionDifference.lean` (187) | **Keep** | `Newton/Action/Reuse.lean`. |
| 52 | `Collision.lean` (206) | **Simplify** | Uses `Core/Transport` + `Core/MultiSensors` ($k=2$) + `Core/History` + `Core/Covariance` (`I1`, `I5`). |

**Expected net footprint:** ~52 modules / 7,376 lines collapses cleanly to **~25–28 modules / ~4,500–5,200 lines**, while **strictly strengthening** the theorem set (dropping `0 ≤ f` across all $k$, adding 1-body reuse `I7`, adding iff exact-data limits `I11`, adding constructive 1-body 3-vs-2 Gram recovery `I14`, and adding 1-body persistence-cost equality `I15`).

---

## 3. Explicit Scope Guardrails (what NOT to do in Stage A / Stage B)

1. **No non-Newtonian physics in Lean.** Do not add Hooke's law, Ohm's law, or general manifolds. Part 1 is general *solely* to the extent needed by the five Newtonian protocols.
2. **No heavy generic Gram / Vandermonde abstraction (`I10`).** Keep explicit 2×2 (1-body) and 3×3 (shared / Newton III) scatter recovery — readable algebra beats abstract linear-system machinery for auditing.
3. **No `I4` (`T109 §1` variable-precision reveal) in this pass.** Defer `I4` to a clean Phase 2 add-on module *after* Stage B builds and passes `leanchecker`.
4. **No `I16` special-case proposal-uniqueness duplicate in Lean.** Keep `PrecisionSlope.lean` (55 lines, works for arbitrary correlated precisions and any $k$); use E28's single-replacement trick in English prose only.
5. **No Layer 2 / probability / `ours37e` coverage work in Lean.** Keep the repo strictly Layer 1 (exact cost, pooling, profiling, reuse, compression, exact-data limits).
6. **Do not hide physical definitions inside `Audit.lean` (`I13`).** Every audit contract must remain directly inspectable in raw coordinates.

---

## 4. Concrete Execution Checklist for GPT/Codex

### Stage A · Mathematical Rewrite of Path 2 *(do this first, before editing Lean)*
Deliver a self-contained mathematical blueprint (e.g. in `explore/e28-path2-math.md` on `explore/e28-layer1-one-body`) containing:
1. **Part 1 (Core Declarative Constraint-Cost Engine):**
   - Full definitions and complete English proofs of `Precision`, `PrecisionSlope`, `Transport`, `Covariance` (full-row-rank residual), `ZeroSumSupports` on $\mathbb{R}^k$ (checking every detail of the local $[-1,1]^k$ box-chord bound and $k$-branch averaging from `02` `I3`), `MultiSensors` (`BlockStep` $\to$ `Route` $\to$ `BlockReveals` + `common_block_fit` + block-diagonal `independent`), `History` (generic telescope induction + compact persistence-cost equality), `Feasibility` (generic `attainable`/`PreservesBudgets`), and `Profiling`/`Winners` (including `g = id` and the involution conjugation lemma).
   - **Assumption audit table:** explicitly list every premise of Part 1 and confirm none is unused, hidden, or redundant.
2. **Part 2 (Newtonian Protocols on the 4-Beat Spine `I12`):**
   - State the exact Newton-specific inputs (`m > 0`, $S_i(\theta)$, $g$, positivity, transport maps) and trace all 4 beats (Row cost, History & arc, Reuse & iff exact limits, Compression) for: (a) 1-body, (b) 2 independent bodies, (c) shared acceleration, (d) Newton III opposite forces, (e) isolated collision.
   - Include the key concrete witnesses (`(4,2)+(2,4)` persistence cost 4; horizontal track + vertical error `5 → 4 → 0`; `(4,2)+(2,-4)` constant shift; `(0,1,-1)` force sum; `(0,c,c)` accel difference; `(0,1,0)` corner discontinuity `1/2` vs `4/5`; constrained Gaussian `5` vs `9/2`).
   - **3-bin provenance check:** verify every step is cleanly tagged as Bin 1 (Declarative), Bin 2 (Newton), or Bin 3 (Declared Input).

### Stage B · Lean Refactor & Verification *(after Stage A is verified)*
1. Implement the Stage A blueprint in `VD-mass-estimator-lean` (on a dedicated branch, e.g. `codex/path2-streamline`, keeping `1a98105` intact on `main` until reviewed).
2. Update `Audit.lean` to cover all existing physical contracts plus the new contracts (`I7`, `I11`, `I14`, `I15`), preserving unfolded raw-coordinate statements.
3. Run the full verification pipeline (`Verify.ps1`: `lake build` with `-DwarningAsError=true`, `lake env lean -DwarningAsError=true Audit.lean`, per-module `lake env leanchecker -v`, and `#print axioms` check showing only `propext`, `Classical.choice`, `Quot.sound`).
4. Produce a claim cross-reference table mapping all 45 original review claims (`Layer1Claims`, `TwoBodyClaims`, `CoupledBodyClaims`) plus the new claims to their exact new Lean module + theorem names and line numbers.
