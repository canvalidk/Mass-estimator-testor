# 02 · Complete Deduplicated Idea Inventory (`I1`–`I21`) & Triage Verdicts

This file gives the complete, deduplicated set of all 21 ideas assembled from:
1. Antigravity's structural audit of `VD-mass-estimator-lean` @ `1a98105` (all 52 files in `VDMass/` + `Audit.lean`),
2. Can's 4-row Layer 1 summary table (Row cost / History & arc / Reuse at `g = id` / Compression), and
3. Codex's E28 commits on `explore/e28-layer1-one-body` (`9767adc` and `703acc2`: `explore/e28-layer1-one-body.md`, `explore/e28-clarifications.md`, `SUMMARY.md`).

Every idea has a stable ID (`I1`–`I21`), its exact technical content, where Codex's E28 items merged into existing IDs, its triage verdict, and the rationale.

---

## Summary Triage Table

| Tier | IDs | Role in this plan |
| --- | --- | --- |
| **Tier 1 · Core Lean Path 2 Refactor (INCORPORATE)** | `I1`, `I2`, `I3`, `I5`, `I6`, `I7`, `I8`, `I12`, `I13` | Backbone of Stage A (math rewrite) and Stage B (Lean refactor). Eliminates duplication, removes unused/inconsistent assumptions, and unifies 1-body & 2-body. |
| **Tier 2 · High-Value Mathematical Upgrades in Lean (INCORPORATE)** | `I11`, `I14`, `I15` | Strictly stronger / more symmetric theorems from E28 with small proof footprints. Include in Stage A and Stage B. |
| **Tier 2B · Separate Phase-2 Add-On (DEFER)** | `I4` | High scientific value (`T109 §1` variable-precision reveal without common fit), but genuinely new theorem — do as a clean follow-up module *after* Stage B passes `leanchecker`. |
| **Tier 3 · Partial / Light Touch / Skip in Lean** | `I9` (light), `I10` (naming/alignment only), `I16` (prose only), `I17` (already shared in Lean) | Avoids over-abstraction or adding heavier Mathlib dependencies that hurt auditability. |
| **Tier 4 · English Narrative Retelling (STAGE C)** | `I18`, `I19`, `I20`, `I21` (+ `I12` spine) | Expository structure, worked witnesses, and assumption qualifiers for the prose rewrite after Lean compiles. *(Add 3–4 short `example` witnesses in Lean where helpful.)* |

---

## Detailed Specifications (`I1`–`I21`)

### Group A · Single-Trial Cost & Reveal Uniqueness

#### `I1` · Unified $k$-block reveal engine *(Tier 1 — INCORPORATE)*
- **Current duplication in `VD-mass-estimator-lean` @ `1a98105`:** Three separate reveal engines exist:
  1. 2-sensor isotropic: `VDMass/Diagonal.lean` (`OppositeSupports`, 158 lines) + `VDMass/Reveal.lean` (`TwoOrders`, 116 lines).
  2. 2-sensor general precision: `VDMass/Conditional.lean` (`Reveals` hardcoded to `E × E` with `forceAxis`, `accelAxis`, `lastF`, `lastA`, `firstF`, `firstA`, 162 lines) + `VDMass/Witness.lean` (`common_fit`, 50 lines).
  3. 3-sensor general precision: `VDMass/ThreeSupports.lean` (`ThreeSupports`, 146 lines) + `VDMass/ThreeSensors.lean` (`Route`, `ThreeReveals`, `common_three_fit`, 183 lines).
- **Target specification:** Generalize `ThreeSupports` + `ThreeSensors` from 3 blocks to **any finite family of $k$ spanning blocks** (`A : Fin k → Submodule ℝ V` with `⨆ i, A i = ⊤`, or equivalently `∀ d : V, ∃ c : Fin k → V, (∀ i, c i ∈ A i) ∧ ∑ i, c i = d`) on any finite-dimensional real vector space $V$ with positive-definite precision $M : \text{Precision } V$ and constraint subspace $S \le V$:
  - `finalCharge A r := M.sq r - M.cost A r` (already in `ThreeSensors.lean` L23).
  - `Route S A P U`: there exists a partial schedule $f : V \to S \to \mathbb{R}$ blind to $A$ ($\forall z, d \in A, h,\; f(z+d, h) = f(z, h)$) such that $U(z)$ attains $\min_{h \in S} [f(z, h) + M.\text{finalCharge}\;A\;(z - h)] = P(z)$. *(No `0 ≤ f` required once `I3` is applied!)*
  - `BlockReveals S A P`: $(\forall z \in S, P z = 0) \land \exists U : V \to S, \forall i : \text{Fin } k,\; M.\text{Route}\;S\;(A\,i)\;P\;U$.
  - **Main theorems:**
    1. `blockReveals_iff`: given `span`, `M.BlockReveals S A P ↔ P = M.cost S`.
    2. `common_block_fit`: any common optimizer $U$ satisfying all $k$ routes must satisfy $U = M.\text{fit}\;S$, and each earlier schedule's value at $(z, U(z))$ is recovered as $M.\text{cost}\;(A\,i)\;(z - U(z))$ (subsuming `Witness.lean` and `ThreeSensors.common_three_fit`).
- **Payoff:** Every physical protocol becomes a ~10-line instantiation:
  - 1-body general ($V = E^2$, $k = 2$),
  - 2 independent bodies ($V = (E \times D)^2$, $k = 2$ grouped by channel or even stronger $k = 4$ sensor-by-sensor!),
  - Shared acceleration ($V = E^3$, $k = 3$),
  - Newton III opposite forces ($V = E^3$, $k = 3$),
  - Isolated collision ($V = E^2$, $k = 2$).

#### `I2` · Factor reveal through the single-display comparison inequality (`route_step` / E28 §1) *(Tier 1 — INCORPORATE)*
- **Deduplication:** Merges Codex's E28 §1 and `e28-clarifications.md` §2 (*"bring `route_step` out into the open before doing the algebra"*).
- **Target specification:** Define the core comparison property directly on $(S, A, P, U)$:
  $$\text{BlockStep}(S, A, P, U) :\Longleftrightarrow \forall i : \text{Fin } k,\; \forall z \in V,\; \forall d \in A_i,\quad P(z + d) - P(z) \le \|z + d - U(z)\|_M^2 - \|z - U(z)\|_M^2.$$
  1. Prove the core uniqueness theorem (`step_uniqueness` + `step_common_fit`) **directly from** $(\forall z \in S, P z = 0) \land \text{BlockStep}(S, A, P, U)$ + `span`.
  2. Prove in ~5 lines (`route_step`, already in `ThreeSensors.lean` L62–68) that `M.Route S (A i) P U` implies the $i$-th inequality (because the blind earlier schedule $f(z, U(z))$ cancels on subtraction, and the marginal floor $M.\text{cost}\;(A_i)\;(z - U(z))$ cancels by `M.shift`).
  3. Deduce `blockReveals_iff` and `common_block_fit` as immediate corollaries.
- **Why it matters for auditing:** Makes it blindingly obvious what the opaque reveal schedules actually supply (zero smoothness, zero additivity, zero nonnegativity — purely the single-block comparison with a common proposal $U$), and makes the counterexample ($P \equiv 0$ when separate proposals are allowed) transparent right at the definition.

#### `I3` · Drop nonnegativity `0 ≤ f` for general $k$ via local $[-1, 1]^k$ box-chord bound *(Tier 1 — INCORPORATE)*
- **Assumption-hygiene bug fixed:** Currently `Conditional.lean` L63 assumes `0 ≤ f` and `0 ≤ g` and discards both as `_` on L98 (because `Diagonal.lean` uses a local 9-point box bound), whereas `ThreeSensors.lean` L28–114 actually uses `0 ≤ f` to force `0 ≤ P` and a global quadratic bound on `benefit`. Removing `0 ≤ f` for *all* $k$ makes the reveal assumption minimal and uniform across 1-body and 2-body.
- **Verified proof sketch for `ZeroSumSupports` on $\mathbb{R}^k$ (no global cap, no `0 ≤ P`):**
  Let $H : (\text{Fin } k \to \mathbb{R}) \to \mathbb{R}$ satisfy:
  $$\forall x : \text{Fin } k \to \mathbb{R},\;\exists a : \text{Fin } k \to \mathbb{R},\; \Big(\sum_{i} a_i = 0\Big) \land \forall i\,t,\; H(x) + t a_i \le H(x + t e_i).$$
  - **Trivial case $k = 0$ or $k = 1$:** For $k = 1$, $a_0 = 0$ immediately gives $H(x) \le H(x + t)$ for all $t$, so $H$ is constant. Assume $k \ge 2$.
  - **Step 1 (1D coordinate `chord`):** Same 8-line lemma as `Diagonal.lean` L29–41: if a 1D function has a supporting line everywhere and $f(-1), f(1) \le M$, then for $|s| \le 1$, $f(s) \le (1 - |s|)f(0) + |s| M$ (and in particular $f(0) \le M$, so $f(s) \le M$).
  - **Step 2 ($k$-dimensional local box bound by induction on coordinates):** Fix $b \in \mathbb{R}$ and write $g(s) := H(b\mathbf{1} + s)$. Let
    $$M := \max_{v \in \{-1, 0, 1\}^k} g(v)$$
    (well-defined since `Fin k → Fin 3` is finite; $g(0) \le M$ trivially).
    - First, by induction on the number of non-$\{-1,0,1\}$ coordinates (using 1D `chord`), **$\forall s \in [-1, 1]^k,\; g(s) \le M$**.
    - Second, by induction on $j \in \{0, \dots, k\}$, for every $s \in [-1, 1]^k$ supported on $\{i < j\}$ (i.e. $s_i = 0$ for $i \ge j$):
      $$g(s) \le g(0) + (M - g(0)) \sum_{i < j} |s_i|.$$
      *Inductive step at coordinate $j$:* Let $s'$ zero out coordinate $j$, and $s^{\pm}$ set coordinate $j$ to $\pm 1$. By 1D `chord` in coordinate $j$ and $g(s^\pm) \le M$:
      $$g(s) \le (1 - |s_j|) g(s') + |s_j| M \le (1 - |s_j|)\!\left(g(0) + (M - g(0))\sum_{i<j}|s_i|\right) + |s_j| M \le g(0) + (M - g(0))\sum_{i \le j}|s_i|.$$
    - Therefore, setting $C := M - g(0) \ge 0$, for every $\varepsilon > 0$ and $B := \frac{k C^2}{4\varepsilon} \ge 0$, applying $C|s_i| \le \frac{\varepsilon}{k} + B s_i^2$ coordinate-wise gives:
      $$\forall s \in [-1, 1]^k,\qquad H(b\mathbf{1} + s) \le H(b\mathbf{1}) + \varepsilon + B \sum_{i=1}^k s_i^2.$$
  - **Step 3 (averaging & propagation staying inside $[-1, 1]^k$):**
    - One step at $x$: summing the $k$ support inequalities at step $k r$ cancels $\sum_i a_i = 0$ and yields
      $$k \cdot H(x) \le \sum_{j=1}^k H(x + k r e_j).$$
    - Writing $x = a\mathbf{1} + s$ with $\sum_i s_i = 0$, the $j$-th branch moves $a \mapsto a + r$ and $s \mapsto s^{(j)}$ where $(s^{(j)})_j = s_j + (k-1)r$ and $(s^{(j)})_i = s_i - r$ ($i \ne j$). Then:
      1. $\sum_i (s^{(j)})_i = \sum_i s_i = 0$,
      2. $\max_i |(s^{(j)})_i| \le \max_i |s_i| + (k - 1)|r|$,
      3. $\frac{1}{k}\sum_{j=1}^k \|s^{(j)}\|_2^2 = \|s\|_2^2 + k(k-1)r^2$ (the cross term $\frac{2r}{k}\sum_j(k s_j - \sum_i s_i)$ vanishes since $\sum_i s_i = 0$, and $(k-1)^2 + (k-1) = k(k-1)$ — recovering `2 r^2` for $k=2$ and `6 r^2` for $k=3$!).
    - By induction on $n$, if $|b - a| \le \frac{1}{k - 1}$ and $r = (b - a)/n$, every terminal offset satisfies $\|s\|_\infty \le n(k-1)|r| = (k-1)|b - a| \le 1$, so the local box bound applies everywhere and gives:
      $$H(a\mathbf{1}) \le H(b\mathbf{1}) + \varepsilon + B \cdot k(k-1)\frac{(b - a)^2}{n}.$$
      Letting $n \to \infty$ and $\varepsilon \to 0^+$ yields $H(a\mathbf{1}) \le H(b\mathbf{1})$ whenever $|b - a| \le \frac{1}{k - 1}$.
  - **Step 4 (chaining across $[0, 1]$):** Chain $k$ sub-steps $0, \frac{1}{k}, \frac{2}{k}, \dots, 1$ (since $\frac{1}{k} \le \frac{1}{k-1}$) to get $H(0\mathbf{1}) \le H(1\mathbf{1})$, and reverse $1, 1-\frac{1}{k}, \dots, 0$ to get $H(1\mathbf{1}) \le H(0\mathbf{1})$. Hence **$H(0\mathbf{1}) = H(1\mathbf{1})$**.
- **Consequence:** `BlockReveals` needs **zero** nonnegativity hypothesis on the partial schedules $f_i$, uniformly for every $k \ge 1$.

#### `I4` · Formalize variable-precision reveal (`T109 §1`, dropping the common-fit axiom) *(Tier 2B — DEFER to Phase 2)*
- **Source:** Can's 4-row summary (`T109 §§1–2`) + `Layer1Overview.md` ("What still needs to be established") + `VD-mass-estimator-lean/README.md` ("Scope and provenance").
- **Substance:** On independent unrestricted channels, if both sensor precisions vary freely, the first schedule cannot see the unopened sensor's precision, and the cost of a fixed disagreement diverges as both noise scales shrink to zero, then $K_i(m)$ is forced *without* assuming a common fitted pair $u_*$ across reveal orders.
- **Triage rationale:** Scientifically very valuable because it weakens a physical premise of `I1`. However, it is a brand-new theorem (not currently in Lean) that applies specifically to independent unrestricted channels with varying precision, whereas the rest of Path 2 handles fixed-instrument correlated precisions and coupled protocols. Keep it **explicitly out of Stage A/B** and schedule it as a clean Phase 2 add-on module once Stage B builds cleanly.

---

### Group B · History, Closed Arc & Symmetries

#### `I5` · Generic history-pooling induction (`HistoryRule`) *(Tier 1 — INCORPORATE)*
- **Deduplication:** Merges Codex's `e28-clarifications.md` §3 (*"Explain the history proof once"*).
- **Current duplication:** Identical 15-line `List.reverseRecOn` inductions copy-pasted across `Series.lean`, `Restricted.lean`, `SharedReveal.lean`, `ActionFit.lean`, and `Collision.lean`.
- **Target specification:** For arbitrary types `Inst` (trial specification/instrument), `Obs` (trial observation), `Param` (persistent parameter $\theta$), a row cost `rowCost : Inst → Obs → Param → ℝ`, and a single-trial predicate `RowSpec : Inst → Param → (Obs → ℝ) → Prop`:
  - Define `Admissible C := (∀ θ, C [] θ = 0) ∧ ∀ xs I θ, RowSpec I θ (fun z => C (xs ++ [(I, z)]) θ - C xs θ)`.
  - Define `total xs θ := (xs.map fun r => rowCost r.1 r.2 θ).sum`.
  - **Theorem (`admissible_iff`):** If `∀ I θ P, RowSpec I θ P ↔ P = fun z => rowCost I z θ`, then `Admissible C ↔ C = total` (plus generic `total_append`, `total_perm`, and `total_null` whenever `rowCost I 0 θ = 0`).
- **Note on restricted directions (`Restricted.lean`):** `RowSpec` simply sets `fun P => I.metric.BlockReveals (I.graph θ) blocks (fun z => P z + I.floor z)`, which via `increment_iff` is equivalent to `P = I.K · θ`, so `Restricted.lean` plugs straight into the exact same generic lemma!

#### `I6` · Collapse parallel isotropic vs. general tracks (finite-dimensional scope) *(Tier 1 — INCORPORATE; signed off by Can)*
- **Deduplication:** Merges the transport side of `e28-clarifications.md` §5.
- **Current duplication:** `Reveal.lean`, `Series.lean`, `Invariance.lean`, `Arc.lean`, and `Feasibility.lean` maintain a full parallel 1-body isotropic pipeline alongside `Conditional.lean`, `Restricted.lean`, `Transport.lean`, `GeneralArc.lean`, and `GeneralFeasibility.lean`. The *only* mathematical extra of the old isotropic pipeline was infinite-dimensional Hilbert spaces (`[InnerProductSpace ℝ E]` without `[FiniteDimensional ℝ E]`).
- **Decision (approved by Can):** Scope the Lean proofs uniformly to `[FiniteDimensional ℝ E]` (covering physical $\mathbb{R}^3$ and every $\mathbb{R}^d$). Retire the duplicate isotropic reveal/history/invariance/arc/feasibility proof pipelines, and **retain** the explicit isotropic algebraic formulas (`Measured.lean`: $\|F - ma\|^2 / (v_F + m^2 v_a)$, `Shared.lean`: 3-term formula, `ActionFit.lean`: signed 3-term formula) as short algebraic specializations of `Precision` and `Transport`.

---

### Group C · Reuse, Profiling & Correction Budgets

#### `I7` · Instantiate `Winners.lean` at `g = id` for 1-body reuse *(Tier 1 — INCORPORATE)*
- **Source:** Can's 4-row summary (Row 3: `winner_determines_rise (g = id)` forces $K - \min K$ for future best fits and $K$ itself for exact correction budgets).
- **Current gap:** `VD-mass-estimator-lean` only applied `Winners.lean` to 2-body maps (`sumMass`, `reducedMass`, `Prod.fst`, `reducedAt`). 1-body never got the future-winner or correction-budget characterization!
- **Target specification:** Apply `Composition.winner_determines_rise` and `Composition.profile_iff_winners` to $X = \text{Arc}$, $g = \mathrm{id}$, $f = \text{curve } xs$ (where `profile id f = f` trivially):
  - `ClosedCosts P ∧ SharesWinner id (curve xs) P` $\implies$ `P - level P = curve xs - level (curve xs)`.
  - Fixing `level P = level (curve xs)` gives `P = curve xs`, which is equivalent (via `I8`) to preserving every 1-body correction budget.
- **Payoff:** Unifies 1-body and 2-body onto the exact same reuse theorem in ~15 lines of Lean.

#### `I8` · Generic feasibility / correction-budget lemma *(Tier 1 — INCORPORATE)*
- **Deduplication:** Merges the budget unification in `e28-clarifications.md` §8.
- **Current duplication:** `Feasibility.lean` (L44–96) and `GeneralFeasibility.lean` (L42–108) are virtually copy-pasted, and `SharedTotal.lean` (L52–105) repeats the exact same `attainable` / `least_attainable` / `PreservesBudgets` / `budgets_iff` argument a third time.
- **Target specification:** Factor one generic trial-sum feasibility module:
  - Given per-trial charge `charge : Row → Param → Choice → ℝ` (or indexed choice type `Choice : Row → Type*`) attaining least value `rowCost r θ`, define `attainable θ : List Row → Set ℝ` inductively by `[] => {0}` and `r :: rs => {c | ∃ u t, t ∈ attainable θ rs ∧ charge r θ u + t = c}`, and prove `least_attainable : IsLeast (attainable θ xs) (total xs θ)` **once**.
  - Define generic `PreservesBudgets` over any continuous surjection `g : X → Y` with compact fibres (`∀ y r, P y ≤ r ↔ ∃ x c, g x = y ∧ c ∈ attainable x xs ∧ c ≤ r`) and prove `budgets_iff : PreservesBudgets ↔ P = profile g (total xs)` + `PreservesBudgets.attained` **once**.
  - Instantiate cleanly for: (1) 1-body (`g = id`), (2) 2 independent bodies (`g = sumMass` / `reducedMass`, combining two independent attainable sets via product), (3) shared acceleration (`g = addMass`), and (4) Newton III (`g = addMass` on inverse masses).

#### `I9` · Lightweight reparametrization/involution bridge for `Winners` & `SplitArc` *(Tier 3 — LIGHT TOUCH)*
- **Current friction:** `ActionWinners.lean` (227 lines) repeats `Reusable`, `winner_determines_rise`, `reusable_iff`, `reusable_iff_budgets`, and `AgreeOnReduced` boilerplate from `SharedWinners.lean` mainly to conjugate by $\mu \mapsto \mu^{-1}$ on `Arc`, and `SharedTotal`/`SharedWinners`/`SharedReuse`/`SharedRises` repeatedly translate between `(x, y) : ℝ≥0 × ℝ≥0` and `(M, t) : SplitArc`.
- **Target specification:** Add one small `SharesWinner` reparametrization lemma (if `e : Arc ≃ₜ Arc` is a homeomorphism matching probes via an involution on scalar readings, e.g. channel swap $\leftrightarrow \mu \mapsto \mu^{-1}$, then `SharesWinner` and `AgreeOnTotals` transport cleanly across `e`), and put the `ℝ≥0 × ℝ≥0 ↔ SplitArc` bijection (`splitAt`) in one shared helper place. Do **not** over-abstract `SplitArc` itself.

---

### Group D · Compression, Exact Limits & Architecture

#### `I10` · Align Gram / scatter compression across 1-body and 2-body *(Tier 3 — ALIGN NAMING/STRUCTURE ONLY; DO NOT OVER-ABSTRACT)*
- **Current state:** `Gram.lean` (338 lines) + `SharedGram.lean` (274 lines) + `ActionGram.lean` (175 lines) = 787 lines.
- **Triage rationale:** Attempting to unify 2×2 (3-point) and 3×3 (6-point) polynomial recovery via generic Mathlib multivariate Vandermonde inversion would make the Lean code *heavier and harder to audit*, not cleaner. Keep explicit 2×2 and 3×3 scatter structures, trim internal repetition, keep the Layer-2 active count $n$ cleanly marked as separate from Layer-1 cost, and align their presentation symmetrically as **3 absolute / 2 rise** for 1-body (with `I14`) alongside **6 absolute / 5 rise** for coupled 2-body.

#### `I11` · Necessary-and-sufficient exact-data limit $K_n(2m) \to \infty$ (E28 §3) *(Tier 2 — INCORPORATE)*
- **Deduplication:** Merges Codex's E28 §3 and `e28-clarifications.md` §10 (Claim 14).
- **Current state:** `ExactLimit.lean` (97 lines) + `ArcLimit.lean` (135 lines) prove only a *sufficient* condition (`Identifying`: retaining one fixed nonzero acceleration with $\sigma_F, \sigma_a \to 0$).
- **Target specification (strictly stronger & shorter):**
  - Keep `Composition.Sharpens` and `Sharpens.compose` from `ExactLimit.lean` (~60 lines — clean and already general!).
  - For exact isotropic 1-body histories ($F_i = m a_i$ for all trials in history $n$, varying pushes/counts/variances), prove the elementary 4-line bound:
    $$|t - 1| \ge \delta \quad (0 < \delta < 1) \quad\Longrightarrow\quad K_n(tm) \ge \delta^2 K_n(2m)$$
    (using $v_F + t^2 m^2 v_a \le v_F + 4 m^2 v_a$ for $0 \le t \le 2$, and $1 \le t - 1$, $t \le 2(t - 1)$ for $t \ge 2$, plus limit at $t = \infty$).
  - Deduce the **necessary and sufficient** theorem: `Sharpens l (fun n => curve (xs n)) (ENNReal.ofReal m) ↔ Tendsto (fun n => curve (xs n) (ENNReal.ofReal (2 * m))) l atTop`.
  - Deduce the old `Identifying` condition (fixed $a$, variances $\to 0$) AND exact repetitions at fixed precision as immediate 3-line corollaries.
  - For two independent bodies under lumping ($x + y$) or common force ($(x^{-1}+y^{-1})^{-1}$): prove the **iff** theorem that the composite sharpens around $g(m_1, m_2)$ **if and only if** both $K_{1,n}(2m_1) \to \infty$ and $K_{2,n}(2m_2) \to \infty$.

#### `I12` · Uniform 4-beat organization across every protocol *(Tier 1 — INCORPORATE for both Lean layout & Stage C narrative)*
- **Source:** Can's 4-row summary table.
- **Structure:** Organize **every** Newtonian protocol (1-body, 2-body independent, shared acceleration, Newton III, isolated collision) around the same four beats:
  1. **Row cost** (exact identifiability + $k$-block reveal $\to$ precision cost & unique fit $u_*$),
  2. **History & arc** (incremental pooling $\to$ sum, $0/0$ neutrality, persistence-cost equality, invertible transport symmetries, closed arc / endpoints),
  3. **Reuse** (future-winner characterization of rise, minimum level fixing absolute cost, exact equivalence to correction budgets, exact-data limits),
  4. **Compression** (fixed-instrument Gram recovery for absolute cost vs. future winners, what shortcuts lose, and explicit separation of the Layer-2 active count $n$).

#### `I13` · Concrete, unfolded physical contracts in `Audit.lean` *(Tier 1 — INCORPORATE as non-negotiable guardrail)*
- **Requirement:** Refactoring internal modules must **never** hide the physical hypotheses or target formulas behind abstract typeclasses in `Audit.lean`. Every contract in `Audit.lean` must remain readable straight off the page in raw coordinates (explicit norms/covariances/infima/matrices), verified by `lake env lean -DwarningAsError=true Audit.lean` and per-module `lake env leanchecker -v`, with `#print axioms` permitting only `propext`, `Classical.choice`, and `Quot.sound`.

---

### Group E · Additional Math / Lean Ideas from E28 (`I14`–`I17`)

#### `I14` · Constructive 1-body 2-continuation winner recovery & 3-vs-2 Gram theorem (E28 §2) *(Tier 2 — INCORPORATE)*
- **Substance:** For isotropic 1-body histories at a common known noise ratio $\rho = \sigma_F / \sigma_a$ (working in noise units $t = m/\rho$, with $A = \sum \|f_i\|^2$, $B = \sum \|\alpha_i\|^2$, $C = \sum \langle f_i, \alpha_i \rangle$, $D = A - B$):
  1. $K(t) = \frac{A - 2Ct + Bt^2}{1 + t^2} = B + \frac{D - 2Ct}{1 + t^2}$: 3 numbers $(A, B, C)$ fix absolute costs, while 2 numbers $(D, C)$ fix costs up to a constant (hence all future winners).
  2. Orthogonal-pair constant-shift witness: $(4, 2)$ + $(2, -4)$ (or $(1, 0)$ + $(0, 1)$) shifts every mass's cost by a positive constant without altering any future winner.
  3. **Constructive converse:** Appending $(2r, r)$ and $(r, 2r)$ separately with $r$ large enough that $E := C + 2r^2 > 0$ yields unique interior winners $t_+, t_-$ satisfying $w_\pm := t_\pm - t_\pm^{-1}$ and
     $$E = \frac{6r^2}{w_+ - w_-},\qquad C = E - 2r^2,\qquad D = \frac{E}{2}(w_+ + w_-),$$
     with the strict optimality identity $U(s) - U(t) = \frac{E}{t}\frac{(s-t)^2}{1+s^2}$.
  4. Therefore two common-ratio histories share a winner after every single extra reading iff they share $(D, C)$ — giving the exact 1-body counterpart to 2-body's 6-vs-5 Gram characterization (`SharedTests.lean`). *(Explicitly distinct from `I7`, which characterizes arbitrary closed-sublevel summaries $P$ rather than fixed-ratio histories.)*

#### `I15` · 1-body persistence-cost equality theorem (Clarifications §3) *(Tier 2 — INCORPORATE)*
- **Substance:** Prove for 1-body (and in fact generically on any compact parameter space!) that for two histories $xs, ys$ with continuous cost curves $K_1, K_2$:
  $$\min_m \big(K_1(m) + K_2(m)\big) = \min_m K_1(m) + \min_m K_2(m) \;\Longleftrightarrow\; \text{minima}(K_1) \cap \text{minima}(K_2) \ne \varnothing.$$
  Include the worked example $(4, 2)$ and $(2, 4)$ at unit variances: individual minima are $0$ (at $2$ and $1/2\text{ kg}$), while the persistent joint minimum is **4 at $1\text{ kg}$**.
- **Payoff:** ~15 lines in Lean, and puts 1-body persistence directly alongside `SharedTotal.lump_append_eq_iff` (the exact same equality condition for two carts sharing a split!).

#### `I16` · Single-replacement proof of proposal uniqueness $u = b$ (E28 §1) *(Tier 3 — SKIP IN LEAN; KEEP FOR PROSE)*
- **Substance:** In E28 §1, for isotropic 1-body, holding $F$ fixed and replacing $a$ by $a' = u + \frac{m v_a}{v_F}(mu - F)$ forces $u = b$ in 3 lines.
- **Triage rationale:** `PrecisionSlope.lean` is already only 55 lines and proves `eq_fit_direction` for **arbitrary** finite-dimensional correlated precisions and **arbitrary** $k$ spanning blocks (including restricted directions and 3-sensor coupled trials). Keeping `PrecisionSlope.lean` in Lean is cleaner and avoids a special-case duplicate; use E28's single-replacement trick in English exposition where it shines.

#### `I17` · Shared `probe_bound` strengthening mechanism across `Winners` and `SharedReuse` *(Tier 3 — ALREADY SHARED IN LEAN; HIGHLIGHT IN PROSE)*
- **Check:** `VDMass/SharedReuse.lean` L68 *already* imports and calls `Composition.probe_bound` from `Future.lean`. No further Lean abstraction is needed here; simply surface the conceptual unity explicitly in Stage A's mathematical narrative and Stage C's prose (scaling a target-compatible reading isolates the target's cost in both 1D total reuse and 2D joint-surface reuse).

---

### Group F · Expository & Conceptual Framing Improvements (`I18`–`I21`) *(Tier 4 — STAGE C PROSE + OPTIONAL LEAN EXAMPLES)*

Do **not** invent extra Lean abstractions for `I18`–`I21`, but keep them front-and-center in the Stage A mathematical document and Stage C English retelling (and verify the key concrete numerical examples as short `example` declarations in Lean/Audit):

- **`I18` · Invertible linear transport vs. lossy projections (Clarifications §5):** Present all lossless transformations (units, frames, channel swap, collision $(-a_2, a_1)$, Newton III $(F, a_1, -a_2)$) directly alongside lossy shortcuts (force sum $(0, 1, -1) \mapsto (0, 0)$ in `SharedSum`, acceleration difference $(0, c, c) \mapsto (0, 0)$ in `ActionDifference`) to make invertibility the clear bright line.
- **`I19` · Distinguish the three cost levels / two subtractions explicitly (Clarifications §4):** Contrast raw full correction vs. direction-projected absolute mass cost $K$ (subtracting `floor`) vs. rise $D = K - \min K$ on the concrete horizontal-track + vertical-force-error example (costs $5 \to 4 \to 0$) so readers never confuse direction convention with erasing inter-trial disagreement.
- **`I20` · Unified endpoint analysis ("does the limit still fix the compatible subspace?") (Clarifications §6):** Contrast 1-body endpoints ($0$ fits $a$, $\infty$ fits $F$, uniquely determined) against coupled 2-body corners ($M \to \infty$ in shared acceleration, $\mu \to 0$ in Newton III, where mass fraction $t$ still changes the cost — e.g. $(0, 1, 0)$ giving $1/2$ vs. $4/5$ — forcing `SplitArc` to keep $t$ until final minimization).
- **`I21` · Upfront structural & assumption hygiene across walkthroughs (Clarifications §§0–2, 8, 10):**
  1. Before every minimization, state *"what may change, what must agree, and what future question remains,"* and state what the apparatus can identify before fitting (mass vs. collision ratio);
  2. Tie single-display variation in `route_step` to the VD joint-measurement counterfactual, separate *"finding the cheapest correction at fixed $\theta$"* from *"proving the rule must charge it,"* and keep both non-common-fit counterexamples ($P \equiv 0$ with separate proposals; weight $1/3$ with matching costs but differing fits) right next to the assumption;
  3. Contrast independent block-diagonal addition against shared-sensor coupling (avoiding double-charging one display);
  4. State Claims 13 & 15's qualifiers accurately (minimizer product factorization holds *only* for independent bodies; `Boundary.lean`'s 5 vs. $9/2$ example uses quadratic-in-mass costs, not raw Gaussian sensor curves).
