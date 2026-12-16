# The Story: Why the Type-Correct Object Flowing Through Newton Is an Evidence Function

**Working master narrative for final packaging · 16 December 2026**

---

## The thesis in one paragraph

When you take seriously the foundational question *"what is inertial mass, defined strictly from noisy empirical measurements without invoking an unobservable exact real number behind the data?"*, the equations that survive look familiar at first glance — profile likelihood, total least squares, set-membership intersection, and exact Fieller–Creasy intervals. **The destination formulas are conventional; the theorem and the ontological conclusion are not.** Experimentalists occasionally pass around profile likelihood curves as an engineering workaround, and graphical-model theorists study min-plus algebra as an algorithm, but physics has never treated an unnormalized evidence function $K(\theta)$ as the **type-correct object** flowing through Newton's laws — and statistics has never proved from declarative composition requirements why **profiling, additive pooling, and infimal convolution** are uniquely forced over every rival statistical recipe (Bayesian marginalization, point summaries, error bars, or interval propagation). Even more sharply: the need for an irreducible state function — and non-separable joint surfaces $S(x,y)$ for coupled bodies — appears **inside classical mechanics without assuming Gaussian errors**. Gaussianity is not a hidden consequence of logic or Newton; it is a declared instrument property whose real gift is **finite-dimensional lossless compression** (letting the state function temporarily hide behind 3 or 6 Gram numbers) and **exact finite-sample conditional coverage** at the reporting layer.

---

## 1. Why landing on familiar formulas is a strength — and where the real surprise lives

A fair first reaction on seeing the finished Layer 1 and Layer 2 equations is: *"Wait — didn't we end up somewhere conventional?"*

Look honestly at each individual mathematical piece:

- **1-body Gaussian cost curve:** $K(m) = \sum_i \frac{\lVert F_i - m a_i\rVert^2}{v_{F,i} + m^2 v_{a,i}}$ is Deming / York regression / Total Least Squares / Gaussian errors-in-variables profile likelihood (Adcock 1878, York 1966).
- **General non-Gaussian cost curve:** $K_i(\theta) = \inf_{h \in S_i(\theta)} \ell_i(z_i - h)$ is general profile likelihood (and for bounded digital meters, classical set-membership / interval intersection).
- **Layer 2 exact finite-sample intervals:** exact test inversion that must occasionally return $(0, \infty)$ at weak signal is the Fieller–Creasy / Gleser–Hwang (1987) theorem.

Notice two things about this:

1. **Agreeing with working experimental practice is not a defect — it is a requirement.** Under [`TASK.md` §5](../TASK.md#5-the-guards), a foundational definition that disagreed with what works on real calibrated instruments would be *refuted*. Early in the project there was an open question about whether declarative mechanics would force some exotic new formula — or even force Gaussianity and a single point estimate from pure logic. The proofs answered that honestly: **no.** The sensor's error law $\ell_i$, the coupling structure, and the reporting level $\alpha$ genuinely belong to the situation, not to Newton (`TASK.md` §3, Outcome 2).
2. **What is *not* conventional is the forcing proof and the resulting data type of mechanics.** Knowing a formula exists on a statistical menu is completely different from proving that **every other item on the menu breaks declarative composition**, and realizing what that forces the *type* of a physical quantity to be.

---

## 2. The three-world blind spot: why nobody told this story before

If the pieces were lying around in plain sight, why wasn't this already the standard story? Because **three different communities each held one piece of the puzzle and never stood at the intersection:**

| Community | What they already had | What they missed (and why) |
| --- | --- | --- |
| **Physics foundations & operationalism** *(Mach, Bridgman, Suppes / Krantz–Luce–Tversky, GUM metrology)* | The foundational question: *define mass operationally from observables, so Newton's laws are empirically grounded.* | Assumed the type flowing through Newton's laws must be a **real number** $m \in \mathbb{R}_{>0}$ (or in metrology, $m \pm \sigma_m$). The instant you add finite noise, $F/a$ blows up at $(0,0)$, 3D vectors fail to align, and different apparatus setups look like incompatible operational definitions. Operationalism stalled; mainstream physics went back to Platonic real numbers and outsourced noise to statistics as an afterthought. |
| **Experimental practice** *(e.g. LHC ATLAS/CMS combinations, PDG global fits)* | Actually passes around profile likelihood scans $-2\Delta\ln L(\theta)$ — literally $K(\theta)$ — and sums them across experiments, because passing $m \pm \sigma$ breaks combination. | Treats $K(\theta)$ purely as a **pragmatic data-analysis workaround** for approximating a hidden Platonic real number $m$, not as the type-correct foundational object of a physical quantity — and gives no uniqueness theorem explaining why profiling + addition is forced over Bayesian marginalization or alternative summaries. |
| **Statistics, AI & formal logic** *(Likelihoodism: Birnbaum, Edwards, Royall; min-sum factor graphs / SLAM; Spohn ranking functions / possibility theory)* | Likelihoodism argued that the unnormalized likelihood curve $L(\theta)$ is the complete carrier of evidence. Factor graphs and ranking theory literally use min-plus (tropical) algebra: add independent costs, eliminate variables by $\min$. | Pure likelihoodism famously **could not derive how to eliminate nuisance parameters** (the unknown per-trial pushes $u_i$). In fact, in Neyman–Scott incidental-parameter problems like $F_i = m a_i$, textbook statistics routinely warns *against* profile likelihood and recommends marginalizing! Meanwhile, factor graphs and possibility theory *choose* min-plus algebra as an algorithm or epistemic convention rather than proving that declarative physical composition forces it. |

The project walked the hard way (`ours1` through `ours37e`, and 1-body through coupled 2-body) to stand directly at the intersection of all three worlds — and proved the bridge connecting them.

---

## 3. The core discovery: why the type flowing through Newton must be $K(\theta)$

Start with Newton's second law $F = ma$ under two commitments:

- **F1 (Empirical definition):** What mass *is* equals what can be determined from measurements — there is no hidden, unobservable "super-mass" behind the apparatus.
- **F2 (Lossless composition and reuse):** Different experiments on the same body (more pulls, combining two bodies at shared acceleration, Newton III opposite forces, isolated collisions) must combine losslessly, without depending on reading order, batching, or future experimental regimes.

Step by step, every smaller data type breaks:

1. **Why a bare real number $m \in \mathbb{R}_{>0}$ breaks immediately:**  
   With any noisy 3D sensor, measured $F$ and $a$ are almost never collinear ($d - 1$ overdetermination), predicting one channel from the other yields contradictory answers under noisy feedback (the predictive reconciliation dilemma), and a zero reading $(0, 0)$ forces $0/0$ with no way to return `undefined` without breaking total laws.
2. **Why a point estimate $\hat{m}$ or a confidence interval $[m_{\min}, m_{\max}]$ breaks on composition:**  
   Neither a point estimate nor an interval can be combined losslessly across batches (`L25`) or composed under lumping $m_1 + m_2$ (`L5`) and reduced mass $(m_1^{-1} + m_2^{-1})^{-1}$ (`L14`). Two histories with the exact same point estimate or the exact same 95% interval can yield completely different winners when one more reading arrives.
3. **Why Bayesian marginalization over pushes breaks regime-independence:**  
   Integrating out the unknown per-trial push $u_i$ requires declaring a prior distribution $p(u_i)$ over how hard the experimenter pushes. Any declared push distribution borrows information across unrelated experimental regimes (`L19`: *"F = 1, then F = 5,000,000, then F = 0.00001"*) or collapses quiet series (`L10`). Every attempted statistical fix (`ours21`–`ours33`: learned push scales, Birge $\eta$ tempering, misfit weights $g(Q_i)$) violated either regime-independence, null-reading neutrality (`L20`), associative pooling (`L25`), or finite-sample push-free coverage (`T89`).
4. **Why coupled multi-body experiments kill even separate per-body curves:**  
   When two bodies share an acceleration $(a_i, F_i, G_i)$ or exert Newton III opposite forces $(F_i, a_{1i}, a_{2i})$, the cross-terms ($\sum F_i \cdot G_i$, $+\sum a_{1i} \cdot a_{2i}$) couple the two masses into a **non-separable joint surface** $S(m_1, m_2)$ that cannot be factored into $K_1(m_1) + K_2(m_2)$. And in an isolated collision with no force meter, only the **ratio** $r = m_1/m_2$ is identifiable at all.

### What uniquely survives: the two-layer architecture

The proofs force a clean split (`R-2026-11-30-1`):

- **Layer 1 (Lossless internal state flowing through the theory):**  
  An unnormalized nonnegative cost function $K(\theta) \in [0, \infty]$ (equivalently a multiplicative evidence function $L(\theta) = e^{-K(\theta)/2} \in [0, 1]$) over the persistent parameter space $\theta$ of the apparatus, governed by **three universal rules**:
  1. **Single trial (profile out per-trial free motions):**
     $$K_i(\theta) = \inf_{h \in S_i(\theta)} \ell_i(z_i - h)$$
  2. **Independent history (pool additively at fixed persistent $\theta$):**
     $$S_{\text{hist}}(\theta) = \sum_{i=1}^N K_i(\theta)$$
  3. **Derived query (infimal convolution — *only* when all future trials probe $M = g(\theta)$ alone):**
     $$Q(M) = \inf_{g(\theta) = M} S_{\text{hist}}(\theta)$$

  What forces these three rules — rather than assuming them as a statistical recipe — are elementary declarative requirements: zero cost on compatible data, incremental history extension from zero (`Core/History`), exact correction-budget equivalence (`Core/Feasibility`), and lossless preservation of future winners under arbitrary future probes (`Core/Winners`, `winner_determines_rise`).

- **Layer 2 (Lossy human-facing readout on top):**  
  When a human wants a quote (a 95% confidence set or point readout), Layer 2 reads it off Layer 1's state at a declared confidence level $\alpha$. Layer 2 is explicitly *terminal*: you never feed a Layer-2 interval back into Newton's laws as if it were lossless state.

---

## 4. Honest accounting: the three bins of what forces what

A central goal of the final packaging is **zero hidden assumptions and zero overclaiming**. Every premise in the finished architecture belongs cleanly to one of three bins (mirroring the Lean import graph of Path 2 in [`explore/e29-path2-math.md`](../explore/e29-path2-math.md)):

| Bin | Contents | What it forces |
| --- | --- | --- |
| **Bin 1 · Declarative Measurement Calculus** *(zero Newton)* | Zero cost on compatible tuples; empty history $= 0$ + incremental extension; exact correction-budget preservation; lossless future-winner reuse on compact parameter spaces. | Uniquely forces **profiling** ($\inf_{h \in S}$), **additive order-free pooling** ($\sum_i$) with null neutrality (`0/0` $\mapsto 0$), and **infimal convolution** ($\inf_{g(\theta)=M}$) up to a single additive constant fixed by the joint minimum. |
| **Bin 2 · Newtonian Mechanics** *(100% physics)* | Failure of sharp $F = ma$ under noise; **positivity** $m > 0$ (compactified positive arc $[0, \infty]$); persistence of $\theta$; the five linear constraint subspaces $S_i(\theta)$ (1-body, 2 independent bodies, shared acceleration, Newton III opposite forces, isolated collision); physical composition maps $g(x,y) = x + y$ and $(x^{-1}+y^{-1})^{-1}$; channel-swap duality; coupled cross-terms; ratio-only collision identifiability. | Forces **why the problem exists** and **every physical slot** of the equation. Bin 1 does not know $m > 0$, does not know which composition maps $g$ are physical, and does not know which sensors couple or invert. |
| **Bin 3 · Declared Experiment Inputs** *(Stage 0, caller-supplied)* | Raw readings $z_i$; apparatus coupling protocol and allowed signal subspace $W_i$; the sensor's actual **error cost** $\ell_i(e)$ (e.g. Gaussian covariance $\Sigma_i$, hard digital rounding box, Laplace scale, or heavy-tailed Cauchy); and at Layer 2, the reporting level $\alpha$. | Supplied explicitly at the boundary (`TASK.md` §3, Outcome 2) and carried honestly with the result. We never claim Newton forced Gaussianity or $\alpha = 0.05$. |

---

## 5. Dropping the Gaussian assumption — and what Gaussianity actually buys

A major clarifying milestone of E29 (detailed in [`explore/e29-antigravity/04_nongaussian_layer1_overview.md`](../explore/e29-antigravity/04_nongaussian_layer1_overview.md)) was proving that **Gaussianity is NOT required for the Layer-1 state-function architecture**:

- Plugging a **hard-box digital meter** into the exact same 3-line Layer-1 rule yields exact feasible-set intersection ($0$ inside, $+\infty$ outside).
- Plugging a **Cauchy (heavy-tailed) sensor** yields outlier-immune evidence curves (staying locked near $m = 2$ where Gaussian $K_2$ gets hijacked to $m^* \approx 358$ by a single glitch).
- Plugging a **Laplace ($L^1$) sensor** yields $K_i(m) = \lVert F_i - m a_i\rVert / \max(\sigma_F, m\sigma_a)$, even though the optimal push $u_*$ is non-unique.

All of `Core/History`, `Core/Feasibility`, `Core/Profiling`, `Core/Winners`, null neutrality, and all five Newtonian constraint graphs work **without Gaussianity**.

What E29's five squared-error investigations ([`e29-path2-math.md`](../explore/e29-path2-math.md) §§1–3, [`e29-measurement.md`](../explore/e29-measurement.md), [`e29-finite-progress.md`](../explore/e29-finite-progress.md), [`e29-update/README.md`](../explore/e29-update/README.md), [`e29-gaussian/README.md`](../explore/e29-gaussian/README.md)) actually established is the **exact operational meaning and payoff of declaring a Gaussian instrument** (Bin 3, `L13` / `T23`):

1. **Finite-dimensional lossless Gram compression (Pitman–Koopman–Darmois):** On a fixed isotropic Gaussian instrument, the entire history $K(m)$ collapses losslessly to **3 Gram numbers** for 1 body and **6 numbers** for coupled 2-body, for any $N$. For non-Gaussian sensors (Cauchy, Laplace, higher-dimensional boxes), **no fixed finite tuple suffices** — you genuinely have to carry the uncut function $K(\theta)$. In hindsight, Gaussianity was the only reason the true functional data type could temporarily stay disguised as a few summary numbers.
2. **Unique closed-form fitted push $u_*$** and single-trial reveal / sufficient-statistic / batch-collapse equivalences.
3. **Pythagorean subspace floor projection** ($S \le W$ orthogonal decoupling).
4. **Exact finite-sample push-free Layer-2 conditional coverage** (`ours37e` / `T89`, relying on Gaussian $U \perp V$ independence / Kac–Bernstein; non-Gaussian continuous sensors couple residual and push, while hard-box sensors trivially give 100% coverage by set intersection).

---

## 6. Looking ahead: Jump 1 vs. Jump 2, and where VD goes next

Once the classical mass story is cleanly closed, it opens a surprisingly crisp view of what comes next — provided we keep strict conceptual discipline:

- **Jump 1 (already proved here, inside classical Gaussian-free mechanics):**  
  Going from Platonic real numbers to an empirical declarative theory *already* forces:
  - an irreducible **state function** $L(\theta) = e^{-K(\theta)/2}$ (or cost $K(\theta)$) as the lossless carrier,
  - **non-separable joint states** $S(x,y)$ for coupled bodies,
  - sequential updates by pointwise filtering $L_{\text{after}}(\theta) = L_i(\theta)\, L_{\text{before}}(\theta)$, and
  - a **lossy readout layer** sitting on top of the lossless state.
- **Jump 2 (strictly quantum — NOT derived by classical Layer 1):**  
  Complex-valued amplitudes $\psi \in \mathbb{C}$, non-commuting measurement operators, destructive interference ($\sum \psi_h$ instead of $\sup \tilde{p}_h$), the structural Born-rule norm $|\psi|^2$ (distinct from a Gaussian noise exponent), and Bell nonlocality.

Separating Jump 1 from Jump 2 honestly turns a vague intuition (*"why does QM use a wave function?"*) into three concrete, well-posed next research programs once the mass papers are finished:

1. **Time-coupled trajectories:** Replace independent per-trial pushes $u_i$ with readings along one continuous trajectory $x(t)$ coupled by dynamics — the exact same Layer-1 min-plus rule $\inf_{\text{path}} \sum_i \ell_i(z_i - h_i)$ becomes dynamic programming / a classical tropical **action principle**.
2. **Declarative law rejection / model revision:** Drop `L1`'s "no rejection gate" and ask what declarative rule governs when an accumulating irreducible floor $K_{\min} = \min_\theta K(\theta)$ forces revising a law or introducing a new force.
3. **What forces Jump 2?** Knowing precisely how much of the state-function machinery is already classical (Jump 1), ask what minimal operational failure of commutativity or positivity forces complex amplitudes and interference.

---

## 7. Working packaging plan: splitting into focused papers

Trying to cram foundations of physics, Lean 4 formal verification, Gaussian uniqueness characterizations, non-Gaussian sensors, and Layer-2 finite-sample statistics into one giant paper would dilute every audience. The story splits naturally into **three crisp, modular papers** (draft map to refine together):

### Paper 1 · Foundations of Physics / Operational Mechanics *(Flagship paper)*
**Working title:** *Why Inertial Mass Cannot Be a Number: Evidence Functions as the Type-Correct Object of Empirical Newtonian Mechanics*  
**Audience:** Physicists, philosophers of science, foundations of measurement, VD readers.  
**Core arc:**
- Opens with Newton's concrete problem (`F = ma` under noisy 3D readings; Mach and Bridgman's impasse).
- Walks through the elimination of bare numbers, point estimates, intervals, and Bayesian push-marginalization.
- Presents the unified Layer-1 evidence-function calculus across all 5 Newtonian protocols (1-body, 2 independent bodies, shared acceleration, Newton III opposite forces, isolated collision) — **first in its Gaussian-free form**, then showing what declaring a Gaussian instrument adds (Gram compression, closed-form $u_*$).
- Gives the honest 3-bin attribution table (Declarative / Newton / Declared Input), points to the Lean 4 machine-checked proofs, and briefly frames Jump 1 vs. Jump 2 in the closing discussion.

### Paper 2 · Mathematics & Formal Verification *(Technical / Lean 4 companion)*
**Working title:** *Declarative Forcing of Profile Likelihood and Infimal Convolution in Linear Constraint Systems (Formalized in Lean 4)*  
**Audience:** Mathematical statisticians, formal-methods researchers, measurement theorists.  
**Core arc:**
- The clean Path 2 mathematical architecture from [`explore/e29-path2-math.md`](../explore/e29-path2-math.md): Part I (Core Declarative Constraint-Cost Engine: `Precision`, `MultiSensors`, `History`, `Feasibility`, `Profiling`, `Winners`) + Part II (the 5 Newtonian protocols on the 4-beat spine) + Part III (concrete `Audit.lean` contracts checked by `leanchecker`).
- Includes a clean section on the Gaussian measurement characterizations (`E29/Gaussian` 3-4-5 triangle & repeated-gauge proofs, `E29/Update` scalar update, and the $L^4$ / `Rival` counterexamples) alongside the Gaussian-free boundary (`Core/ErrorCost`).

### Paper 3 · Statistics & Metrology *(Layer 2 reporting paper)*
**Working title:** *Exact Push-Free Finite-Sample Confidence Sets for Ratios of Noisy Vectors (and Why Readout Must Separate from State)*  
**Audience:** Statisticians, metrologists (GUM community), experimental physicists.  
**Core arc:**
- Explains the Layer 1 / Layer 2 boundary (`R-2026-11-30-1`): why reporting intervals are necessarily lossy and cannot replace Layer-1 state under composition.
- Develops the exact finite-sample push-free Gaussian conditional calibration (`ours37e` / `T89`), why weak-signal readings must permit unbounded sets (Fieller–Creasy / Gleser–Hwang), and how it behaves on real and synthetic stress tests without ever assuming a prior on pushes.

---

## 8. Concrete next steps before drafting Paper 1

1. **Confirm the paper split and audiences** (do we want all three papers, or fold Paper 1 + Paper 2 into one main paper + Lean artifact?).
2. **Finish Stage B in `VD-mass-estimator-lean`** (the Path 2 refactor specified in [`explore/e29-path2-math.md`](../explore/e29-path2-math.md) and [`explore/e29-antigravity/03_path2_lean_blueprint_and_migration_map.md`](../explore/e29-antigravity/03_path2_lean_blueprint_and_migration_map.md)) so Paper 1 and Paper 2 cite one clean, audited Lean repository rather than 52 chronological files.
3. **Draft Paper 1's detailed section-by-section outline** inside `final-story/` once the story and split feel right.
