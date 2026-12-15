# 01 · Goals, the 2-Body Reframing, and Path 1 vs. Path 2

This document records the full conceptual and strategic alignment reached between Can and Antigravity on 15 December 2026 before handing off the mathematical rewrite and Lean build of **Path 2**.

---

## 1. What we are actually trying to achieve (and why earlier attempts felt conflicted)

There are two separate deliverables on the horizon:

1. **The Lean rewrite (`VD-mass-estimator-lean`)** — refactoring the formal Layer 1 proofs now that both the 1-body and 2-body Layer 1 problems are solved.
2. **The narrative rewrite (later, in English)** — retelling the complete Layer 1 story cleanly, accurately, and persuasively once the math and Lean proofs are locked in.

It is tempting to say *"Lean already compiles and passes `leanchecker`, so just leave Lean alone and rewrite the English docs."* That is essentially what `explore/e28-clarifications.md` did. Can explicitly rejected leaving Lean in its chronological state, for **three concrete reasons**:

1. **Auditability:** The current 52-file / 7,376-line Lean repo (`VD-mass-estimator-lean` @ `1a98105`) was built chronologically — isotropic 1-body first, then general 1-body, then independent 2-body, then shared-acceleration 3-sensor, then Newton III and collision. As a result, the repo carries **three separate reveal engines**, **five copy-pasted history inductions**, **three near-verbatim feasibility proofs**, and **parallel isotropic vs. general tracks**. An outside auditor cannot easily see that all five experiments rest on the *same* tiny mathematical core.
2. **Assumption hygiene:** Chronological layering hides overlapping, inconsistent, or unused assumptions. A concrete example already in the repo: [`VDMass/Conditional.lean`](https://github.com/canvalidk/VD-mass-estimator-lean/blob/1a981059a5cf3c6337d80931d13c17aaafee7cfd/VDMass/Conditional.lean#L61-L98) requires `0 ≤ f` and `0 ≤ g` in `Reveals`, yet line 98 binds both to unused `_` because `Diagonal.lean` never needs them — while [`VDMass/ThreeSensors.lean`](https://github.com/canvalidk/VD-mass-estimator-lean/blob/1a981059a5cf3c6337d80931d13c17aaafee7cfd/VDMass/ThreeSensors.lean#L27-L114) *does* rely on `0 ≤ f` solely to get a global quadratic cap. Cleaning the Lean proofs forces every assumption to earn its keep and prevents us from making inaccurate claims in prose later.
3. **Faithfulness of the eventual narrative:** Cleaning the Lean architecture *first* guarantees that when we later tell the story of how declarative requirements + Newton force this equation, the prose mirrors the exact logical dependency graph of a machine-checked proof — with zero unverified shortcuts or conflated premises.

**Crucial negative guardrail:** The goal is **not** code golf and **not** turning the repo into opaque Mathlib-heavy category/functional-analysis soup. Every internal engine must stay elementary, readable, and short, and `Audit.lean` must continue to state concrete, unfolded physical contracts directly in raw coordinates.

---

## 2. How the 2-body solution changes how we present the 1-body equation

Can raised a sharp architectural question: *once we have solved the 2-body Layer 1 problems, how does that change the presentation of the 1-body equation? At minimum, we used to quote `f(a, F, ...)` — do we now have to quote `f(a, F, ..., number_of_bodies)` or something richer?*

The answer is **even cleaner than adding a `number_of_bodies` flag.** Look at the four two-body experiments already formalized in `VD-mass-estimator-lean`:

| Physical experiment | Bodies | Persistent parameter $\theta$ | Per-trial observation $z_i \in V_i$ | Compatible subspace $S_i(\theta) \le V_i$ | Sensor blocks $k$ | Target query $g(\theta)$ |
| --- | --- | --- | --- | --- | --- | --- |
| **1 body** | 1 | $m \in (0,\infty)$ | $(F_i, a_i) \in E^2$ | $\{(mu, u) : u \in D_i\}$ | 2 | $\mathrm{id}(m) = m$ |
| **2 independent bodies** | 2 | $(m_1, m_2)$ | $((F_{1i}, a_{1i}), (F_{2j}, a_{2j}))$ | $S_{1i}(m_1) \times S_{2j}(m_2)$ (block-diagonal precision) | 2 (or 4) | $m_1 + m_2$ or $(m_1^{-1}+m_2^{-1})^{-1}$ |
| **Shared acceleration** | 2 | $(m_1, m_2)$ | $(a_i, F_i, G_i) \in E^3$ | $\{(u, m_1 u, m_2 u) : u \in E\}$ | 3 | $m_1 + m_2$ |
| **Newton III (opposite net forces)** | 2 | $(p, q) = (m_1^{-1}, m_2^{-1})$ | $(F_i, a_{1i}, a_{2i}) \in E^3$ | $\{(\phi, p\phi, -q\phi) : \phi \in E\}$ | 3 | $\mu = (p + q)^{-1}$ |
| **Isolated collision (no force sensor)** | 2 | $r = m_1/m_2 \in (0,\infty)$ | $(a_{1i}, a_{2i}) \in E^2$ | $\{(u, -ru) : u \in E\}$ | 2 | $\mathrm{id}(r) = r$ |

Notice that all four two-body protocols have `number_of_bodies = 2`, yet they produce **four different constraint subspaces** $S_i(\theta)$ and different retained sufficient states (e.g., independent addition $A(x)+B(y)$ vs. shared 3-sensor surface $S(x,y)$ needing $\sum F_i \cdot G_i$ vs. Newton III needing $+\sum a_{1i} \cdot a_{2i}$ vs. collision identifying only the ratio $r$).

What the 2-body solution actually revealed is that **Layer 1 is one single universal equation parametrized by the apparatus's declared constraint graph**:

- **Inputs (Stage 0 declaration):**
  1. Persistent parameters $\theta$ (what must remain identical across trials),
  2. Per-trial readings $z_i \in V_i$, positive-definite precision metric $M_i$ on $V_i$, declared allowed signal plane $W_i \le V_i$, and compatible subspace $S_i(\theta) \le W_i$ dictated by Newton's laws and the apparatus coupling,
  3. An optional target query $g(\theta)$ (what future measurements will probe alone).
- **The entire Layer-1 equation (two lines across every protocol):**
  1. **Lossless persistent state (the cost surface):**
     $$S_{\text{hist}}(\theta) = \sum_i \Big[d_{M_i}\!\big(z_i,\, S_i(\theta)\big) - d_{M_i}(z_i,\, W_i)\Big], \qquad d_M(z, S) := \min_{h \in S} \|z - h\|_M^2.$$
  2. **Projected query curve (only when all future measurements probe $M = g(\theta)$ alone):**
     $$Q(M) = \min_{g(\theta) = M} S_{\text{hist}}(\theta).$$

In this light:
- **1-body is simply the base case** ($\theta = m$, $k = 2$, $g = \mathrm{id}$), **not** a bespoke formula that later gets patched for 2 bodies.
- **One principle governs persistence everywhere:** fix what persists across trials ($\theta$); minimize within each trial over what is free to vary ($u_i$ or $\phi_i$); sum over trials at fixed $\theta$; and **only** profile over $g(\theta) = M$ when no future trial will probe the individual components of $\theta$ separately.
- **Deeper architectural lesson for VD:** Layer 1 is not an ad-hoc patch on entry `E10` (`mass := mass_estimator(F, a)`). For an empirical declarative theory to remain lossless under composition and reuse, the internal lossless state flowing through the theory must be a **Layer-1 evidence function** over candidate configurations ($K(m)$ for one body, non-separable joint surface $S(x,y)$ for coupled bodies), with human-facing intervals/quotes confined to a lossy Layer-2 readout on top (`R-2026-11-30-1`). *(Note: keep this strictly grounded in classical epistemic/tropical min-plus evidence functions — do not conflate Layer-1 evidence with quantum interference or Bell nonlocality.)*

---

## 3. Path 1 vs. Path 2 — and why we are NOT "just specializing profile likelihood"

This was the central conceptual check Can insisted on settling before starting the rewrite:

> *"If in our proof we end up falling back to just specializing the general formula, we aren't showing what we are trying to show. What we want to show is that declarative requirements and Newton specifically chose this form."*

Can identified two narrative/proof paths:

- **Path 1:** `declarative + Newton -> constraints -> this equation <- profile likelihood`  
  *(Derive everything inside Newton's vocabulary first; only afterward notice it coincides with Gaussian profile likelihood / total least squares.)*
- **Path 2:** `declarative + measurement -> forced constraint calculus (= profile likelihood) + Newton -> this exact equation`  
  *(Isolate and prove the general declarative forcing theorem for any linear constraint + quadratic sensor precision, then instantiate it on Newton's five protocols.)*

### 3.1 The decisive distinction: specializing a *recipe* vs. factoring a *forcing theorem*

A statistician can write down $K_i(\theta) = \min_{h \in S_i(\theta)} \|z_i - h\|_{\Sigma_i^{-1}}^2$ and $Q(M) = \min_{g(\theta)=M} S_{\text{hist}}(\theta)$ immediately **if they first choose "use Gaussian profile likelihood"** as a statistical method. If our proof began by assuming profile likelihood and plugging in $F = ma$, it would indeed abandon the project's uniqueness goal (`F2`), because marginalization over pushes ($\int e^{-L/2} p(u)\,du$, as in `ours21`–`ours33`), robust losses, or force-summing shortcuts are all alternative recipes a statistician could choose instead.

**Path 2 does NOT assume profile likelihood.** Path 2 **proves from scratch** that declarative measurement requirements (zero cost on compatible data, $k$-block reveal-order consistency with a common fit, incremental history extension from zero, and lossless future-winner / budget reuse) **uniquely force** profiling ($\min_{h \in S}$), additive pooling ($\sum_i$), and infimal convolution ($\min_{g(\theta)=M}$) — **ruling out** marginalization, weighted sums, and lossy channel reductions. That is a Cox/Shannon/Jaynes *forcing theorem* whose unique survivor *turns out to be* profile likelihood.

### 3.2 Exact 3-bin attribution of what forces what

Inspecting what Lean's imports actually use resolves both **Phase 2 of `GOAL.md`** (*sort every find into Newton / measurement / input*) and **Objection #3 ("Factorisation") of `theories_and_belief.md`** (*why noisy-data handling sits beside mechanics rather than only inside "mass"*):

| Bin | What lives here | What it specifically forces |
| --- | --- | --- |
| **Bin 1 · Declarative / Measurement Calculus** *(Part 1 of Lean — zero Newton)* | Zero cost on compatible tuples; $k$-block reveal consistency (`route_step` + common fit); empty history = 0 + incremental reveal; future-winner & budget reuse on compact spaces. | Uniquely forces **profiling** ($\min_{h \in S}$), **common fit** $U = M.\text{fit}\,S$, **additive order-free pooling** ($\sum_i$) with $0$-neutrality, and **infimal convolution** ($\min_{g(\theta)=M}$) up to an additive constant fixed by the joint minimum. |
| **Bin 2 · Newtonian Mechanics** *(Part 2 of Lean — 100% Newton)* | Mode-checking failure of $F = ma$ ($d-1$ overdetermination + predictive reconciliation dilemma + $(0,0)$ density contradiction); **positivity** $m > 0$ (restricting projective $\mathbb{RP}^1$ to the closed positive arc $[0,\infty]$); exact trichotomy; persistence of $\theta$; the five linear subspaces $S_i(\theta)$; physical composition maps $g(x,y) = x+y$ and $(x^{-1}+y^{-1})^{-1}$ + channel-swap duality (`L4`); coupled cross-terms ($\sum F_i \cdot G_i$, $+\sum a_{1i}\cdot a_{2i}$); corner mass-fraction limits ($M = \infty$, $\mu = 0$); ratio-only identifiability in isolated collisions; exact-data identification limits. | Forces the **problem itself** and **every physical slot** of the equation — the general calculus does not know $m > 0$, does not know which map $g$ is physical (`Layer1Claims.md` openly notes this), and does not know which sensors couple or invert. |
| **Bin 3 · Declared Experiment Inputs** *(Stage 0)* | Raw readings $z_i$, positive-definite **quadratic sensor precision** $M_i = \Sigma_i^{-1}$ (stipulated, not forced by Newton — `T23` / B05), allowed direction subspace $W_i$, declared coupling protocol, and (at Layer 2) level $\alpha$ / reporting priority. | Supplied explicitly at the I/O boundary; explicitly separated so we never falsely claim Newton forced squared error / Gaussianity. |

### 3.3 Why we go **straight to Path 2** in Lean (and keep Path 1's hook for prose)

1. **Path 1 is already built in `VD-mass-estimator-lean` — and ~70% of Path 2's core engine already exists inside `VDMass/`** (`Precision`, `PrecisionSlope`, `Transport`, `ThreeSupports`, `ThreeSensors`, `Composition`, `Future`, `Supports`, `Winners` already never mention force or mass).
2. Refactoring Lean under Path 1 first would force us to deliberately keep 1-body separate from the general engines already in the repo, rewrite duplicate Newton-only proofs, and then undo that work immediately afterward.
3. Going **straight to Path 2 in Lean** is smaller, faster, and cleaner for auditing: an auditor can check the import graph directly to verify *which* theorems depend only on Bin 1 (declarative calculus) and *which* depend on Bin 2 (Newton).
4. **In the later English retelling (Stage C)**, we still get Path 1's pedagogical advantage: open with Newton's concrete problem (`F = ma` failing mode-checking, two carts exposing persistence), pause to state and prove the compact general declarative forcing engine (noting afterward that what it forces *is* profile likelihood), and immediately land back on Newton's five protocols.

---

## 4. Explicit sign-offs from Can (15 Dec 2026)

- **Straight to Path 2 in Lean:** Approved, with tight scope guardrails (see `03_path2_lean_blueprint_and_migration_map.md` §4).
- **`I6` finite-dimensional scope:** Approved — scope the Lean proofs cleanly to `[FiniteDimensional ℝ E]` (covering physical $\mathbb{R}^3$ and every $\mathbb{R}^d$), retiring the duplicate infinite-dimensional isotropic 1-body reveal/arc/invariance proof tracks and deriving explicit isotropic formulas (e.g. $\|F - ma\|^2/(v_F + m^2 v_a)$) as short algebraic specializations of `Precision` / `Transport` / `GeneralArc`.
- **Two-stage execution:** First produce the thorough **mathematical rewrite of Path 2** (Stage A); then build and verify the **Lean Path 2 refactor** (Stage B).
