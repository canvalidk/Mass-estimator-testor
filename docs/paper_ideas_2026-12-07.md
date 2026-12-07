# Overarching Story and Two-Paper Plan: Noisy Operational Mass, Additivity Walls, and Newton's Third Law

**Date:** 2026-12-07 (Antigravity, at Can's request; exploratory synthesis & publication plan — not a ruling or living-layer decision, not yet checked by Claude).  
**Builds on:** [`ours37e_claim_and_literature_audit_2026-12-03.md`](ours37e_claim_and_literature_audit_2026-12-03.md) (baseline through `ours37e` / E24), branch `explore/e25-ranking-and-two-body` (`55bbf1e`), and branch `explore/e26-marginal-coherence-and-newton3` (`cf7154d`, `d050c3e`).

---

## 1. The Overarching Idea (Without the Proof Machinery)

Individual theorems in `explore/` look like technical facts about profile likelihoods, analytic continuation, and $\chi^2$ thresholds. Stepped back, they tell **one continuous physical and mathematical story** that happens when you take a simple methodological rule seriously:

> *Implement Newtonian mechanics in a strict dependency order (splitting the theory into ordinal commitments), never ignore finite measurement noise, and never wave away a resting body ($\mathbf{a} = \mathbf{0}$). Keep your hand on the left wall and follow whatever the math forces.*

Doing that reveals a **three-act structural phase transition** in what inertial mass actually is:

### Act I — One Body Under Newton 2 Alone: Mass Stops Being a Number

In textbook physics, $\mathbf{F} = m\mathbf{a}$ ($m > 0$) looks symmetric across its three variables. Once you require an **empirically executable implementation** with independent noisy upstream sensors for $\mathbf{F}$ and $\mathbf{a}$ (see [`ours37e_claim_and_literature_audit_2026-12-03.md`](ours37e_claim_and_literature_audit_2026-12-03.md) §1), the symmetry breaks:

- `(m, a) -> F` and `(F, m) -> a` are total algebraic maps because physical mass is strictly positive ($m > 0$).
- `(F, a) -> m` cannot be an algebraic quotient: independent noisy 3D vectors are never aligned, and massive bodies legitimately sit at rest ($\mathbf{a} = \mathbf{0}$, $\mathbf{F} = \mathbf{0}$), hitting `0/0`. You cannot return `"undefined"` for a resting book without breaking downstream physics, and you cannot return a point or always-finite interval without collapsing coverage near rest (Fieller 1954; Gleser & Hwang 1987).

So a body's operational mass splits cleanly into **two layers**:

1. **Layer 1 (Lossless evidence):** an unnormalized profile negative log-likelihood curve $K(m)$ on $(0, \infty)$, which adds across independent measurements of the same body ($K = \sum K_i$). Under zero regularity assumptions, multi-instrument pooling **uniquely pins down** the profile-likelihood difference $D = K - k_{\min}$ (**Theorem E25-1**).
2. **Layer 2 (Exact reporting set):** the positive-ray conditional likelihood-ratio (CLR) compatibility set (`ours37e`), which achieves **exact 95% coverage** at every true mass $m > 0$ and every true acceleration including rest $\mathbf{a} = \mathbf{0}$, widens smoothly to $(0, \infty)$ when unpushed, and matches exact `1.96 SE` Fisher precision when strongly pushed.

Up to Act I, everything works so cleanly that it feels like we have simply "replaced numbers by curves + exact intervals."

---

### Act II — Two Bodies Under Newton 2 + Additivity: Mass Isn't Cleanly Additive Anymore

Now take two separately measured bodies ($m_1$ and $m_2$) and ask for their combined mass $M = m_1 + m_2$ using *only* Newton 2's separate one-body data plus scalar additivity ($m_1, m_2 > 0$). Geometrically, the null set $\mathcal{M}_M = \{m_1 + m_2 = M,\; m_1, m_2 > 0\}$ is no longer a linear subspace — it is a **curved manifold with positive boundaries**. Immediately, **four separate walls slam shut**:

1. **Exact 95% similarity dies (Theorem E25-2):**  
   On a single body, you can get exact 95.00% coverage everywhere. On two separately pushed bodies, *no* exact 95% test can behave sensibly: analytic continuation of Gaussian expectations forces any exact-similar rule either to be **completely blind beside a resting companion** (violating `T74 (6)`) or to fail across the Zariski closure into **unphysical negative-mass splits** like $(100M, -99M)$. You must drop from exact `= 95%` to valid `>= 95%` (with exact `95%` recovered on the strong-signal interior and boundary limits).
2. **Pure noise on Body 2 erases Body 1's signal (Two-Body Noise-Dilution Paradox):**  
   Suppose Body 1 is clearly heavier than $4\text{ kg}$ ($m_1 = 5.0 \pm 0.51$), and you lump it with an untouched Body 2 sitting on a noisy sensor ($n_2$ pure-noise channels, push $= 0$). Physically, $M = m_1 + m_2 > m_1$ should *still* reject $M = 4$. Yet **every unweighted profile-LR rule** lets Body 2's $O(\sqrt{n_2})$ noise swamp Body 1's fixed signal, dragging power down from `70%` ($n_2 = 3$) to `20%` ($n_2 = 30$) to `5%` ($n_2 = 3000$).
3. **One-sided marginal coherence is impossible, two-sided $\alpha/2$ coherence works universally (Theorems E26-1 & E26-2):**  
   Intuitively, if $m_1 \in (l, u)$ then $M = m_1 + m_2 \in (l, \text{?})$. A 4-line proof (**Theorem E26-1**) shows that demanding *one-sided* level-$\alpha$ (`1.645 SE`) coherence spends 100% of the $\alpha$ error budget at $(M, 0)$ and forces the rule to ignore Body 2 forever. In contrast, *two-sided* / level-$\alpha/2$ (`1.96 SE`) coherence fits universally because $1 - (1 - \alpha/2)^2 = 0.049375 < 0.05$. Using conditioned push-energy weights $w(\tau_i, n_i)$ and a zero-Bonferroni screen, **`T_mc` (Theorem E26-2)** achieves finite-sample validity ($\ge 95\%$), `100%` immunity to noise dilution up to $n_2 = 3000$, exact `1.9600 SE` strong-interior width, and exact `95%` on the E24 boundary limits.
4. **A single carried curve cannot remember what you need to stay coherent (Proposition E26-4):**  
   `T_mc` requires each body's push energy $(\tau_i, n_i)$. Can you throw $(\tau_i, n_i)$ away and recover it later from the carried curve? **Proposition E26-4** gives the exact informational boundary:
   - On one **unshifted** common-instrument curve $K(\theta)$, push energy is *still hidden inside the curve* via the exact differential identity $\tau(\theta) = K(\theta) + \tfrac{1}{2}K''(\theta)$ (valid for all $\rho \in (-1, 1)$), leaving only the integer channel count $n$ irreducible.
   - The moment you **shift** ($D = K - k_{\min}$), **pool heterogeneous instruments** ($K_1 + K_2$), or **lump two bodies** ($K_1 \mathbin{\square} K_2$), per-component push energy is **irreversibly destroyed**.  
   In other words: under Newton 2 alone, the single-body evidence monoid does *not* close cleanly under two-body composition — you must carry per-body/per-instrument push state separately.

---

### Act III — Adding Newton 3 as an Ordinal Commitment: The Walls Collapse Back Down

Why did Act II hit all four walls? Because we only admitted **Newton 2 + scalar additivity**, treating the two bodies as dynamically decoupled.

In classical foundations of mechanics, **Newton's Third Law** is not one law — it is a cluster of dynamical commitments. **Theorem E26-3** splits it into three operational regimes:

- **N3-a (Common acceleration / internal-force cancellation):** rigidly coupled bodies share one acceleration $\boldsymbol{\mu}$, so internal forces cancel and $\mathbf{F}_1 + \mathbf{F}_2 = M\boldsymbol{\mu}$.
- **N3-b (Action–reaction common force):** coupled bodies experience equal-and-opposite force $\boldsymbol{\phi}$, yielding $\mathbf{a}_1 - \mathbf{a}_2 = M_{\mathrm{red}}^{-1}\boldsymbol{\phi}$.
- **N3-c (Mach collision ratio):** isolated mutual interaction satisfies $m_1\mathbf{a}_1 + m_2\mathbf{a}_2 = \mathbf{0}$ (no force sensor needed at all).

**The payoff:** Every one of N3-a, N3-b, and N3-c collapses the curved two-body manifold $\mathcal{M}_M$ **back onto a linear subspace** — immediately restoring **exact 95.00% similarity**, eliminating resting-body noise dilution, and recovering noiseless-like operational composability. Even there, the **Positivity Twist** shows a subtle sharpness: if you keep measuring $\mathbf{F}_1 - \mathbf{F}_2$ separately alongside $\mathbf{F}_1 + \mathbf{F}_2$, you re-expose yourself to analytic blindness across unphysical negative-mass splits $(100M, -99M)$ unless you discard the uncoupled difference channel or enforce positivity without demanding similarity.

---

### The Takeaway Punchline

In noiseless textbook mechanics:
- **Ernst Mach (1883)** argued that Newton's Third Law is redundant with the operational definition of mass.
- **Representational Theory of Measurement (RTM; Krantz, Luce, Suppes & Tversky)** treats mass as the textbook example of a noiseless extensive additive scale.

**Under finite measurement noise, both break — for sharp, provable mathematical reasons.** Newton 2 alone forces mass from a number into an evidence curve (`K(m)`), and two-body additivity under Newton 2 hits exact similarity obstructions, noise dilution, marginal-coherence trade-offs, and irreversible loss of push energy under curve lumping. **Newton's Third Law is not redundant: it is the exact ordinal commitment that heals noisy two-body composability.**

---

## 2. Publication Strategy: Two Complementary Papers

A thorough literature check (through 2025/2026 preprints) shows a sharp asymmetry between the **foundations-of-physics / measurement-theory paper** and the **pure statistics / econometrics paper**. Splitting them cleanly maximizes impact and avoids months of irrelevant referee detours.

| | **Paper 2 (Primary Journal Target)** | **Paper 1 (arXiv Technical Companion)** |
|---|---|---|
| **Role** | Main intellectual contribution — peer-reviewed journal article | Self-contained mathematical & algorithmic reference (`math.ST` / `stat.ME`) |
| **Core Thesis** | Finite measurement noise breaks both RTM extensive additivity and Mach's redundancy claim; Newton's Third Law is the exact ordinal commitment that restores composability of operational mass. | Exact conditional inference for positive ratios and sums of positive Fieller ratios: zero-regularity uniqueness of profile LR, similarity obstruction, noise-dilution paradox, `T_mc`, and curve-state recoverability. |
| **Novelty Verdict** | **Genuinely new, unoccupied territory** at the intersection of 4 active literatures. | **Mixed:** one-body CLR is crowded (Moreira 2003, AMS 2006, Mikusheva 2010, Cox 2025, `arXiv:2604.04279`); **Theorem E25-1**, the **two-body sum-of-ratios / noise-dilution / `T_mc` package**, and **Proposition E26-4** are genuinely new. |
| **Target Venues** | *British Journal for the Philosophy of Science (BJPS)*, *Philosophy of Science*, *Foundations of Physics*, *Studies in History and Philosophy of Science* (or conceptual/methods piece in *Metrologia*). | **arXiv preprint** (15–20 pp., clean & citable). Optional later short-note venues *without* econometric detour: *Metrologia* or *Biometrika (Miscellanea)* / *Statist. Probab. Lett.* |
| **Why this split works** | Stays conceptual, crisp, and readable without drowning philosophy/physics referees in Darboux ODEs and Monte Carlo calibration tables; cites Paper 1 for full technical machinery & verification code. | Avoids 6–18 months of econometric plumbing (unknown heteroskedastic $\Sigma$, $k$-ratio asymptotics, Elliott–Müller–Watson 2015 ALFD envelopes) while stamping immediate priority on the new math. |

---

## 3. Paper 2 Blueprint — Foundations of Physics / Philosophy of Measurement

**Working title ideas:**
- *The Singular $\Sigma \to 0$ Limit of Classical Mechanics: Noisy Operational Mass, Additivity Walls, and Newton's Third Law*
- *Noisy Operational Mass: Why Measurement Error Breaks Extensive Additivity and Makes Newton's Third Law Non-Redundant*
- *Ordinal Commitments Under Noise: From Newton's Second Law to Mass Additivity and Newton's Third Law*

**Framing note (the singular-limit metaphor):** Do *not* frame $\Sigma = 0$ as an "error" or "lack of rigor" by physicists — frame it as a **singular limit**, exactly like inviscid Euler flow ($\nu \to 0$) vs. Navier–Stokes. Just as $\nu = 0$ is extraordinarily productive while hiding boundary layers that exist at every $\nu > 0$, $\Sigma = 0$ Newtonian mechanics hides real structural separations between Newton 2, mass additivity, and Newton 3 that appear discontinuously at every $\Sigma > 0$ (even $\Sigma = 10^{-100}$).

### Why This Is Unoccupied Territory (The Four-Way Literature Gap)
1. **Operational foundations of mass** (Mach 1883; Pendse 1937/1939; Narlikar 1939; Simon 1947/1970; Jammer 1961/2000; Goodinson & Luffman 1985; Hecht 2006; Martens 2018, *Found. Phys.*): **100% noiseless.** Debates focus on exact algebraic underdetermination, inertial frames, and comparativism vs. absolutism.
2. **Structuralist reconstructions of Newtonian mechanics** (Sneed 1971; Balzer, Moulines & Sneed 1987; DiSalle 2006): closest cousin to the **"ordinal commitments"** framing (theory-nets, core expansions, $T$-theoretical concepts + constraints), yet **100% deterministic/set-theoretic** — no statistical phase transitions between laws.
3. **Representational Theory of Measurement (RTM)** (Krantz, Luce, Suppes & Tversky, Vols. I–III; *Philosophy of Science* 2022; *Episteme* 2023): treats mass concatenation as noiseless extensive measurement; recent commentators explicitly note RTM *"gives no attention to possibilities of measurement gone wrong"*.
4. **Modern philosophy of measurement & metrology** (GUM/VIM; Hannig, Wang & Iyer 2003, *Metrologia*; Eran Tal; Luca Mari et al.; *Perspectives on Science* 2022; *Metrologia* 2025): actively debating what measurement uncertainty *is* and calling for error/uncertainty to be built into physical concept reconstruction — yet metrology stops at single-ratio Fieller (explicitly assuming denominators stay away from zero) and philosophy of measurement remains largely qualitative.

### Proposed Paper 2 Outline
1. **Introduction — The Singular $\Sigma \to 0$ Limit and the Ordinal-Commitment Program:** Why empirically executable physics breaks the symmetry of $\mathbf{F} = m\mathbf{a}$, why $\Sigma \to 0$ is a singular perturbation of classical foundations (even at $\hbar = 0$), and why finite noise + resting bodies ($\mathbf{a} = \mathbf{0}$) turn operational definitions into hard mathematical problems.
2. **One Body Under Newton 2:** Independent noisy channels $\implies$ `0/0` at rest $\implies$ Fieller / Gleser–Hwang obstruction $\implies$ mass becomes an unnormalized evidence curve $K(m)$ (uniquely pinned down across instruments by Theorem E25-1) plus an exact compatibility set (`ours37e`). Brief note on physical generality (Ohm, Hooke, Fourier, $p = mv$).
3. **Two Bodies Under Newton 2 + Scalar Additivity (Why RTM Concatenation Breaks):** The four walls in conceptual form — death of exact similarity (Theorem E25-2), the resting-body noise-dilution paradox, the marginal-coherence dichotomy (Theorem E26-1 & `T_mc`), and irreversible loss of push energy under lumping $K_1 \mathbin{\square} K_2$ (Proposition E26-4).
4. **Adding Newton's Third Law (Why Mach Was Wrong About Redundancy Under Noise):** Theorem E26-3's three-way split (N3-a common acceleration, N3-b action–reaction, N3-c Mach collision) collapsing the curved manifold back to a linear subspace and restoring exact 95% composability — plus the Positivity Twist showing why uncoupled difference channels still leak into negative mass.
5. **Implications for Structuralism, RTM, and Metrology:** Concrete dialogue with Sneed (1971), Mach (1883), Krantz–Luce–Suppes–Tversky, and Tal/Mari/GUM.
6. **Concise Technical Appendix:** Short, clean statements and sketches of the key theorems, pointing to Paper 1 (arXiv) and this repository for full proofs and reproducible verification.

### Referee Objections Paper 2 Must Preempt Upfront
- **Force circularity (Mach / Sneed):** State clearly that Newton 2 takes an independently calibrated force channel (e.g., Hooke deflection — non-mass-$T$-theoretical in Sneed's sense), while N3-c explicitly covers the force-free Mach collision protocol.
- **"Why known Gaussian variance $\Sigma$?":** Frame perfectly calibrated Gaussian noise as the **optimistic best case**. Because every obstruction (resting-body `0/0`, E25-2 similarity loss, E26-1 coherence wall, noise dilution, and E26-4 loss of $\tau$) *already* occurs under ideal known-$\Sigma$ sensors, unknown variance or systematic error can only make them stronger.
- **Keep Monte Carlo out of the philosophical spine:** Use only 1–2 crisp illustrative numbers (e.g., power dropping `70% -> 5%` under noise dilution; `95%` restored under N3) and move full numerical tables to Paper 1.

---

## 4. Paper 1 Blueprint — Polished arXiv Technical Companion (`math.ST` / `stat.ME`)

**Working title idea:**  
*Exact Conditional Inference for Sums of Positive Fieller Ratios: Profile-Likelihood Uniqueness, Noise Dilution, and Marginal Coherence*

### Honest Novelty Audit (What to Credit vs. What to Claim)

| Result | Literature Status | Closest Prior Art (Credit Explicitly) |
|---|---|---|
| One-body positive-ray CLR (`ours37e`) & truncated-arc 1D quadrature | **Incremental / known core** | Moreira (2003); Andrews, Moreira & Stock (2006, 2007); Mikusheva (2010); Andrews & Mikusheva (2016); Cox (2025/2026, `arXiv:2012.11222`); `arXiv:2604.04279`. *(Our incremental add: sharp $\alpha \le 1/2$ boundary-closure theorem + correlated truncated arc $\arccos(-\rho)$.)* |
| **Theorem E25-1** (Zero-regularity uniqueness of $D = K - k$ via Darboux + 2D convex support + Stieltjes ODE; $T_\gamma^{\mathrm{ratio}}$, $\Phi_\mu$ counterexamples) | **Genuinely new** | No prior axiomatic/functional-equation uniqueness proof for profile LR across pooled instruments found. |
| **Theorem E25-2** (Zariski-closure / resting-body blindness on $\mathcal{M}_M = \{m_1 + m_2 = M, m_i > 0\}$) | **Sharp new instance of classical method** | Proof engine is Linnik (1968) / Lehmann–Romano §4.3; conceptual parallel to Andrews (2011/2012) & Elliott–Müller–Watson (2015) on boundary-similar tests. |
| **Theorem E26-1** (4-line marginal-coherence dichotomy: one-sided level-$\alpha$ impossible, two-sided $\alpha/2$ universal) | **Clean lemma (close to IUT folklore)** | Related to Berger (1982) intersection–union & boundary-budget logic; crisp specialization to positive-ratio sums. |
| **Two-body sum-of-ratios package:** Noise-Dilution Paradox, $\rho > 0$ orthogonal-split trap, zero-Bonferroni screen $D + (\Delta(s)-c_0)_+$ (**E25-3**), conditioned-$\tau$ signal-weighted cut `T_mc` (**E26-2**) | **Genuinely new problem & method** | Applied Fieller literature (e.g., Hannig–Wang–Iyer *Metrologia* 2003; `arXiv:1612.01431`) stops at 1 ratio or uses heuristics/bootstrap; subvector weak-IV literature (GKMC 2012; Ketz 2018; Londschien & Bühlmann 2024/2025) studies linear regression subvectors rather than positive-ratio sums with resting-component noise dilution. |
| **Proposition E26-4** ($\tau(\theta) = K(\theta) + \tfrac{1}{2}K''(\theta)$ four-case recoverability hierarchy) | **Genuinely new observation** | Exact algebraic/differential classification of sufficient-statistic retention under shifting, mixed pooling, and infimal convolution. |

### Proposed Paper 1 Outline (~15–20 Pages)
1. **Setup & One-Body Positive-Ray CLR:** Known-covariance Gaussian vector-ratio model, positive-ray restriction, truncated-arc 1D quadrature, and sharp $\alpha \le 1/2$ boundary closure.
2. **Axiomatic Uniqueness of Profile LR (`Theorem E25-1`):** Zero-regularity 1-instrument classification ($\Phi_\mu$), mixed-instrument uniqueness of $D = K - k$ via Stieltjes ODE, and the explicit exact-95% competitors ($T_\gamma^{\mathrm{ratio}}$, $\Phi_\mu$).
3. **Sums of Two Positive Ratios — Obstructions:** Analytic-continuation obstruction to similarity (`Theorem E25-2`), the $\rho > 0$ orthogonal-split trap of unscreened profile supremum, the Noise-Dilution Paradox, and the Marginal-Coherence Dichotomy (`Theorem E26-1`).
4. **Constructive Solutions:** Screened profile supremum $T_s^{(c_0)}$ (`Theorem E25-3`) and signal-weighted marginal-coherent cut `T_mc` (`Theorem E26-2`), with exact finite-sample validity proofs and calibration benchmarks.
5. **Informational State & Linear-Subspace Restoration:** Push-energy recoverability hierarchy (`Proposition E26-4`) and coupled-constraint linearization (`Theorem E26-3`), linking directly to Paper 2.

---

## 5. Master Map: Concept → Proof → Code → Branch

| Story Beat | Formal Result | Proof / Writeup | Implementation & Tests | Branch / Commit |
|---|---|---|---|---|
| **Act I:** Definition order & `0/0` at rest | Five-link operational contradiction + `ours37e` | [`docs/ours37e_claim_and_literature_audit_2026-12-03.md`](ours37e_claim_and_literature_audit_2026-12-03.md) | [`met/ours37e.py`](../met/ours37e.py), [`met/ours37e_clr.py`](../met/ours37e_clr.py), [`tests/test_ours37e.py`](../tests/test_ours37e.py) | `pr/ours37e-conditional-lr` (`4dc07a2`) |
| **Act I:** Why $D = K - k$ is uniquely forced | **Theorem E25-1** (+ Prop. E25-1b, $T_\gamma^{\mathrm{ratio}}$, $\Phi_\mu$) | `explore/e25_ranking_uniqueness.md` | `explore/e25_methods.py`, `tests/test_e25_ranking_uniqueness.py` | `explore/e25-ranking-and-two-body` (`55bbf1e`) |
| **Act II:** Why exact 95% similarity dies on $m_1 + m_2$ | **Theorem E25-2** (Zariski / resting-body blindness) | `explore/e25_two_body_obstruction.md` | `tests/test_e25_two_body.py` | `explore/e25-ranking-and-two-body` (`55bbf1e`) |
| **Act II:** Correlated $\rho > 0$ trap & zero-Bonferroni screen | **Theorem E25-3** ($T_s^{(c_0)} = D(M) + (\Delta(s)-c_0)_+$) | `explore/e25_two_body_calibration.md` | `explore/e25_methods.py`, `tests/test_e25_two_body.py` | `explore/e25-ranking-and-two-body` (`55bbf1e`) |
| **Act II:** Noise dilution & marginal-coherence wall | **Theorem E26-1** & **Theorem E26-2** (`T_mc`) | [`explore/e26_marginal_coherence.md`](../explore/e26_marginal_coherence.md) | [`explore/e26_methods.py`](../explore/e26_methods.py), [`tests/test_e26_marginal_coherence.py`](../tests/test_e26_marginal_coherence.py) | `explore/e26-marginal-coherence-and-newton3` (`cf7154d`) |
| **Act II:** What carried curves remember vs. forget | **Proposition E26-4** ($\tau = K + \tfrac{1}{2}K''$ four-case split) | [`explore/e26_push_recoverability.md`](../explore/e26_push_recoverability.md) | [`tests/test_e26_push_recoverability.py`](../tests/test_e26_push_recoverability.py) | `explore/e26-marginal-coherence-and-newton3` (`d050c3e`) |
| **Act III:** How Newton 3 restores exact composability | **Theorem E26-3** (N3-a, N3-b, N3-c + Positivity Twist) | [`explore/e26_newton3_coupled.md`](../explore/e26_newton3_coupled.md) | [`tests/test_e26_newton3.py`](../tests/test_e26_newton3.py) | `explore/e26-marginal-coherence-and-newton3` (`cf7154d`) |

---

## 6. Open Problems for the Paper Program (The Singular $\Sigma \to 0$ Frontier)

*(Note: These are open problems for the **paper / broader research program**, not open items in the mass-estimator project's living layer `problems/`.)*

Paper 2 proves that even the simplest dynamical law in classical physics ($\mathbf{F} = m\mathbf{a}$, additivity, and Newton 3) exhibits a **singular $\Sigma \to 0$ limit** — sharp structural distinctions between laws that vanish identically at $\Sigma = 0$ yet appear discontinuously at every $\Sigma > 0$. The natural next rooms behind that crack are:

- **Paper Problem P1 — Newton 1 and Operational Inertial Frames Under $\Sigma > 0$:**  
  At $\Sigma = 0$, an inertial frame is read off cleanly from free-particle straight lines ($\ddot{\mathbf{x}} = \mathbf{0}$). At $\Sigma > 0$, free-particle trajectories are noisy, so the inertial frame itself becomes an estimated / compatibility object — and any residual frame-acceleration uncertainty $\delta \mathbf{a}_{\mathrm{frame}}$ couples directly into Newton 2's acceleration channel and resting-body `0/0` regime. What is the exact operational object of an inertial frame under $\Sigma > 0$, and what ordinal commitments separate Newton 1 from Newton 2?

- **Paper Problem P2 — Weak Equivalence Principle ($m_i = m_g$) Under $\Sigma > 0$:**  
  At $\Sigma = 0$, the equality of inertial and gravitational mass is a scalar identity. At $\Sigma > 0$, inertial mass and gravitational mass come from *distinct* operational channels with different zero-stimulus limits (zero push vs. free-fall / uniform field). Does testing $m_i = m_g$ across two independent operational curves hit an analogue of Theorem E25-2 / noise dilution, and does Eötvös-style differential coupling act as the exact linearizing commitment (analogous to Newton 3 in Theorem E26-3)?

- **Paper Problem P3 — $k$-Body Networks, Coupling Graphs, and Coherence Budgets ($k \ge 3$):**  
  Two bodies yielded the clean $\alpha/2$ marginal-coherence threshold $1 - (1 - \alpha/2)^2 = 0.049375 < 0.05$ (Theorem E26-1) and three Newton-3 linearization cuts (Theorem E26-3). For $k \ge 3$ bodies, how does the marginal-coherence threshold scale (exact $\alpha_{\mathrm{marg}}(k) = 1 - (1 - \alpha)^{1/k}$ vs. Bonferroni $\alpha/k$), and does exact 95% similarity on a $k$-body system hold **if and only if** the Newton-3 interaction graph is connected (a spanning tree of coupled constraints)?

- **Paper Problem P4 — Singular $\Sigma \to 0$ Limits Outside Linear Ratio Laws:**  
  Ohm's law ($V = RI$), Hooke's law ($\mathbf{F} = -k\mathbf{x}$), Fourier's law ($\mathbf{q} = -\kappa\nabla T$), and $\mathbf{p} = m\mathbf{v}$ inherit Acts I–III directly because they share the positive linear vector-ratio geometry. Does the same singular $\Sigma \to 0$ phenomenon produce *genuinely new* operational phase transitions in non-ratio pillars of classical physics — e.g., operational temperature/entropy as heat flux $\to 0$, conservation of energy (quadratic in velocity!), or classical fields ($\mathbf{E} = \mathbf{F}/q$ as test charge $q \to 0$ or $\mathbf{F} \to \mathbf{0}$)?

- **Paper Problem P5 — Beyond Ideal Calibration (Unknown Scale $\sigma^2$ and Dark Uncertainty):**  
  Paper 2 uses known calibrated Gaussian $\Sigma$ as the **optimistic lower bound** (showing the obstructions already exist when instruments are perfectly calibrated). What happens when $\Sigma$ is only known up to a scale factor or carries unmodeled "dark uncertainty" (bridging positive-ray CLR / `T_mc` with Bodnar & Elster 2014 and Moreira's feasible CLR)? Do the same walls merely widen, or do new finite-sample obstructions appear?

