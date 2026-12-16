# 04 · Classical Layer 1 Without Assuming Gaussians

**Author:** Antigravity, with Can (16 December 2026)  
**Branch:** `canvalidk/Mass-estimator-testor` @ `explore/e29-layer1-rewrite` (aligned with `c4d34a8` and `VD-mass-estimator-lean` @ `67c71fe`)  
**Context:** Companion to [Stage A (`e29-path2-math.md`)](../e29-path2-math.md) and the five E29 investigations of squared error ([`e29-measurement.md`](../e29-measurement.md), [`e29-finite-progress.md`](../e29-finite-progress.md), [`e29-update/README.md`](../e29-update/README.md), [`e29-gaussian/README.md`](../e29-gaussian/README.md)).

---

## Executive summary

Five separate E29 investigations have asked, from five different angles, *where the square in the Layer 1 mass curve comes from*. Together, they have established a decisive boundary:

- **Declarative measurement requirements plus Newton's laws do NOT force Gaussian errors or squared residuals.** Every proof of the square requires an irreducible Gaussian/Pythagorean measurement premise — and the project's own premise log already recorded on 31 October (`L13` / `T23` in [`definition/premises.md`](../../definition/premises.md)) that the Gaussian noise model is *stipulated, not forced*.
- **You do not need Gaussianity to have the Layer 1 architecture.** Once the sensor's actual error cost $\ell_i(e)$ is declared as an instrument input (Outcome 2 under [`TASK.md` §3](../../TASK.md#3-the-procedure-at-a-fork)), the entire classical Layer 1 state-function calculus — profiling out free per-trial motions, pooling independent trials additively, projecting onto derived queries by infimal convolution, exact correction-budget equivalence, and lossless future-winner reuse — runs **without assuming Gaussians at all**.
- **What Gaussianity actually buys is a clean list of four special bonuses**, chief among them **3-number (or 6-number) lossless Gram compression** and **unique closed-form fitted pushes**. Without Gaussianity, the lossless state carried from trial to trial genuinely *cannot* compress to a fixed finite tuple; you must carry the entire uncut evidence function $K(\theta)$ (or multiplicative likelihood function $L(\theta)$).

This document lays out the **Gaussian-free classical Layer 1 formulation**, proves with concrete worked examples why the squared formula is physically wrong for non-Gaussian sensors, maps the exact cut between Gaussian-free theorems and Gaussian-only bonuses, closes the E29 loop across all five squared-error investigations, draws a disciplined boundary on the structural parallel to quantum state functions, and confirms that **Stage B of the Path 2 Lean refactor does not need to be derailed** to accommodate this picture.

---

## 1. The Gaussian-free classical Layer 1 equation

In [`01_goals_and_path1_vs_path2.md`](01_goals_and_path1_vs_path2.md) and [`e29-path2-math.md`](../e29-path2-math.md), Layer 1 is already written as one universal rule parametrized by the apparatus's persistent parameters $\theta$ and per-trial compatible subspaces $S_i(\theta) \subseteq V_i$. To drop the Gaussian assumption, change **exactly one slot** at Stage 0:

- Instead of declaring only a covariance matrix $\Sigma_i$ (and stipulating a quadratic cost $e^\top \Sigma_i^{-1} e$), the apparatus declares the trial's actual **sensor error cost**

$$
\ell_i : V_i \to [0, \infty], \qquad \ell_i(0) = 0.
$$

If the instrument is specified probabilistically by a declared error density $p_i(e)$ with finite positive peak $p_i(0) = \sup_e p_i(e)$ (zero-bias mode at $e = 0$), the two descriptions are identical via the normalized log-likelihood dictionary

$$
\ell_i(e) := -2 \ln \frac{p_i(e)}{p_i(0)} \in [0, \infty] \qquad \Longleftrightarrow \qquad \tilde{p}_i(e) := \frac{p_i(e)}{p_i(0)} = e^{-\ell_i(e)/2} \in [0, 1],
$$

with $\ell_i(e) = +\infty$ wherever $p_i(e) = 0$ (strictly impossible sensor errors).

### The three universal Layer 1 rules

Given readings $z_1, \dots, z_N$ with declared compatible sets $S_i(\theta) \subseteq V_i$ (fixed by Newton's laws and the apparatus coupling — 1-body, independent 2-body, shared acceleration, Newton III opposite forces, or isolated collision) and declared error costs $\ell_i$, the entire Layer 1 engine is three lines — written identically in **additive cost (tropical min-plus)** form or **multiplicative likelihood (max-product)** form:

| Layer 1 step | Additive cost form ($K \in [0, \infty]$) | Multiplicative form ($L = e^{-K/2} \in [0, 1]$) |
| --- | --- | --- |
| **1. Single trial** (eliminate free per-trial motion $h \in S_i(\theta)$) | $\displaystyle K_i(\theta) = \inf_{h \in S_i(\theta)} \ell_i(z_i - h)$ | $\displaystyle L_i(\theta) = \sup_{h \in S_i(\theta)} \tilde{p}_i(z_i - h)$ |
| **2. Independent history** (pool trials at fixed persistent $\theta$) | $\displaystyle S_{\text{hist}}(\theta) = \sum_{i=1}^N K_i(\theta)$ | $\displaystyle L_{\text{hist}}(\theta) = \prod_{i=1}^N L_i(\theta)$ |
| **3. Composite / derived query** (only if future trials probe $M = g(\theta)$ alone) | $\displaystyle Q(M) = \inf_{g(\theta) = M} S_{\text{hist}}(\theta)$ | $\displaystyle L_Q(M) = \sup_{g(\theta) = M} L_{\text{hist}}(\theta)$ |

*(Optional declared-subspace floor: when a trial declares an ambient allowed signal space $W_i \supseteq S_i(\theta)$, one can still report $K_i(\theta) - \inf_{h \in W_i} \ell_i(z_i - h)$ as a nonnegative excess over the best $W_i$-fit on that record; Section 3 notes why this shift no longer equals an orthogonal Gaussian projection in general.)*

### Four physical sensor families plugging into the same equation (1-body case)

For one body of mass $m \in (0, \infty)$ with unrestricted acceleration $u \in E$ ($S_i(m) = \{(mu, u) : u \in E\}$), the same three lines immediately specialize to completely different — and physically exact — estimators depending on what sensor the lab actually has:

| Declared sensor family | Declared $\ell_i(e_F, e_a)$ | Single-trial Layer 1 cost $K_i(m)$ | Boundary values $K_i(0),\; K_i(\infty)$ |
| --- | --- | --- | --- |
| **1. Independent Gaussian** (variances $v_F, v_a$) | $\displaystyle \frac{\lVert e_F\rVert^2}{v_F} + \frac{\lVert e_a\rVert^2}{v_a}$ | $\displaystyle \frac{\lVert F_i - m a_i\rVert^2}{v_F + m^2 v_a}$ | $\displaystyle \frac{\lVert F_i\rVert^2}{v_F},\;\; \frac{\lVert a_i\rVert^2}{v_a}$ |
| **2. Hard-box / bounded digital meter** (tolerances $\delta_F, \delta_a$ in 1D) | $0$ if $|e_F| \le \delta_F$ and $|e_a| \le \delta_a$, else $+\infty$ | $0$ if $\exists u: |F_i - mu| \le \delta_F \wedge |a_i - u| \le \delta_a$, else $+\infty$ *(feasible interval of $m$)* | $0$ iff $|F_i| \le \delta_F$; $0$ iff $|a_i| \le \delta_a$ |
| **3. Laplace / $L^1$ sensor** (scales $\sigma_F, \sigma_a$) | $\displaystyle \frac{\lVert e_F\rVert}{\sigma_F} + \frac{\lVert e_a\rVert}{\sigma_a}$ *(Euclidean or 1D)* | $\displaystyle \frac{\lVert F_i - m a_i\rVert}{\max(\sigma_F,\; m \sigma_a)}$ | $\displaystyle \frac{\lVert F_i\rVert}{\sigma_F},\;\; \frac{\lVert a_i\rVert}{\sigma_a}$ |
| **4a. Isotropic 2D Cauchy** (scales $v_F, v_a$) | $\displaystyle 2\ln\!\left(1 + \frac{\lVert e_F\rVert^2}{v_F} + \frac{\lVert e_a\rVert^2}{v_a}\right)$ | $\displaystyle 2\ln\!\left(1 + \frac{\lVert F_i - m a_i\rVert^2}{v_F + m^2 v_a}\right)$ | $\displaystyle 2\ln\!\left(1+\frac{\lVert F_i\rVert^2}{v_F}\right),\;\; 2\ln\!\left(1+\frac{\lVert a_i\rVert^2}{v_a}\right)$ |
| **4b. Independent-channel Cauchy** (scales $\gamma_F, \gamma_a$ in 1D) | $\displaystyle 2\ln\!\left(1 + \frac{e_F^2}{\gamma_F^2}\right) + 2\ln\!\left(1 + \frac{e_a^2}{\gamma_a^2}\right)$ | $\displaystyle \min_{u \in \mathbb{R}}\!\left[2\ln\!\left(1 + \frac{(F_i - mu)^2}{\gamma_F^2}\right) + 2\ln\!\left(1 + \frac{(a_i - u)^2}{\gamma_a^2}\right)\right]$ | $\displaystyle 2\ln\!\left(1+\frac{F_i^2}{\gamma_F^2}\right),\;\; 2\ln\!\left(1+\frac{a_i^2}{\gamma_a^2}\right)$ |

**Verification of the Laplace formula.** For any $u \in E$, the triangle inequality gives

$$
\frac{\lVert F - mu\rVert}{\sigma_F} + \frac{\lVert a - u\rVert}{\sigma_a}
= \frac{\lVert F - mu\rVert}{\sigma_F} + \frac{\lVert mu - ma\rVert}{m\sigma_a}
\ge \frac{\lVert F - mu\rVert + \lVert mu - ma\rVert}{\max(\sigma_F, m\sigma_a)}
\ge \frac{\lVert F - ma\rVert}{\max(\sigma_F, m\sigma_a)},
$$

attained at $u = a$ when $\sigma_F \ge m\sigma_a$, at $u = F/m$ when $m\sigma_a \ge \sigma_F$, and at **every point on the line segment** between $a$ and $F/m$ when $\sigma_F = m\sigma_a$.

**Null-reading neutrality (`L20`) holds across all four families.** Whenever $z_i = 0$ and $0 \in S_i(\theta)$ (which holds for every Newtonian subspace $S_i(\theta)$), $\ell_i \ge 0$ and $\ell_i(0) = 0$ immediately force $K_i(\theta) = 0$ identically — Gaussian, hard-box, Laplace, and Cauchy alike.

---

## 2. Why the squared equation is physically wrong when sensors are not Gaussian

It is tempting to ask: *if the squared formula is so clean, couldn't we still keep it as the universal definition of mass even when the sensors are non-Gaussian?* Three concrete examples show why the answer is **no**: using the Gaussian formula on non-Gaussian sensors produces answers that directly contradict what the instrument actually measured.

### Example A · Hard-box digital meter (feasible-set intersection, not squared averaging)

Suppose a digital force meter and digital accelerometer have guaranteed hard rounding bounds $\delta_F = 0.5$ and $\delta_a = 0.5$ (every error outside $[-0.5, 0.5]$ is strictly impossible).

- **Trial 1:** $F_1 = 10$, $a_1 = 2$. Then $F_1^* \in [9.5, 10.5]$ and $a_1^* \in [1.5, 2.5]$, so every mass in $[9.5/2.5,\; 10.5/1.5] = [3.8,\; 7.0]$ explains the data with **zero** contradiction ($K_1(m) = 0$), and every mass outside $[3.8,\; 7.0]$ is **strictly impossible** ($K_1(m) = +\infty$).
- **Trial 2:** $F_2 = 12$, $a_2 = 3$. Then $m \in [11.5/3.5,\; 12.5/2.5] = [23/7,\; 5.0] \approx [3.286,\; 5.0]$.
- **Exact Layer 1 history ($K_1 + K_2$):** adding $0$ and $+\infty$ is **exact set intersection**, giving $K(m) = 0$ on $[3.8,\; 5.0]$ and $+\infty$ outside.
- **What the Gaussian formula does instead:** with equal variances, $K_2(m) = \big((10 - 2m)^2 + (12 - 3m)^2\big)/(1 + m^2)$ is finite everywhere (claiming $m = 10$ is merely unlikely rather than impossible), singles out a strict winner $m^* \approx 4.355$ inside $[3.8, 5.0]$ even though every mass in $[3.8, 5.0]$ is equally allowed by the declared meter tolerances, and smooths over a third reading $F_3 = 12 \pm 0.5,\; a_3 = 5 \pm 0.5$ ($m \in [2.091, 2.778]$) instead of reporting $K(m) \equiv +\infty$ (exact contradiction of the declared box bounds).

### Example B · Glitchy / heavy-tailed Cauchy sensor (outlier immunity vs. quadratic hijacking)

Suppose an experiment has unit error scales ($\sigma_F = \sigma_a = \gamma_F = \gamma_a = 1$) and produces **9 clean high-SNR readings** at $(F, a) = (20, 10)$ (each a $10\sigma$ push consistent with $m = 2$) plus **1 sensor glitch** at $(1000, 1)$:

| Declared sensor model | Global best mass $m^*$ | Cost at $m^*$ | Cost at true $m = 2$ | Cost at glitch $m = 1000$ |
| --- | ---: | ---: | ---: | ---: |
| **Gaussian $K_2$** | **$358.11$** *(hijacked)* | $893.18$ | $199{,}200.80$ | $896.40$ |
| **Isotropic 2D Cauchy** | **$2.0022$** | $24.40$ | $24.40$ | $83.00$ |
| **Independent-channel Cauchy** | **$2.0028$** | $24.85$ | $24.85$ | $83.00$ |

Under the Gaussian formula, a single glitch drags the best mass from $2$ to **$358.11$** and penalizes the true mass $m = 2$ by $\Delta K_2 \approx 198{,}308$ — because the Gaussian model declares a $1000\sigma$ error to be overwhelmingly less plausible than nine simultaneous $10\sigma$ errors. Under either Cauchy model, the exact same Layer 1 machine $S_{\text{hist}}(m) = \sum_i \inf_u \ell_i(F_i - mu, a_i - u)$ recognizes that one meter glitched and stays locked at **$m^* \approx 2.002$**.

*(Note also the behavior of independent-channel Cauchy on a **single** discordant reading: at $(F, a) = (10, 0)$ with $\gamma_F = \gamma_a = 1$ and $m = 1$, the Gaussian compromise $u_* = 5$ is a **local maximum** of $\ell(10 - u, -u) = 2\ln(1+(10-u)^2) + 2\ln(1+u^2)$ with value $4\ln 26 \approx 13.032$. The two true global minima sit at $u = 5 \pm 2\sqrt{6} \approx 0.101$ and $9.899$, both giving exact cost $4\ln 10 \approx 9.210$. When two heavy-tailed meters disagree by $10\gamma$, the cheapest compatible reality is that **one** meter glitched — not that both glitched halfway.)*

### Example C · Laplace / $L^1$ sensor (non-unique fit and failure of additive batch decomposition)

With a Laplace sensor ($\ell(e_F, e_a) = |e_F| + |e_a|$):

1. **No unique fitted push $u_*$:** at $m = 1$ on $(F, a) = (4, 0)$, every $u \in [0, 4]$ achieves the exact same minimum cost $|4 - u| + |0 - u| = 4$. The common unique fitted push assumed by [`Stage A` §3](../e29-path2-math.md#3-why-the-comparison-forces-the-cost) fails.
2. **Batch updates cannot read only the previous fit and precision:** even on 1D repeated gauges measuring one scalar $u$, the two batches $A = (0, 2)$ and $B = (1, 1)$ both have median fit $\hat{u} = 1$ and equal total precision $2$. Yet adding one new reading $z = 4$ gives median $2$ (cost increment $2$) on $A + 4 = (0, 2, 4)$, versus median $1$ (cost increment $3$) on $B + 4 = (1, 1, 4)$. The memory rule in [`e29-update/README.md`](../e29-update/README.md) is strictly a Gaussian property, not a general property of incremental estimation.

**Lesson under `TASK.md` §3:** The error law $\ell_i$ cannot be deduced from raw readings or pure declarative logic — different real instruments physically obey different $\ell_i$. Sorting $\ell_i$ into **Bin 3 (Declared Input)** is not a dodge; it is the exact same move as making the branch an input to $\log$ or $\Sigma_i$ an input to `mass_estimator`.

---

## 3. The clean cut: what survives without Gaussians vs. what Gaussianity buys

Separating the declared error cost $\ell_i$ from the Layer 1 architecture makes every theorem's true home unmistakable.

### Part A · Completely Gaussian-free (forced by Declarative + Newton + arbitrary declared $\ell_i \ge 0$ with $\ell_i(0) = 0$)

| Component | Status without Gaussians | Exact technical requirement on $\ell_i$ |
| --- | --- | --- |
| **Why $F = ma$ cannot stay a sharp formula** (Mode-3 obstruction, predictive reconciliation dilemma, $(0,0)$ density contradiction, no `undefined`) | **Unchanged** | Any sensor with nonzero error ambiguity |
| **All 5 Newtonian constraint graphs $S_i(\theta)$** (1-body, 2 independent bodies, shared acceleration, Newton III opposite forces, isolated collision), positivity on $[0, \infty]$, physical composition maps $g$ ($x+y$, $(x^{-1}+y^{-1})^{-1}$), channel-swap duality, non-separable coupled surfaces $S(x,y)$, ratio-only collisions | **Unchanged** | None (100% Bin 2 — Newton + apparatus graph) |
| **Layer 1 / Layer 2 split** (`R-2026-11-30-1`: lossless internal state function vs. lossy human-facing readout) | **Unchanged** (and *sharpened*: without Gaussians the state function cannot even be compressed to a small tuple) | None |
| **Additive independent history pooling** $S_{\text{hist}} = \sum_i K_i$ (Stage A §4.1 `Core/History`; `L25`, Aczél / `T83`) | **Unchanged** | $\ell_i(0) = 0$, independent trials, empty history $= 0$ |
| **Null-reading neutrality** (`L20`: $z_i = 0 \implies K_i(\theta) \equiv 0$) | **Unchanged** | $\ell_i \ge 0$, $\ell_i(0) = 0$, $0 \in S_i(\theta)$ |
| **Exact correction-budget equivalence** (`PreservesBudgets ↔ profile`, Stage A §4.3 `Core/Feasibility`) | **Unchanged** | Strict budget (`< B`): *none*. Closed budget (`≤ B`): attainment of row and fibre infima (e.g. lower semicontinuous & coercive $\ell_i$ — **no uniqueness of fit needed**, so Laplace, Cauchy, and hard-box all pass) |
| **Associativity & commutativity of infimal convolution, and exact-data sharpening** (`Sharpens.compose`, Stage A §§4.4, 5.4 `Core/Profiling`) | **Unchanged** | Nonnegative $\ell_i$, $\ell_i(0) = 0$, uniform exclusion away from truth |
| **Lossless future-winner recovery** (`winner_determines_rise`, Stage A §§5.1–5.3 `Core/Winners`) | **Unchanged** | Compact target, **closed sublevels** of $K$ (even hard-box $\{0, +\infty\}$ indicators satisfy this — continuity is stronger than needed, as [Stage A §6](../e29-path2-math.md#6-assumption-audit) already notes), and a separating continuous probe family of arbitrary strengths |

### Part B · Strictly Gaussian-only bonuses (unlocked only when declaring $\ell_i(e) = e^\top \Sigma_i^{-1} e$)

| Bonus | What Gaussianity gives | What happens for non-Gaussian $\ell_i$ |
| --- | --- | --- |
| **1. Finite-dimensional lossless Gram compression** | On a fixed isotropic instrument, the entire history $K(m)$ compresses losslessly to **3 Gram numbers** ($\sum \lVert F_i\rVert^2, \sum F_i\cdot a_i, \sum \lVert a_i\rVert^2$) for 1 body and **6 numbers** for coupled 2-body, for *any* $N$. | **Lost in general** (Pitman–Koopman–Darmois): Cauchy produces a sum of $N$ logarithms whose local minima and rational degree grow with $N$; Laplace accumulates $N$ distinct breakpoints $F_i/a_i$; higher-dimensional hard-box intersections grow unboundedly in polytope vertices *(1D hard-box intervals are a special exception compressing to 2 endpoints `[L, U]`)*. Without Gaussians, **the lossless state is the entire uncut function $K(\theta)$**. |
| **2. Unique closed-form fit $u_*$ and single-trial reveal/batch-collapse uniqueness** | Linear normal equations, unique $u_* = (m v_a F + v_F a)/(v_F + m^2 v_a)$, exact ratio $\lVert F-ma\rVert^2/(v_F + m^2 v_a)$, and the exact equivalences in `MultiSensors`, `e29-update`, and `e29-gaussian`. | Fit $u_*$ may be **non-unique** (Laplace at $m = \sigma_F/\sigma_a$; independent Cauchy double-well $5 \pm 2\sqrt{6}$) or lack a closed-form algebraic expression. |
| **3. Pythagorean subspace floor projection** | For $S \le W$, $\lVert z - h\rVert_M^2 = \lVert z - \Pi_W z\rVert_M^2 + \lVert \Pi_W z - h\rVert_M^2$ holds identically for all $h \in S$: orthogonal and in-plane noise decouple both algebraically and statistically. | By Herschel–Maxwell, rotated orthogonal noise components do **not** decouple independently for non-Gaussian distributions. Subtracting $\inf_{h \in W} \ell(z-h)$ remains a valid constant shift on a fixed record, not an orthogonal projection. |
| **4. Exact finite-sample push-free Layer-2 conditional coverage (`ours37e` / `T89`)** | Gaussian $U \perp V$ independence (Kac–Bernstein) lets Layer 2 condition on the push statistic and achieve exact finite-sample coverage across every unknown true push $u_i$. | For Laplace or Cauchy, residual and fitted push remain statistically coupled; Layer 2 requires asymptotic (Wilks), Monte Carlo, or worst-case nuisance calibration. *(Exception: hard-box sensors trivially give **exact 100% push-free coverage** by set intersection alone, with no Layer-2 calibration needed.)* |

---

## 4. Closing the E29 loop: what all five squared-error investigations actually proved

Viewed through the Gaussian-free lens, E29's five separate investigations were **not going in circles**. They were proving — from five independent operational angles — the exact boundary between Bin 1 (declarative logic) and Bin 3 (declaring a Gaussian instrument):

| E29 investigation | Irreducible Gaussian / quadratic premise it uses | What survives if you drop that premise (shown in E29) |
| --- | --- | --- |
| **A. [Stage A (`e29-path2-math.md` §§1–3)](../e29-path2-math.md)** | Quadratic conditional last charge + existence of one common fitted proposal across spanning blocks (`MultiSensors`). | Separate proposals fail (§2.2); arbitrary $\ell_i$ keeps §§4–5 intact. |
| **B. [`e29-measurement.md` §§2, 6, 8](../e29-measurement.md)** | Worst standardized linear miss + agreeing-remainder neutrality (an independent agreeing observation may be set aside without changing score differences). | Without it, `L1`, `L13`, `L18`, and declarative replay still admit the $L^4$ rival $K_4(m) = (F - ma)^4/(1 + m^{4/3})^3$ (changes winners) and $\sqrt{\sum K_i^2}$ across histories (§6). |
| **C. [`e29-finite-progress.md`](../e29-finite-progress.md)** | Gudder–Strawther orthogonal monotonicity ($\to$ ranking) and orthogonal additivity ($\to$ numerical square). | Without orthogonal additivity, the numerical scale remains open (§5). |
| **D. [`e29-update/README.md`](../e29-update/README.md) & [`E29/Update.lean`](https://github.com/canvalidk/VD-mass-estimator-lean/blob/67c71fe/E29/Update.lean)** | 4-gauge additive batch decomposition: prior fit and calibration alone determine both the next fit and the cost increment (`C(AB) = C(A) + C(B) + C(A₀B₀)`). | Fails for Laplace (`(0,2)+4` vs `(1,1)+4`) and Cauchy; `Rival` in `E29/Update.lean` shows ordinary updating can change the winning mass. |
| **E. [`e29-gaussian/README.md`](../e29-gaussian/README.md) & [`E29/Gaussian/`](https://github.com/canvalidk/VD-mass-estimator-lean/tree/67c71fe/E29/Gaussian)** | Score **differences** (not merely winners) must survive Gaussian sufficient-statistic reduction (3-4-5 triangle) or repeated-gauge averaging when gauges disagree. | Asking only for rankings still admits $f(r) = r^4$, $J(s,t) = (\sqrt{s}+\sqrt{t})^2$, which preserves every winner while distorting score gaps ($12 \to 4$ on $(1, -1)$) (§7). |

### The two directions of batching: why "combining $K$s" never forces the square, while "collapsing back into one reading" almost does

A natural follow-up question in our E29 discussion was: *we already know we want batching to work — we can combine readings into $K$s and combine $K$s across batches. Doesn't batching itself force the square?* Separating the **two directions** of batching settles this permanently:

1. **Direction 1 · Batching forward across $K$s (`K(A ++ B) = K(A) ⊕ K(B)`):**  
   Associative, commutative combination of independent blocks with $0/0$ as identity forces pointwise addition $\sum_i \tilde{k}_i(\theta)$ up to a single monotone relabeling of the total score (Aczél / `L25` / `T83`). Crucially, **Direction 1 never constrains the single-trial function $K_i$**: Gaussian, hard-box, Laplace, Cauchy, $L^4$, and `Rival` *all* satisfy Direction 1.
2. **Direction 2 · Collapsing a batch of readings backward into ONE synthetic reading on the same instrument:**  
   Ask whether any finite batch of readings on a fixed isotropic 3D instrument can always be compressed back into a single synthetic 3D reading $(F_{\text{syn}}, a_{\text{syn}})$ producing the *exact same* curve $K(m)$ for all $m$:
   - **Kills Cauchy:** a sum of $N$ logarithms $\sum_{i=1}^N 2\ln(1 + \text{quad}_i)$ has numerator/denominator rational degree growing as $2N$ and multiple local minima — no single synthetic reading can match it.
   - **Kills Laplace:** breakpoints $F_i/a_i$ accumulate with $N$.
   - **Kills $L^4$:** take two unit readings $(1, 0)$ and $(0, 1)$. Their summed numerator is $1 + m^4$. Any single 3D synthetic reading $(F_{\text{syn}}, a_{\text{syn}})$ has fourth-power numerator $\lVert F_{\text{syn}} - m a_{\text{syn}}\rVert^4 = (A - 2Cm + Bm^2)^2$ with $A, B \ge 0$. Matching $1 + m^4$ forces $A = B = 1$, leaving an $m^2$ coefficient of $2AB + 4C^2 = 2 + 4C^2 \ge 2 \neq 0$. Impossible.
   - **Leaves quadratic numerators $\lVert F - ma\rVert^2 / w(m)$ — with one subtle denominator loophole:** any sum of nonnegative quadratics $\sum_i \lVert F_i - m a_i\rVert^2 = A - 2Cm + Bm^2$ ($AB \ge C^2$) *can* be realized by one 2D/3D synthetic pair $(F_{\text{syn}}, a_{\text{syn}})$. Yet even that allows a non-Gaussian denominator such as
     $$
     K_{\text{weird}}(m) = \frac{\lVert F - ma\rVert^2}{\sqrt{v_F^2 + m^4 v_a^2}},
     $$
     which compresses losslessly to the exact same 3 Gram numbers and collapses every 3D batch to one synthetic reading! What finally kills $K_{\text{weird}}$ and locks the denominator to $v_F + m^2 v_a$ is **symmetric orthogonal axis-noise flatness**: two equal-precision unit-scale orthogonal glitches $(1, 0) + (0, 1)$ (pure force error of $1\sigma$ plus pure acceleration error of $1\sigma$) must give a flat curve across masses — $(1 + m^2)/(1 + m^2) \equiv 1$, whereas $K_{\text{weird}}$ peaks at $m = 1$ with value $\sqrt{2} \neq 1$.

**Bottom line for E29:** The square is *not* missing a hidden purely declarative proof. It is the exact operational signature of **declaring a Gaussian instrument** (specifically: finite-dimensional batch collapse + orthogonal axis-noise flatness, or equivalently any of Packages A–E). Once that is stated openly, the search for a "Gaussian-free derivation of $K_2$" is closed, and E29's investigations stand as a clean reference catalog of what the Gaussian declaration operationally commits you to.

---

## 5. The structural parallel to quantum state functions — carefully scoped

In the multiplicative form from Section 1, every classical Layer 1 trial acts as a pointwise filter updating a nonnegative evidence function over candidate configurations $\theta$:

$$
L_{\text{after}}(\theta) = L_i(\theta)\, L_{\text{before}}(\theta), \qquad L_i(\theta) = \sup_{h \in S_i(\theta)} \tilde{p}_i(z_i - h) = e^{-K_i(\theta)/2}.
$$

Compare this to a quantum measurement (Kraus) update on a state vector,

$$
|\psi_{\text{after}}\rangle \propto M_z\, |\psi_{\text{before}}\rangle,
$$

where for a weak Gaussian position measurement, $M_z(x) \propto \exp\!\big(-(z - x)^2/(4\sigma^2)\big)$ literally places the exact Gaussian squared residual in the exponent of $|\psi|^2$ — while quantum mechanics as a whole does **not** assume Gaussian measurement operators $M_z$ at all (projective sharp measurements, non-Gaussian POVMs, and general Kraus operators all act on the same state-function carrier $|\psi\rangle$).

That explains Can's observation during this discussion: **the need for a lossless state function ("wave-function-shaped" carrier) already appears inside classical empirical mechanics, without assuming Gaussians** — and once non-Gaussian sensors are admitted, that state function cannot even be hidden behind 3 Gram numbers.

At the same time, intellectual honesty requires drawing a **hard line between two completely separate jumps**, so we never overclaim that classical Layer 1 derives quantum mechanics:

| Feature | **Jump 1 · Classical empirical VD (Layer 1 — Gaussian-free)** | **Jump 2 · Quantum mechanics (NOT in classical Layer 1)** |
| --- | --- | --- |
| **Lossless state carrier** | Real nonnegative function $L(\theta) \in [0, 1]$ (equivalently tropical cost $K(\theta) \in [0, \infty]$) over candidate parameters $\theta$; irreducible once non-Gaussian sensors are allowed. | Complex-valued amplitude $\psi(x) \in \mathbb{C}$ in a Hilbert space. |
| **Coupled multi-body state** | Non-separable joint surface $S(x, y)$ that cannot factor into $A(x) + B(y)$ (shared acceleration, Newton III) — classical epistemic correlation. | Entangled state vectors violating Bell inequalities (cannot be simulated by any local hidden-variable model). |
| **Combining sequential measurements** | **Commutative** pointwise multiplication $L_1 L_2 = L_2 L_1$ (additive cost $K_1 + K_2$, `L25`); no cancellation. | **Non-commuting** operators ($M_{z_2} M_{z_1} \neq M_{z_1} M_{z_2}$); order of measurement physically matters. |
| **Combining alternative histories** | **Tropical / max-product** ($\inf_h \ell$, or $\sup_h \tilde{p}$): strictly monotone, never cancels. | **Linear complex superposition** ($\sum_h \psi_h$): **destructive interference** can cancel two positive-probability paths to zero. |
| **Role of the $L^2$ square** | Optional **instrument noise exponent** (Bin 3 Gaussian declaration); completely droppable for hard-box, Laplace, or Cauchy sensors. | Structural **Born-rule norm** $|\psi|^2$ mapping complex amplitudes to probabilities — independent of whether any sensor's noise is Gaussian. |
| **Readout** | Lossy Layer 2 interval/point quote applied on top of lossless Layer 1 state (`R-2026-11-30-1`). | Born-rule measurement outcome + state update. |

**Takeaway:** Jump 1 is already a genuine discovery of this project — an empirical declarative theory of mechanics cannot pass bare numbers from law to law and remain lossless; it must pass **evidence functions over configuration spaces**, and this structural fact is completely independent of Gaussianity. Jump 2 (complex phases, non-commutativity, destructive interference, Born rule, Bell nonlocality) is genuinely new physics that classical Layer 1 does *not* touch.

---

## 6. Impact on Path 2 Stage A / Stage B (`VD-mass-estimator-lean`)

Does recognizing the Gaussian-free architecture require rewriting [Stage A (`e29-path2-math.md`)](../e29-path2-math.md) or stalling **Stage B** (the Path 2 Lean refactor)?

**No.** Path 2's architecture **already** draws the exact boundary cleanly:

1. **Modules in Stage A / Stage B that are already 100% Gaussian-free:**
   - `Core/History` (Stage A §4.1: empty zero + incremental reveal $\implies$ additive order-free pooling + $0$-neutrality),
   - `Core/Feasibility` (Stage A §4.3: `PreservesBudgets ↔ profile`),
   - `Core/Profiling` (Stage A §§4.4, 5.4: associative/commutative infimal convolution + `Sharpens.compose`),
   - `Core/Winners` (Stage A §§5.1–5.3: closed-sublevel winner recovery on compact spaces).
   None of these four engines uses a single quadratic identity.
2. **Modules in Stage A / Stage B that cleanly quarantine the declared Gaussian specialization:**
   - `Core/Precision` (Stage A §1: quadratic precision metric, normal equations, orthogonal floor),
   - `Core/MultiSensors` (Stage A §§2–3: $k$-block reveal uniqueness with a common fit),
   - The 3-number / 6-number Gram-compression theorems in Part II.
3. **Clean Phase 2 extension (after Stage B passes `leanchecker`):**
   If we later want a machine-checked non-Gaussian companion module in `VD-mass-estimator-lean` (without touching any Stage B proof), it is a small additive layer:
   - Define `Core/ErrorCost.lean` with `profileCost (ℓ : V → ℝ≥0∞) (S : Set V) (z : V) := ⨅ h ∈ S, ℓ (z - h)`,
   - Prove `0/0` neutrality ($\ell(0) = 0 \wedge 0 \in S \implies \text{profileCost} = 0$),
   - Plug directly into the existing `Core/History`, `Core/Feasibility`, `Core/Profiling`, and `Core/Winners` theorems,
   - Instantiate on **hard-box** (feasible-interval intersection), **Laplace** (closed-form $\lVert F - ma\rVert / \max(\sigma_F, m\sigma_a)$ + non-unique fit witness), and **Cauchy** (robustness + single-trial double-well witness), recovering `Core/Precision` as the quadratic special case.
4. **Clean Stage C (English narrative) payoff:**
   The narrative retelling can now make a much stronger, cleaner, and completely bulletproof claim:
   - **Declarative requirements + Newton** force the entire lossless **Layer 1 state-function architecture** (profiling over unobserved motions, additive pooling across independent trials, infimal convolution for queries, non-separable joint surfaces for coupled bodies, and lossless reuse) — **without assuming Gaussian errors**.
   - **Declaring a Gaussian instrument** (`Bin 3`, `L13` / `T23`) is an explicit, honest specification of the sensor's error law — whose exact operational equivalents E29 mapped — and what it specifically purchases is **finite-dimensional Gram compression**, **unique closed-form fitted pushes**, **Pythagorean floor projection**, and **exact finite-sample push-free Layer 2 coverage**.
