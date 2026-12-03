# Implementing Inertial Mass from Noisy 3D Vectors: Definition Order, Central Claim, Literature Audit, and Benchmark

**Date:** 2026-12-03 (Antigravity, at Can's request; not yet checked by Claude).
**Scope:** Self-contained foundational framing, mathematical summary, literature audit, and computational-physics benchmark for the `ours37e` probe ([`../met/ours37e.py`](../met/ours37e.py), with numerical hardening harvested from `explore/e24-ours37e-speed`). Note that `ours37e` is a **probe**, not the living definition (`definition/equation.md` remains at `ours33`).

---

## 1. The Core Problem: Why Definition Order Breaks the Classic `m = F/a` Story

Informal physics leaves the order of definitions ambiguous. In one textbook presentation, $m = F/a$ is the "definition" and $p = mv$ is a "theorem"; in another, the roles reverse; and within Newton's second law alone,

$$\mathbf{F} = m\mathbf{a}, \qquad m \in (0, \infty),$$

is treated as an unordered relation that works interchangeably in all three directions. That informal attitude treats choosing a definition order like **iterating over an unordered set**: you must pick *some* order when writing things down, and the assumption is that the order won't matter.

In a purely symbolic axiomatization (e.g., McKinsey, Sugar & Suppes 1953), that ambiguity can be sidestepped by leaving $m$ as an **uninterpreted primitive** and writing $\mathbf{F} = m\mathbf{a}$ purely as a constraint. The problem appears the moment you demand an **empirically executable implementation** of the theory — an acyclic dependency order in which downstream quantities are actually computed from upstream physical channels.

No single premise creates a contradiction on its own. The contradiction arises **only when five links are chained together**:

1. **Three-way operational totality:** Requiring $\mathbf{F} = m\mathbf{a}$ ($m \in (0, \infty)$) to support all three operations on the same quantities — $(m, \mathbf{a}) \mapsto \mathbf{F}$, $(\mathbf{F}, m) \mapsto \mathbf{a}$, and $(\mathbf{F}, \mathbf{a}) \mapsto m$ — forces an explicit acyclic dependency order.
2. **Independent upstream channels (no upstream alignment):** For $(m, \mathbf{a}) \mapsto \mathbf{F}$ and $(\mathbf{F}, m) \mapsto \mathbf{a}$ to execute without circularity, `Force` and `Acceleration` must be determined independently of each other ([`why_reconciliation_cannot_be_upstream_of_E10.md`](vd-docs-context/why_reconciliation_cannot_be_upstream_of_E10.md)). Neither upstream channel can pre-reconcile its vector to align with the other without presupposing its own output.
3. **The `Mass` interface must accept noisy, unaligned 3D vectors:** Because `Force` and `Acceleration` arrive from independent empirical channels with nonzero instrument uncertainties $\Sigma_i$, the actual values handed downstream to `Mass` are noisy 3D pairs $(\widetilde{\mathbf{F}}_i, \widetilde{\mathbf{a}}_i, \Sigma_i)$ that are generically never codirectional. Handling unaligned noisy vectors must therefore live *inside* the implemented definition of mass, not in an optional "experimental error" wrapper outside it.
4. **Massive bodies can stay still ($\mathbf{a} = \mathbf{0}$ vs. $m > 0$):** Strict positivity $m \in (0, \infty)$ legitimately excludes $m = 0$, which makes both `Force(m, a) = m a` and `Acceleration(F, m) = F / m` total algebraic operations ([`type_theoretic_analysis_newton_II_mass_recovery_d2.md`](vd-docs-context/type_theoretic_analysis_newton_II_mass_recovery_d2.md)). We **cannot** make the same exclusion for $\mathbf{a}$, because massive bodies can sit at rest or coast at constant velocity ($\mathbf{a} = \mathbf{0}$, $\mathbf{F} = \mathbf{0}$) — and `Mass` cannot simply return `"undefined"` there without contradicting independent determinations of the same body or breaking every downstream equation using $m$ ([`why_mass_cannot_be_undefined_2026-09-29.md`](vd-docs-context/why_mass_cannot_be_undefined_2026-09-29.md)).
5. **Therefore the classic $m = \mathbf{F}/\mathbf{a}$ story does not follow:** Unlike iterating over an unordered set, **definition order matters fundamentally**. `(m, a) -> F` and `(F, m) -> a` are total algebraic maps; `(F, a) -> m` cannot even be implemented as an algebraic quotient. Nor does swapping to another law in the bag escape the wall: $m = \mathbf{p}/\mathbf{v}$ hits $\mathbf{v} = \mathbf{0}$ with unaligned 3D vectors, Mach's collision ratio $m_1/m_2 = |\mathbf{a}_2|/|\mathbf{a}_1|$ hits weak collisions $\mathbf{a}_1 \to \mathbf{0}$, and Ohm's, Hooke's, and Fourier's laws hit zero current, equilibrium displacement, or zero thermal gradient.

**Interface vs. calibration contract (and why Fieller / Gleser–Hwang enters directly).** Keeping the **implemented interface** distinct from its **correctness specification** eliminates any tension with latent parameters. The implemented `Mass` function consumes *only* the noisy, unaligned upstream channel outputs $\{(\widetilde{\mathbf{F}}_i, \widetilde{\mathbf{a}}_i, \Sigma_i)\}$ — relocating the `0/0` singularity from a real physical state ($\mathbf{a} = \mathbf{0}$, a resting book) to an unphysical idealization ($\Sigma = 0$; [`why_the_estimator_is_the_definition.md`](vd-docs-context/why_the_estimator_is_the_definition.md)). The idealized law $\mathbf{F}_i^* = m_{\mathrm{true}}\mathbf{a}_i^*$ enters as the **calibration contract** selecting which function on those inputs is valid: across every $m_{\mathrm{true}} \in (0, \infty)$ and every true acceleration $\mathbf{a}_i^* \in \mathbb{R}^3$ (explicitly including $\mathbf{a}_i^* = \mathbf{0}$), the returned set must cover $m_{\mathrm{true}}$ at exact `95%` and recover $m = |\mathbf{F}|/|\mathbf{a}|$ in the aligned, $\mathbf{a}^* \neq \mathbf{0}$, zero-noise limit. Because $\mathbf{a}^* = \mathbf{0}$ cannot be excluded from that contract, Fieller's (1954) and Gleser & Hwang's (1987) impossibility of uniform finite confidence intervals follows immediately.

---

## 2. The Central Claim and Mathematical Isomorphism

Hold Newton's second law strictly true ($\mathbf{F}_i^{\mathrm{true}} = m\,\mathbf{a}_i^{\mathrm{true}}$ for a strictly positive physical mass $m \in (0, \infty)$), allow **arbitrary true accelerations** $\mathbf{a}_i^{\mathrm{true}} \in \mathbb{R}^3$ (explicitly including rest $\mathbf{a}_i^{\mathrm{true}} = \mathbf{0}$ and arbitrarily gentle pushes), and take the declared Gaussian error covariances $\Sigma_i$ as given. Require a mass recovery procedure that:

1. **Needs no arbitrary prior** $\pi(m)$ and no population model forbidding or weighting $\mathbf{a}_i^{\mathrm{true}} = \mathbf{0}$;
2. **Respects the physical symmetries** — force/acceleration unit scaling (`L3`), 3D frame rotations with covariance (`L16`), force–acceleration swap $\mathbf{F} \leftrightarrow \mathbf{a},\; m \leftrightarrow 1/m$ (`L4`), and measurement-order independence (`L25`);
3. **Is type-safe (no regime switching):** one unified rule across resting ($\mathbf{a} = \mathbf{0}$), weak-push, misaligned, and strong-push regimes, with no `max(cut1, cut2)` floor patch or data-dependent branch between "finite interval" and "undefined";
4. **Meets exact finite-sample coverage on the true mass (`R-2026-12-02-3`–`-5`):** under errors drawn from $\Sigma_i$ at any true mass $m \in (0, \infty)$ and **any** true accelerations $\mathbf{a}_i^{\mathrm{true}} \in \mathbb{R}^3$ (including $\mathbf{a}_i^{\mathrm{true}} = \mathbf{0}$), the returned subset of $(0, \infty)$ contains the **true mass** in **exact** $1 - \alpha$ (`95%`) of series — neither under-covering nor over-covering — while staying as narrow as possible when acceleration is well resolved.

**Central structural finding.** Because $\mathbf{a} = \mathbf{0}$ cannot be excluded, the output cannot be a point or an always-finite confidence interval on $(0, \infty)$: near rest, the compatibility set *must* be able to widen to the entire positive ray $(0, \infty)$ (or unbounded rays $(m_{\mathrm{lo}}, \infty)$ and $(0, m_{\mathrm{hi}})$). Under these requirements, noisy 3D vector mass recovery maps **isomorphically** to weak-instrument inference in econometrics and splits into **two layers**:

- **The cross-disciplinary isomorphism:** On any common $2 \times 2$ noise covariance across $N$ 3D readings (isotropic or spatially anisotropic), spatial whitening yields $n = 3N$ scalar pairs $(f_j, a_j)$ with common $2 \times 2$ error covariance $\Omega$ and unrestricted true components $a_j^{\mathrm{true}} \in \mathbb{R}$ (including $a_j^{\mathrm{true}} = 0$). This is **symbol-for-symbol identical** to a linear functional errors-in-variables relationship (Anderson 1984) and to Moreira's (2003) $k$-instrument linear IV model with $k = 3N$ (already overidentified at $N = 1$), restricted to the **physical positive ray** $m \in (0, \infty)$ (compactified to $[0, \infty]$ only for infima and open-set boundary limits). Heterogeneous covariances $\Sigma_i$ across readings map directly to the general Gaussian conditional quasi-likelihood ratio (QLR) setting of Andrews & Mikusheva (2016) and Moreira & Moreira (2019).
- **Layer 1 (Lossless evidence):** the whitened Newtonian profile negative log-likelihood curve $K(m)$ on $(0, \infty)$ (with continuous limits at $0^+$ and $\infty$) — an additive commutative monoid across independent readings of one body that composes independent bodies without priors via profile-likelihood infimal convolution ($M = m_1 + m_2$) and its exact $\mathbf{F} \leftrightarrow \mathbf{a}$ swap dual ($1/M = 1/m_1 + 1/m_2$).
- **Layer 2 (Exact reporting cut, one body):** the **positive-ray conditional likelihood-ratio (CLR) compatibility set** ([`../met/ours37e.py`](../met/ours37e.py), [`../met/ours37e_clr.py`](../met/ours37e_clr.py), [`../met/ours37e_evidence.py`](../met/ours37e_evidence.py)), calibrated on the truncated correlated arc $\theta_{\mathrm{arc}} = \arccos(-\rho) \in (0, \pi)$ corresponding to $m \in (0, \infty)$.

---

## 3. Why Standard Physics and Metrology Workarounds Fail

| Approach | What it does | Why it fails |
| --- | --- | --- |
| **GUM propagation / TLS Wald** | $\hat{m} \pm 1.96\,\mathrm{SE}$ | Collapses at rest ($\mathbf{a} = \mathbf{0}$) and weak push (down to `59%` at $N=10$ isotropic and `39%` at $\rho = -0.8$); breaks completely past `90°` misalignment. Already flagged for a single scalar ratio in *Metrologia* by Hannig, Wang & Iyer (2003). |
| **Fixed profile-$\chi^2$ cut** | $K(m) - k \le \chi^2_{1,\,0.95} = 3.841$ | Collapses at rest ($\mathbf{a} = \mathbf{0}$): `46%` coverage on $N=10$ 3D readings ([`../definition/theorems/T88.md`](../definition/theorems/T88.md)). |
| **PDG / CODATA Birge inflation** | $K(m) - k \le 3.841\,\max(1, R_B^2)$ | **Both** under-covers severely at rest (`47%` at $N=10$) **and** over-covers at strong signal (`~96–97%`) under known $\Sigma_i$. |
| **Bayesian posterior + finite CI** | $\pi(m)\exp(-K(m)/2)$ | Requires an unforced prior $\pi(m)$; no always-finite interval can maintain uniform coverage as $\mathbf{a} \to \mathbf{0}$ (Fieller 1954; Gleser & Hwang 1987; [`../definition/theorems/T80.md`](../definition/theorems/T80.md)). |
| **Birge/Student + floor switch (`ours37c`)** | $K(m) - k \le \max\{q/w,\; u k + b k^2/(\ell - k)\}$ | Strictly **over-covers** everywhere (`96–100%`) and keeps 2.5–4× wider arcs at strong signal ([`../definition/theorems/T88.md`](../definition/theorems/T88.md)). |
| **Switchless sublevel cut (`ours37d`)** | $K(m) - k \le u k + b k^2/(\ell - k)$ | Provably impossible to hit exact `95%` for any bounded strong-signal tail $b(G)$ ([`e22_exact_size_obstruction.md`](https://github.com/canvalidk/Mass-estimator-testor/blob/explore/e22-ours37-proof/explore/e22_exact_size_obstruction.md)); collapses exact agreement to $\{m^*\}$. |
| **Scale-free exact tests** | Exact `95%` at every realized fluke radius $R$ | Forced by Neyman structure to keep **hilltop ghosts**, keep $m \to \infty$ in `95%` of series as $m_{\mathrm{true}} \to 0^+$, under-cover agreeing series (`82%`), and collapse at $k = 0$ ([`../definition/theorems/T88.md`](../definition/theorems/T88.md)). |

**The conceptual pivot (`R-2026-12-02-5`):** Widening on disagreeing pairs (`5 ± 0.1` and `6 ± 0.1` returning `5.5 ± 0.14`) feels necessary only when checking whether the **measured readings** (`5` and `6`) lie inside the interval — or when suspecting unmodeled "dark uncertainty" (where Bodnar & Elster's 2014 Birge location-scale model applies). Under declared Gaussian $\Sigma_i$ with true-mass coverage as the criterion, Cochran / Kac–Bernstein independence guarantees exact `95%` coverage even on the worst-disagreeing quintile of Gaussian draws ([`../definition/theorems/T88.md`](../definition/theorems/T88.md)). Under known $\Sigma_i$, widening is required for **near-zero acceleration ($\mathbf{a} \to \mathbf{0}$)** and **3D vector misalignment**, not for observed Gaussian disagreement.

---

## 4. The Two-Layer Construction and Main Technical Results

### Layer 1: Lossless Profile-Evidence Monoid

In each reading's whitened coordinates $z_i = \Sigma_i^{-1/2} \binom{\widetilde{\mathbf{F}}_i}{\widetilde{\mathbf{a}}_i} \in \mathbb{R}^{2k_i}$, a candidate mass $m \in (0, \infty)$ defines the $k_i$-dimensional linear subspace $L_i(m)$ of codirectional pairs $\mathbf{F}_i = m\mathbf{a}_i$ with orthogonal projector $P_{L_i(m)}$. The whitened Newtonian profile cost is:

$$K_i(m) = \big\|(I - P_{L_i(m)})\, z_i\big\|^2, \qquad K(m) = \sum_{i=1}^N K_i(m).$$

- **Same-body combination (`L25`):** Independent measurement blocks add exactly, $(K_A, n_A) \oplus (K_B, n_B) = (K_A + K_B,\; n_A + n_B)$.
- **Two-body lumping (`L5`, $M = m_1 + m_2$):** Independent bodies combine without priors via profile negative log-likelihood / exact infimal convolution ([`../definition/theorems/T74.md`](../definition/theorems/T74.md), [`../definition/theorems/T81.md`](../definition/theorems/T81.md)):
  $$(K_1 \mathbin{\square} K_2)(M) = \inf_{\substack{m_1, m_2 > 0 \\ m_1 + m_2 = M}}\big[K_1(m_1) + K_2(m_2)\big].$$
- **Two-body common force (`L14`, $1/M = 1/m_1 + 1/m_2$):** Exact $\mathbf{F} \leftrightarrow \mathbf{a}$ swap dual of lumping.

### Layer 2: Positive-Ray Conditional LR Cut (`ours37e`)

Stack the whitened readings into $Z \in \mathbb{R}^{2n}$ ($n = \sum k_i$), let $k = \inf_{m' > 0} K(m')$, and let $D(m) = K(m) - k$. Split $Z = U + V$ at candidate $m$, where $U = P_{L(m)} Z$ (complete sufficient statistic for the unknown accelerations under $m_{\mathrm{true}} = m$) and $V = (I - P_{L(m)}) Z \sim \mathcal{N}(0, I_n)$ independently of $U$. Keep $m \in (0, \infty)$ iff

$$p(m) = \Pr_{V^* \sim \mathcal{N}(0, I_n)}\!\big(D^*(m) \ge D(m) \;\big|\; U\big) > \alpha.$$

**Key proved properties (`explore/e24-ours37e-speed`, harvested & tested in [`../tests/test_ours37e.py`](../tests/test_ours37e.py)):**

1. **Exact finite-sample coverage on $(0, \infty)$ and sharp $\alpha \le 1/2$ boundary closure ([`e24_one_body.md`](https://github.com/canvalidk/Mass-estimator-testor/blob/explore/e24-ours37e-speed/explore/e24_one_body.md)):** For every physical mass $m_{\mathrm{true}} \in (0, \infty)$, ray convexity of $D(r)$ and transversality $P'_\theta B_\theta = (I - P_\theta) B'_\theta$ prove $D(m)$ is atom-free on $[0, \infty)$, yielding **exact $1 - \alpha$ coverage** for every $\alpha \in (0, 1)$, every fixed covariance design, and every acceleration including $\mathbf{a} = \mathbf{0}$. At the closure limits $m \to 0^+$ and $m \to \infty$, restricting to positive mass creates a point mass at $D = 0$ (breaking Moreira 2003 Theorem 1's continuity assumption); proving $\Pr(D > 0 \mid U) \ge 1/2$ shows exact $1 - \alpha$ coverage extends uniformly to $[0, \infty]$ **iff $\alpha \in (0, 1/2]$** (sharp).
2. **Exact deterministic 1D quadrature on a truncated correlated arc ([`../met/ours37e_clr.py`](../met/ours37e_clr.py), [`e24_arc_calibration.md`](https://github.com/canvalidk/Mass-estimator-testor/blob/explore/e24-ours37e-speed/explore/e24_arc_calibration.md)):** On any common $2 \times 2$ noise geometry with correlation $\rho \in (-1, 1)$, $m \in (0, \infty)$ maps to an open correlated arc $(-L, R)$ of length $\theta_{\mathrm{arc}} = \arccos(-\rho) \in (0, \pi)$ rather than the full circle $\pi$ of Andrews, Moreira & Stock (2007) and Mikusheva (2010). Setting $u = \cot\delta$ yields an exact 4-piece piecewise-quadratic threshold on $\chi^2_{n-1}$:
   $$p(m) = \mathbb{E}_{Z \sim \mathcal{N}(0,1)}\!\Big[\Pr\!\big(\chi^2_{n-1} \ge \min_{u \in (-\infty, -\cot L] \cup [\cot R, \infty)} \big[c(1 + u^2) - 2\|U\|Zu + \|U\|^2 - Z^2\big]\big)\Big],$$
   closed-form at $n = 1$, deterministic in 1D for $n \ge 2$, and hardened via two-column QR scatter reduction + cancellation-free rise evaluation ([`../met/ours37e_evidence.py`](../met/ours37e_evidence.py)) across `10⁻¹⁵⁰..10¹⁵⁰` units and extreme SNRs up to `10²⁵`.
3. **Whole-set contraction & strong-signal efficiency ([`e24_concentration.md`](https://github.com/canvalidk/Mass-estimator-testor/blob/explore/e24-ours37e-speed/explore/e24_concentration.md)):** Contracts whenever whitened signal energy grows faster than $\sqrt{n}$, converging in the interior to half-width `1.959964 SE`.

---

## 5. Reproducible Computational-Physics Benchmark (`tools/physics_benchmark.py`)

Reproduced verbatim with `python3 tools/physics_benchmark.py` (100% pure Python stdlib, seed `20261203`). Baselines:

- **`TLS_Wald` (GUM):** Deming / TLS MLE $\hat{m}$ with exact JCGM 100:2008 first-order Fisher standard error $\hat{m} \pm 1.96\,\mathrm{SE}$ intersected with $(0, \infty)$.
- **`Profile_chi2`:** Fixed profile likelihood-ratio cut $K(m) - k_{\min} \le \chi^2_{1,\,0.95} = 3.841$.
- **`PDG_Birge`:** CODATA / PDG Birge-ratio inflation $K(m) - k_{\min} \le 3.841\,\max(1, k_{\min}/(n-1))$.
- **`ours37c`:** [`../met/ours37.py`](../met/ours37.py) (Birge/Student allowance + floor switch).
- **`ours37e`:** [`../met/ours37e.py`](../met/ours37e.py) (positive-ray 3D CLR).

### Regime 1: 3D Body at Rest ($\mathbf{a} = \mathbf{0}$) → Strong Push (`m_true = 1.0`, isotropic $\sigma = 1$, 2,000 series/cell; 3σ band `±0.0146`)

| $N$ (3D) | push | `TLS_Wald` | `Profile_chi2` | `PDG_Birge` | `ours37c` | **`ours37e`** | `arc_kept(ours37e)` | `arc_kept(ours37c)` |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 1 ($n=3$) | 0 | 0.8265 | 0.9020 | 0.9460 | 0.9995 | **0.9530** | 0.9515 | 1.0000 |
| 1 | 2 | 0.8720 | 0.9040 | 0.9340 | 0.9985 | **0.9450** | 0.8410 | 0.9903 |
| 1 | 10 | 0.9370 | 0.9395 | 0.9540 | 0.9915 | **0.9415** | 0.2564 | 0.8365 |
| 1 | 30 | 0.9540 | 0.9525 | 0.9625 | 0.9890 | **0.9525** | 0.0835 | 0.3204 |
| 1 | 100 | 0.9515 | 0.9535 | 0.9660 | 0.9910 | **0.9535** | 0.0247 | 0.0569 |
| 2 ($n=6$) | 0 | 0.7335 | 0.7635 | 0.7910 | 1.0000 | **0.9480** | 0.9432 | 1.0000 |
| 2 | 2 | 0.7920 | 0.8335 | 0.8640 | 0.9985 | **0.9515** | 0.8924 | 1.0000 |
| 2 | 10 | 0.9455 | 0.9420 | 0.9535 | 0.9890 | **0.9465** | 0.2607 | 0.7654 |
| 2 | 100 | 0.9540 | 0.9550 | 0.9665 | 0.9780 | **0.9550** | 0.0242 | 0.0332 |
| 10 ($n=30$) | 0 | **0.5390** | **0.4325** | **0.4420** | 1.0000 | **0.9510** | 0.9435 | 1.0000 |
| 10 | 2 | 0.6510 | 0.5595 | 0.5700 | 1.0000 | **0.9530** | 0.9110 | 1.0000 |
| 10 | 5 | 0.8320 | 0.8050 | 0.8215 | 1.0000 | **0.9495** | 0.7083 | 0.9967 |
| 10 | 30 | 0.9505 | 0.9450 | 0.9555 | 0.9870 | **0.9510** | 0.0843 | 0.1187 |
| 10 | 100 | 0.9530 | 0.9550 | 0.9620 | 0.9705 | **0.9550** | 0.0249 | 0.0277 |

*(All 21 cells in `N = 1, 2, 10` × `push = 0, 0.5, 2, 5, 10, 30, 100` for `ours37e` lie in `0.9405..0.9550`, with zero cells under or over 0.95; at `N = 1, push = 30`, `ours37e` retains 3.8× less arc than `ours37c`.)*

### Regime 2: Single 3D Reading Misalignment Sweep ($\|\widetilde{\mathbf{F}}\| = \|\widetilde{\mathbf{a}}\| = 10$, $\sigma_F = \sigma_a = 1$)

| Angle | `TLS_Wald (GUM)` | `Profile_chi2` | `PDG_Birge` | **`ours37e` (CLR)** | $p(m=1)$ |
| --- | --- | --- | --- | --- | --- |
| `0°` | `[0.723, 1.277]` | `[0.755, 1.325]` | `[0.755, 1.325]` | `[0.753, 1.327]` | `1.00e+00` |
| `45°` | `[0.670, 1.330]` | `[0.715, 1.399]` | `[0.103, 9.677]` | `[0.712, 1.404]` | `1.00e+00` |
| `70°` | `[0.526, 1.474]` | `[0.608, 1.645]` | `[0, inf]` | `[0.605, 1.652]` | `1.00e+00` |
| `85°` | `[0.061, 1.939]` | `[0.307, 3.261]` | `[0, inf]` | `[0.300, 3.331]` | `1.00e+00` |
| `90°` | `NONE` | `[0, inf]` | `[0, inf]` | `[0, inf]` | `1.00e+00` |
| `120°` | `NONE` | `[0, 0.038] U [26.031, inf]` | `[0, inf]` | `[0, 0.028] U [36.180, inf]` | `3.10e-12` |
| `180°` | `NONE` | `[0, 0.019] U [52.081, inf]` | `[0, inf]` | `[0, 0.014] U [72.401, inf]` | `7.05e-44` |

### Regime 3: Correlated $(\mathbf{F}, \mathbf{a})$ Noise ($N = 2$ 3D readings, truncated arc $\arccos(-\rho)$, 2,000 series/cell)

| $\rho$ | $\theta_{\mathrm{arc}}/\pi$ | push | `TLS_Wald` | `Profile_chi2` | `PDG_Birge` | **`ours37e`** |
| --- | --- | --- | --- | --- | --- | --- |
| `-0.8` | 0.205 | 0 | **0.3940** | 0.9735 | 0.9925 | **0.9430** |
| `-0.8` | 0.205 | 2 | 0.5405 | 0.9645 | 0.9805 | **0.9470** |
| `-0.8` | 0.205 | 10 | 0.9110 | 0.9425 | 0.9540 | **0.9475** |
| `-0.5` | 0.333 | 0 | 0.5335 | 0.9025 | 0.9380 | **0.9550** |
| `-0.5` | 0.333 | 10 | 0.9400 | 0.9370 | 0.9540 | **0.9450** |
| `0.0` | 0.500 | 0 | 0.7270 | 0.7690 | 0.8025 | **0.9490** |
| `+0.5` | 0.667 | 0 | 0.8840 | 0.7245 | 0.7370 | **0.9510** |
| `+0.8` | 0.795 | 0 | 0.9530 | **0.6985** | **0.7080** | **0.9500** |
| `+0.8` | 0.795 | 2 | 0.9515 | 0.8060 | 0.8265 | **0.9475** |
| `+0.8` | 0.795 | 10 | 0.9495 | 0.9455 | 0.9580 | **0.9520** |

*(All 15 cells across $\rho \in \{-0.8, -0.5, 0.0, +0.5, +0.8\}$ and pushes `0, 2, 10` for `ours37e` lie in `0.9430..0.9550` with exact deterministic 1D quadrature.)*

### Regime 4: Heterogeneous Mixed-Instrument 3D Covariances (200 series/cell; 3σ band `±0.046`)

Two sensors with opposite noise ratios (`(sf=0.5, sa=0.1, rho=0.3)` and `(sf=0.1, sa=0.5, rho=-0.4)`):

| push | `Profile_chi2` | `PDG_Birge` | **`ours37e` (het CLR)** |
| --- | --- | --- | --- |
| 0 | 0.7750 | 0.8150 | **0.9300** |
| 2 | 0.8350 | 0.8600 | **0.9350** |
| 10 | 0.9500 | 0.9600 | **0.9450** |

### Regime 5: Two-Body Series/Parallel Composition (`L5` / `L14` & E24 Boundary Witness)

- **Strong-signal exactness (`b1 = 5 ± 0.1/√2`, `b2 = 3 ± 0.2/√2`):** `ours37e.lump` yields `point = 8.00000`, 95% set `[7.69010, 8.30990]`, half-width `0.30990` vs. exact Gaussian propagation `1.96 SE = 0.30990` (zero 2-dof tax); `ours37e.common_force` yields exact `L4` swap dual `point = 1.87500`, `[1.76156, 1.98193]`.
- **Weak-signal two-body lumping ($N = 4$ 3D readings/body, Body 1 at rest `push = 0`, Body 2 `push = 5`, 400 series):** `Profile_chi2` on $K_1 \mathbin{\square} K_2$ collapses to **`0.7425`**, while `ours37e.lump` gives **`0.9475`** and projected-box CLR gives **`1.0000`** ($\ge 0.95$ guaranteed).
- **E24 boundary-split limit ($M = 1$, $m_1 \to 0^+, m_2 \to 1$, 20,000 limiting draws):** Oracle true-split CLR `0.9518` (exact `0.9500`), fitted-split plug-in CLR **`0.9444`** (theory `0.9414`, confirming the open two-body Layer-2 boundary), `Profile_chi2` **`0.9405`** (exact theory `0.9384`).

---

## 6. Strict Literature Audit: What Is Already Known vs. What Is Original

| Component | Status | Prior Literature (Explicitly Credited) | Honest Assessment of Our Contribution |
| --- | --- | --- | --- |
| **Definition-order asymmetry in empirically executable mechanics** | **Original foundational framing** | Symbolic axiomatizations (e.g., McKinsey, Sugar & Suppes 1953) leave $m$ uninterpreted; classical Mach/Jammer debates stay on idealized exact quantities | Shows that unlike iterating over an unordered set, **definition order matters fundamentally** in any empirically executable implementation of Newton II: `(m, a) -> F` and `(F, m) -> a` are total algebraic maps (since $m > 0$), whereas `(F, a) -> m` requires independent upstream channels (unaligned noisy 3D inputs) + allowing $\mathbf{a} = \mathbf{0}$, breaking $m = \mathbf{F}/\mathbf{a}$ and separating the noisy **interface** from the exact **calibration contract**. |
| **No uniform finite CI for ratios** | **Already known** | Fieller (1954); Gleser & Hwang (1987); Dufour (1997); Hannig, Wang & Iyer (2003, *Metrologia*) | Directly triggered by the calibration contract above: because massive bodies can stay still ($\mathbf{a}^* = \mathbf{0}$), Newton I forces the Fieller / Gleser–Hwang obstruction onto Newton II's third corner. |
| **3D common-covariance model = $k$-instrument linear IV / EIV** | **Already known (isomorphism)** | Anderson (1984, *Ann. Statist.*, EIV = simultaneous equations); Moreira (2003, *Econometrica*) | **Not a new statistical model** ($d = 3$ is literally $k = 3N$ in Moreira 2003). Value is **making this isomorphism explicit in physics & metrology**, where multi-reading 3D ratio inference currently stops at GUM/TLS/single-ratio Fieller. |
| **Heterogeneous / arbitrary full covariances $\Sigma_i$** | **Already known** | Andrews & Mikusheva (2016, *Econometrica*, general Gaussian conditional QLR on constrained $\Theta$); Moreira & Moreira (2019, *J. Econometrics*) | Direct instantiation of general conditional QLR to heterogeneous 3D sensor covariances $\Sigma_i$. |
| **Unconstrained 1D CLR quadrature & circular-arc optimality** | **Already known** | Andrews, Moreira & Stock (2007, *J. Econometrics*); Mikusheva & Poi (2006); Hillier (2009, *Econometric Theory*); Mikusheva (2010, *J. Econometrics* — circular coordinates $\phi$ & shortest expected arc length) | **Unconstrained case is completely known.** Our circular-angle chart matches Mikusheva (2010). |
| **Positive-ray ($m > 0$) truncated-arc 1D quadrature & boundary-limit proof** | **Genuinely new (incremental technical result)** | Extends AMS (2007), Hillier (2009), and Mikusheva (2010) from the full circle $\pi$ to a correlated truncated arc $\arccos(-\rho) \in (0, \pi)$ | **Original:** sharp $\alpha \le 1/2$ boundary-limit theorem (handling the $D = 0$ point mass on $\{0, \infty\}$ where Moreira 2003 Theorem 1's continuity fails, while proving exactness for all $\alpha \in (0, 1)$ on $m > 0$) + exact 4-piece piecewise-quadratic 1D integral [`exact_clr_p_arc`](../met/ours37e_clr.py) + extreme-SNR audited implementation. *(In econometrics: a neat technical note/lemma, not a major breakthrough.)* |
| **Completeness uniqueness & non-uniqueness of exact invariant tests ($J_\lambda$)** | **Already known** | Moreira (2003, 2009); Andrews, Moreira & Stock (2006); Hillier (2009); Andrews & Mikusheva (2016, p. 1581) | Standard Neyman-structure / conditional-quantile theory; E24's $J_\lambda$ is a clean pedagogical witness within our notation, not a new theorem. |
| **Birge-ratio / disagreement widening & GUM failure** | **Partially known** | Hannig, Wang & Iyer (2003, *Metrologia*); Bodnar & Elster (2014, *Metrologia*); Cochran / Kac–Bernstein independence | Clarifies for physicists the exact split between **known-$\Sigma$ true-mass coverage** vs. **dark-uncertainty Birge inflation**, plus `E22`'s obstruction proof for `ours37d`. |
| **Two-body composition ($K_1 \mathbin{\square} K_2$) & plug-in undercoverage (`94.14%`)** | **Mostly known statistically; new physics synthesis** | Profile likelihood for sums of parameters (classical); subvector weak-IV / boundary plug-in undercoverage in Guggenberger, Kleibergen, Mavroeidis & Chen (2012, *Econometrica*), Andrews & Mikusheva (2016), and Ketz (2018, *J. Econometrics*) | Layer-1 infimal convolution is profile log-likelihood (`-2 ln L_prof`), and fitted-split undercoverage is the subvector weak-IV / boundary phenomenon. Value is framing the **physical series/parallel composition algebra** ($M = m_1 + m_2$, $1/M = 1/m_1 + 1/m_2$) and giving an explicit two-body witness (`94.14%`). |

---

## 7. Honest Scope, Target Venues, and Open Research Directions

- **What it is NOT:** A pure mathematical-statistics or econometrics breakthrough (an *Annals of Statistics* or *Econometrica* referee would rightly cite Anderson 1984, Moreira 2003, AMS 2006/2007, Hillier 2009, Mikusheva 2010, GKMC 2012, Andrews & Mikusheva 2016, and Ketz 2018).
- **What it IS:** A **rigorous foundational & interdisciplinary methods contribution for computational physics and metrology** — well suited for a **Master's thesis** and publishable in *Metrologia*, *Measurement Science and Technology*, *Computer Physics Communications*, *American Journal of Physics*, or *European Journal of Physics*.
- **Physical generality:** Applies verbatim to every positive linear vector-ratio law where the material constant is $> 0$ while the driving stimulus can vanish ($\mathbf{0}$): Ohm's law ($V = RI$, series/parallel = lump/common-force), Hooke's law ($\mathbf{F} = -k\mathbf{x}$), Fourier's law ($\mathbf{q} = -\kappa\nabla T$), momentum ($\mathbf{p} = m\mathbf{v}$), and density ($m = \rho V$).
- **Genuine open directions for follow-up / thesis expansion:**
  1. **Sharp two-body Layer-2 calibration:** closing the gap between fitted-split CLR (`94.14%` boundary undercoverage) and projected-box CLR (conservative $\ge 95\%$) for sums/parallel combinations of positive weak-signal ratios (connecting to Ketz 2018 and GKMC 2012/2019).
  2. **Unknown-scale / dark-uncertainty CLR:** extending positive-ray 3D CLR to unknown common scale $\sigma^2$ or hierarchical dark uncertainty (bridging Moreira's feasible CLR with Bodnar & Elster 2014).
  3. **Lab / sensor validation:** evaluating `ours37e` on real noisy 3D force–acceleration or voltage–current traces across resting, weak-signal, and misaligned regimes.
