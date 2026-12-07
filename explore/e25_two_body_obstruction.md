# E25 · The Exact Two-Body Similarity Obstruction

E24 (`explore/e24_total_boundary.md`, `explore/e24_total_mass.md`) showed that PR #8's fitted-split two-body calibration undercovers (down to **94.14%**), noted that the full two-body observation is minimal sufficient for the null manifold $\mathcal{M}_M$, and left open whether any rule can attain exact 95% coverage on $\mathcal{M}_M$.

This note proves **Theorem E25-2**: on two independently measured bodies, pointwise exact 95% coverage (`R-2026-12-02-4`) is **provably incompatible** with positivity ($m_2 > 0 \implies M > m_1$) and `T74 (6)` (the one-sided lower bound beside a resting body), for **every** measurable test — deterministic or randomized, with **any** ranking statistic whatsoever.

## Standard mathematics first

- **Similar tests and completeness on curved nulls:** Lehmann & Romano (2005), *Testing Statistical Hypotheses*, §4.3; Linnik (1968), *Statistical Problems with Nuisance Parameters*, Chs. II–IV (nonexistence of regular non-randomized similar tests on non-linear nuisance manifolds such as Behrens–Fisher); Perlman & Wu (1999), *Statist. Sci.* 14, 355–381 (curved/restricted composite nulls).
- **Analyticity of Gaussian expectations (identity theorem in $\mathbb{C}^d$):** Rudin (1987), *Real and Complex Analysis*; Lehmann & Romano (2005), Theorem 2.7.1. For any bounded measurable $\varphi : \mathbb{R}^d \to [0, 1]$ and nonsingular $\Sigma$, $\theta \mapsto \mathbb{E}_\theta[\varphi(Y)]$ extends to an entire holomorphic function on $\mathbb{C}^d$.
- **Subvector / composite-null weak-IV inference:** Guggenberger, Kleibergen, Mavroeidis & Chen (2012), *Econometrica* 80, 2649–2666; Ketz (2018), *J. Econometrics* 207, 285–306; Berger (1989); Berger & Boos (1994), *JASA* 89, 1012–1016.

---

## 1. Theorem E25-2 (Exact Two-Body Similarity Obstruction on $\mathcal{M}_M$)

Fix any two independent Gaussian body experiments with fixed nonempty designs: Body 1 has $n_1 \ge 1$ vector components and nonsingular covariance $\Sigma_1 \in \mathbb{R}^{2n_1 \times 2n_1}$, Body 2 has $n_2 \ge 1$ components and nonsingular covariance $\Sigma_2 \in \mathbb{R}^{2n_2 \times 2n_2}$. Under masses $(m_1, m_2)$ and true accelerations $(\boldsymbol{\mu}_1, \boldsymbol{\mu}_2) \in \mathbb{R}^{n_1} \times \mathbb{R}^{n_2}$, the joint reading $Y = (Y_1, Y_2) \in \mathbb{R}^{2n_1 + 2n_2}$ is Gaussian with mean
$$\theta(m_1, \boldsymbol{\mu}_1;\, m_2, \boldsymbol{\mu}_2) = (m_1\boldsymbol{\mu}_1, \boldsymbol{\mu}_1;\; m_2\boldsymbol{\mu}_2, \boldsymbol{\mu}_2)$$
and known covariance $\Sigma = \mathrm{diag}(\Sigma_1, \Sigma_2)$. For a fixed candidate total $M \in (0, \infty)$, let
$$\mathcal{M}_M := \big\{\theta(s, \boldsymbol{\mu}_1;\, M - s, \boldsymbol{\mu}_2) : s \in (0, M),\; \boldsymbol{\mu}_1 \in \mathbb{R}^{n_1},\; \boldsymbol{\mu}_2 \in \mathbb{R}^{n_2}\big\}$$
be the positive-split null manifold for $H_0(M) : m_1 + m_2 = M$ ($m_1, m_2 > 0$).

**Theorem E25-2.** Let $\varphi : \mathbb{R}^{2n_1 + 2n_2} \to [0, 1]$ be **any** measurable test function (deterministic or randomized) that is **exact similar of size $\alpha \in (0, 1)$** on $\mathcal{M}_M$:
$$\mathbb{E}_{\theta}[\varphi(Y)] = \alpha \qquad \forall\, \theta \in \mathcal{M}_M.$$
Then:

1. **(Total resting-body blindness — contradicts `T74 (6)`):**
   For **every** mass $m_1 \in \mathbb{R}$ (including $m_1 \gg M$) and **every** push $\boldsymbol{\mu}_1 \in \mathbb{R}^{n_1}$, when Body 2 is at rest ($\boldsymbol{\mu}_2 = \mathbf{0}$),
   $$\mathbb{E}_{(m_1, \boldsymbol{\mu}_1;\; \boldsymbol{\mu}_2 = \mathbf{0})}[\varphi(Y)] = \alpha.$$
   Symmetrically, when Body 1 is at rest ($\boldsymbol{\mu}_1 = \mathbf{0}$), $\mathbb{E}_{(\boldsymbol{\mu}_1 = \mathbf{0};\; m_2, \boldsymbol{\mu}_2)}[\varphi(Y)] = \alpha$ for every $m_2 \in \mathbb{R}$ and $\boldsymbol{\mu}_2 \in \mathbb{R}^{n_2}$.
2. **(Negative-mass Zariski-closure blindness):**
   For **every** real split $(s, M - s)$ with $s \in \mathbb{R}$ — including strongly pushed anti-aligned alternatives with $s > M$ and $M - s < 0$ (e.g. $m_1 = 100M, m_2 = -99M$ at $\mathrm{SNR} = \infty$) — and every $(\boldsymbol{\mu}_1, \boldsymbol{\mu}_2)$,
   $$\mathbb{E}_{(s, \boldsymbol{\mu}_1;\; M - s, \boldsymbol{\mu}_2)}[\varphi(Y)] = \alpha.$$
3. **(Sharpness — non-constant exact-similar randomized tests do exist):**
   In 1+1 unit-variance scalar readings ($n_1 = n_2 = 1$, $Y = (y_1, y_2, y_3, y_4) \sim N(\theta, I_4)$), for any $a > 1$ and $|\varepsilon|$ small enough that $\varphi \in [0, 1]$,
   $$\varphi(y) := \alpha + \varepsilon a^2 (y_1 y_4 + y_2 y_3 - M y_2 y_4)\,e^{-\frac{a-1}{2}\|y\|^2}$$
   has exact closed-form expectation
   $$\mathbb{E}_{\theta}[\varphi(Y)] = \alpha + \varepsilon a^{-2}(\theta_1 \theta_4 + \theta_2 \theta_3 - M\theta_2 \theta_4)\,e^{-\frac{1 - 1/a}{2}\|\theta\|^2}.$$
   It is non-constant and exact similar of size $\alpha$ on all of $\mathcal{M}_M$, strictly exceeds $\alpha$ when both bodies are pushed in the same direction with $m_1 + m_2 > M$, and equals $\alpha$ identically both when either body rests and on every negative-mass split.

### Proof (5 lines)

Define $g(\theta) := \mathbb{E}_\theta[\varphi(Y)] - \alpha$ for $\theta \in \mathbb{C}^{2n_1 + 2n_2}$. Because $|\varphi| \le 1$ and $\Sigma \succ 0$, the Gaussian integral
$$g(\theta) = (2\pi)^{-(n_1+n_2)}|\Sigma|^{-1/2} \int_{\mathbb{R}^{2n_1+2n_2}} (\varphi(y) - \alpha)\,\exp\!\big(-\tfrac{1}{2}(y - \theta)^\top \Sigma^{-1}(y - \theta)\big)\,dy$$
converges uniformly on compact subsets of $\mathbb{C}^{2n_1+2n_2}$ and defines an **entire holomorphic function** on $\mathbb{C}^{2n_1+2n_2}$.

Fix any $(\boldsymbol{\mu}_1, \boldsymbol{\mu}_2) \in \mathbb{R}^{n_1} \times \mathbb{R}^{n_2}$ and consider the one-variable entire function
$$f(s) := g\big(s\boldsymbol{\mu}_1, \boldsymbol{\mu}_1;\; (M - s)\boldsymbol{\mu}_2, \boldsymbol{\mu}_2\big), \qquad s \in \mathbb{C}.$$
By hypothesis, $f(s) = 0$ for every $s \in (0, M)$. By the identity theorem for entire functions, $f(s) \equiv 0$ for all $s \in \mathbb{C}$ — proving Part 2 immediately. Setting $\boldsymbol{\mu}_2 = \mathbf{0}$ gives $g(s\boldsymbol{\mu}_1, \boldsymbol{\mu}_1;\, \mathbf{0}, \mathbf{0}) = 0$ for all $s \in \mathbb{R}$ and all $\boldsymbol{\mu}_1 \in \mathbb{R}^{n_1}$, proving Part 1 (and symmetrically for $\boldsymbol{\mu}_1 = \mathbf{0}$).

For Part 3, let $\mathcal{L}_M := \partial_{14} + \partial_{23} - M\partial_{24}$ (the Laplace dual of the defining quadratic polynomial $Q_M(\theta) = \theta_1\theta_4 + \theta_2\theta_3 - M\theta_2\theta_4$ of $\overline{\mathcal{M}_M}$) and $q(y) := e^{-\frac{a}{2}\|y\|^2}$. Then $\mathcal{L}_M(q)(y) = a^2 Q_M(y)\,e^{-\frac{a}{2}\|y\|^2}$, so $\varphi(y) - \alpha = \varepsilon e^{\frac{1}{2}\|y\|^2}\mathcal{L}_M(q)(y)$. Since $a > 1$, $\varphi - \alpha$ is globally bounded on $\mathbb{R}^4$ (explicitly $|\varphi - \alpha| \le \varepsilon a^2 \frac{1+\sqrt{5}}{2}\frac{1}{e(a-1)}$ at $M=1$, so $\varepsilon = 0.008, a = 2$ keeps $\varphi \in [0.01, 0.09] \subset [0, 1]$). Integrating by parts twice against $e^{\langle y, \theta \rangle - \frac{1}{2}\|\theta\|^2}$ gives
$$\mathbb{E}_\theta[\varphi(Y) - \alpha] = \varepsilon Q_M(\theta)\,e^{-\frac{1}{2}\|\theta\|^2}(2\pi)^{-2}\int_{\mathbb{R}^4} e^{-\frac{a}{2}\|y\|^2 + \langle y, \theta \rangle}\,dy = \varepsilon a^{-2} Q_M(\theta)\,e^{-\frac{1 - 1/a}{2}\|\theta\|^2}. \quad \square$$

---

## 2. Numerical Verification of the Explicit PDE Witness ($M = 1, a = 2, \varepsilon = 0.008, \alpha = 0.05$)

| Regime | Mean $\theta = (f_1, a_1, f_2, a_2)$ | Exact $\mathbb{E}_\theta[\varphi]$ | MC ($10^5$ draws) |
|---|---|---:|---:|
| $H_0$ positive split $(0.3, 0.7)$ | $(0.3, 1.0, 0.7, 1.0)$ | `0.050000` | `0.050014` |
| Alternative, Body 2 at rest ($m_1 = 10M$) | $(100.0, 10.0, 0.0, 0.0)$ | `0.050000` | `0.050000` |
| Negative-mass split $(3M, -2M)$ | $(2.4, 0.8, -1.6, 0.8)$ | `0.050000` | `0.050003` |
| Alternative, both pushed ($m_1 = m_2 = 1.5$) | $(1.2, 0.8, 1.2, 0.8)$ | `0.050905` | `0.050906` |

---

## 3. Sort under `TASK.md` §3

Theorem E25-2 falls cleanly into **`TASK.md` §3 Outcome 3 (Incompatible Premises)**:
- **Premises in conflict:** Pointwise exact 95% coverage everywhere on $\mathcal{M}_M$ (`R-2026-12-02-4` extended verbatim to two bodies) **cannot coexist** with positivity ($m_2 > 0$) and `T74 (6)` (the one-sided lower bound $M > m_1$ beside a resting body).
- **Geometric root cause:** For one body, the null mean set for mass $m$ is a **linear subspace** $L_m \subset \mathbb{R}^{2n}$, which is already Zariski-closed and cleanly projected out by $U(m)$. For two bodies, $\mathcal{M}_M = \bigcup_{s \in (0, M)} (L_s \oplus L_{M-s})$ is a **curved nonlinear manifold** whose linear span is all of $\mathbb{R}^{2n_1+2n_2}$ (E24) and whose Zariski closure contains both entire resting-body subspaces $\{Y_2 = 0\}$ and $\{Y_1 = 0\}$ as well as all negative-mass splits.
- **Consequence for Layer 2:** Any valid two-body test that preserves `T74 (6)` **must** strictly overcover ($\text{coverage} > 95\%$) on interior splits $(m_1, M - m_1)$ when one body is at rest (reducing to a one-sided test of $m_1 < M$). The right two-body Layer-2 target is therefore **exact finite-sample validity ($\ge 95\%$ everywhere)** with **sharp `95.00%` / `1.96 SE` behavior** wherever both bodies are identified and on E24's boundary limits.

[Reproducible checks](../tests/test_e25_two_body.py) · [Sharpest valid two-body cuts](e25_two_body_calibration.md)
