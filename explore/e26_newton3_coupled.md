# E26 · Newton 3 as Ordinal Commitments: Where Two-Body Exact Similarity Returns

E25 (`Theorem E25-2`) proved that exact 95% similarity on two independently pushed bodies is incompatible with `T74 (6)` and positivity. That result belongs strictly to the **Newton 2 + static additivity** rung of the theory, where Body 1 and Body 2 receive uncoupled external pushes $(\boldsymbol{\mu}_1, \boldsymbol{\mu}_2)$ and never interact.

In the VD decomposition of mechanics into ordinal commitments, Newton's Third Law is not a single axiom — it splits into distinct physical interaction commitments. This note proves **Theorem E26-3**: each coupled Newton-3 interaction collapses the curved two-body manifold $\mathcal{M}_M$ back to a **linear subspace** and restores exact 95.00% similarity with full power on every physical positive-mass alternative, while cleanly isolating the residual role of positivity (`m_1, m_2 > 0`).

## Standard mathematics first

- **Operational mass ratio via Newton 3:** Mach (1883), *The Science of Mechanics*, Ch. II §V (`m_1 a_1 + m_2 a_2 = 0` defines mass ratios without a force scale).
- **Linear sufficiency, invariance reduction, and similar tests:** Lehmann & Romano (2005), *Testing Statistical Hypotheses*, §§4.3, 5.1; Anderson & Rubin (1949); Moreira (2003).

---

## 1. Theorem E26-3 (Newton 3 Coupled-Push Restoration and the Positivity Twist)

Consider two bodies with positive masses $m_1, m_2 > 0$ observed under nonsingular Gaussian measurement errors.

### Part I — Commitment N3-a (Internal-force cancellation under common acceleration: "glued sled")
Body 1 and Body 2 share a common acceleration $\boldsymbol{\mu} \in \mathbb{R}^k$ while internal contact forces cancel ($\mathbf{F}_{12} + \mathbf{F}_{21} = \mathbf{0}$):
$$\mathbf{F}_1 \sim N(m_1\boldsymbol{\mu}, \Sigma_{F1}), \quad \mathbf{F}_2 \sim N(m_2\boldsymbol{\mu}, \Sigma_{F2}), \quad \mathbf{a}_1 \sim N(\boldsymbol{\mu}, \Sigma_{a1}), \quad \mathbf{a}_2 \sim N(\boldsymbol{\mu}, \Sigma_{a2}).$$
Projecting linearly to total force $\mathbf{F}_+ := \mathbf{F}_1 + \mathbf{F}_2 \sim N(M\boldsymbol{\mu}, \Sigma_{F1} + \Sigma_{F2})$ and inverse-covariance-weighted acceleration $\bar{\mathbf{a}} := (\Sigma_{a1}^{-1} + \Sigma_{a2}^{-1})^{-1}(\Sigma_{a1}^{-1}\mathbf{a}_1 + \Sigma_{a2}^{-1}\mathbf{a}_2) \sim N(\boldsymbol{\mu}, (\Sigma_{a1}^{-1} + \Sigma_{a2}^{-1})^{-1})$ eliminates the split $s = m_1$ identically. The null mean set of $(\mathbf{F}_+, \bar{\mathbf{a}})$ for $H_0(M) : m_1 + m_2 = M$ is the **linear subspace** $L_M$, so one-body `ours37e` applied to $(\mathbf{F}_+, \bar{\mathbf{a}})$ achieves:
- **Exact 95.00% coverage** at every split $s \in (0, M)$ and every push $\boldsymbol{\mu} \in \mathbb{R}^k$ (including extreme boundary splits $(0.01, 4.99)$ and $\boldsymbol{\mu} = \mathbf{0}$), and
- **Full power** against every physical positive-mass alternative $m_1 + m_2 \ne M$ (no resting-body blindness, because $\mathbf{a}_1 = \mathbf{a}_2 = \boldsymbol{\mu}$ prevents one body from resting while the other accelerates).

### Part II — Commitment N3-b (Action–reaction common force: $\mathbf{F}_1 = -\mathbf{F}_2 = \boldsymbol{\phi}$)
Exact `L4` swap dual of Part I. Two bodies interact under equal and opposite force $\boldsymbol{\phi} \in \mathbb{R}^k$ (e.g., compressed spring with force sensor $\mathbf{F} \sim N(\boldsymbol{\phi}, \Sigma_F)$ and body accelerations $\mathbf{a}_1 \sim N(m_1^{-1}\boldsymbol{\phi}, \Sigma_{a1}),\; \mathbf{a}_2 \sim N(-m_2^{-1}\boldsymbol{\phi}, \Sigma_{a2})$). On $(\mathbf{F}, \mathbf{a}_1 - \mathbf{a}_2)$, the relative acceleration has mean $(m_1^{-1} + m_2^{-1})\boldsymbol{\phi} = M_{\mathrm{red}}^{-1}\boldsymbol{\phi}$, collapsing to the linear subspace $L_{M_{\mathrm{red}}}$ and restoring **exact 95.00% similarity** for the reduced mass $M_{\mathrm{red}} = (1/m_1 + 1/m_2)^{-1}$.

### Part III — Commitment N3-c (Mach's collision ratio: $m_1\mathbf{a}_1 + m_2\mathbf{a}_2 = \mathbf{0}$, zero force sensor)
In an isolated mutual interaction with accelerations $\mathbf{a}_1 \sim N(\boldsymbol{\mu}_c, \Sigma_{a1}),\; \mathbf{a}_2 \sim N(-r\boldsymbol{\mu}_c, \Sigma_{a2})$ where $r = m_1 / m_2 \in (0, \infty)$, the pair $(-\mathbf{a}_2, \mathbf{a}_1)$ has null mean subspace $L_r^{\mathrm{Mach}}$. One-body `ours37e` on $(-\mathbf{a}_2, \mathbf{a}_1)$ is the **uniquely forced, exact 95.00% similar** estimator for $r = m_1/m_2$ (obeying exact swap duality $r \leftrightarrow 1/r$ under Body 1 $\leftrightarrow$ Body 2). Knowing $r$ pins the split $s = \frac{r}{1+r}M$ and collapses $\mathcal{M}_M$ back to a single linear subspace $L_{uM} \oplus L_{(1-u)M}$.

### Part IV — The Positivity Twist (isolating what still resists exact similarity)
Return to Part I (N3-a common acceleration) when the **individual** forces $(\mathbf{F}_1, \mathbf{F}_2)$ are observed separately rather than summed before testing. The difference channel $\mathbf{F}_- := \mathbf{F}_1 - \mathbf{F}_2$ has mean $(2s - M)\boldsymbol{\mu}$, where positivity $m_1, m_2 > 0$ constrains $2s - M \in (-M, M)$. By the same entire-function analytic continuation in $s \in \mathbb{C}$ as Theorem E25-2:
- **Any** measurable test $\varphi(\mathbf{F}_1, \mathbf{F}_2, \mathbf{a}_1, \mathbf{a}_2) \in [0, 1]$ with exact size $\alpha$ on $\mathcal{M}_M^{\text{N3-a}} = \{(s\boldsymbol{\mu}, (M-s)\boldsymbol{\mu}, \boldsymbol{\mu}, \boldsymbol{\mu}) : s \in (0, M), \boldsymbol{\mu} \in \mathbb{R}^k\}$ must have expectation identically $\alpha$ for **all** $s \in \mathbb{R}$ — in particular at unphysical negative-mass splits $(100M, -99M)$ where $\mathbf{F}_+ = M\boldsymbol{\mu}$ yet $\|\mathbf{F}_-\| = 199 M \|\boldsymbol{\mu}\| \gg M\|\boldsymbol{\mu}\|$.
- **Crucial separation:** Unlike independent pushes (Theorem E25-2), this blindness only affects *unphysical negative-mass splits*, never physical positive-mass alternatives. Enforcing $|m_1 - m_2| < M$ via $\mathbf{F}_1 - \mathbf{F}_2$ is strictly an extra positivity test that necessarily trades away exact interior similarity for overcoverage on $s \in (0, M)$.

---

## 2. Numerical Verification (`N = 10,000` trials each, 3D unit noise)

| Newton-3 Protocol | True Parameters | Realized 95% Coverage | Exact Target |
|---|---|---:|---:|
| N3-a common accel (`m1 = 0.01, m2 = 4.99`, `|mu| = 0.0`) | $M = 5.0$ | `0.9515` | `0.9500` |
| N3-a common accel (`m1 = 0.01, m2 = 4.99`, `|mu| = 2.0`) | $M = 5.0$ | `0.9466` | `0.9500` |
| N3-a common accel (`m1 = 0.01, m2 = 4.99`, `|mu| = 20.0`) | $M = 5.0$ | `0.9490` | `0.9500` |
| N3-a common accel (`m1 = 2.50, m2 = 2.50`, `|mu| = 2.0`) | $M = 5.0$ | `0.9500` | `0.9500` |
| N3-a common accel (`m1 = 4.99, m2 = 0.01`, `|mu| = 20.0`) | $M = 5.0$ | `0.9487` | `0.9500` |

---

## 3. VD Ordinal-Commitment Summary Table (`TASK.md` §3)

| Theory Rung / Experimental Protocol | Null Set Geometry | Exact 95% Similarity? | Best Valid Layer-2 Procedure |
|---|---|---|---|
| **Newton 2, 1 body** | Linear subspace $L_m$ | **Yes — uniquely forced** (Theorem E25-1 + E24) | `ours37e` |
| **Newton 2 + `L5` additivity, 2 independent bodies** | Curved manifold $\mathcal{M}_M$ (contains resting-body planes) | **No** — contradicts `T74 (6)` (Theorem E25-2) | Signal-weighted marginal-coherent `T_mc` (Theorem E26-2): valid $\ge 95\%$, boundary-exact `1.645 SE`, zero noise dilution, deterministic $\alpha/2$ marginal coherence, exact `1.96 SE` interior |
| **Newton 3 coupled (N3-a common $\mathbf{a}$, N3-b common $\mathbf{F}$, N3-c Mach ratio)** | Collapses back to **linear subspace** $L_M / L_{M_{\mathrm{red}}} / L_r$ | **Yes — full power on all positive-mass alternatives** (Theorem E26-3) | Projected one-body `ours37e` (`newton3_common_accel_lump`, `newton3_common_force_reduced`, `newton3_mach_ratio`) |

[Reproducible checks](../tests/test_e26_newton3.py) · [Reference implementation](e26_methods.py)
