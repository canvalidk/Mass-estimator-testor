# E26 · Two-Body Noise Dilution, Marginal Coherence, and Boundary-Exact Calibration

E25 (`explore/e25-ranking-and-two-body`, commit `55bbf1e`) proved that exact 95% similarity on the independent-push two-body manifold $\mathcal{M}_M$ contradicts `T74 (6)` (Theorem E25-2) and constructed the finite-sample-valid screened profile-supremum family $T_s^{(c_0)} = D(M) + (\Delta(s) - c_0)_+$ (Theorem E25-3).

This note exposes a concrete pathology shared by **every** unweighted two-body profile-LR rule — PR #8's `fitted`, `sup_unr`, E25's `sup_max`, and 2-dof `sup_joint` — proves a sharp 4-line dichotomy governing **marginal coherence** (*"if $m_1 \in (l, u)$, then $M = m_1 + m_2 \in (l, \text{?})$"*), and constructs a finite-sample-valid, signal-weighted, marginally coherent cut $T_s^{\mathrm{mc}}$ that resolves it.

## Standard mathematics first

- **Order-restricted / cone inference and least-favorable boundaries:** Silvapulle & Sen (2005), *Constrained Statistical Inference*, Chs. 3–4; Perlman & Wu (1999), *Statist. Sci.* 14, 355–381; Lehmann & Romano (2005), *Testing Statistical Hypotheses*, §4.3.
- **Intersection–union & marginal-dominance bounds:** Berger (1982, 1989); Berger & Boos (1994), *JASA* 89, 1012–1016; Ketz (2018), *J. Econometrics* 207, 285–306.
- **Contrast with `T77` (one-body noise dilution):** On one body (`definition/theorems/T77.md`), pure-noise readings belong to the *same* body and cannot be dropped while preserving `L11`'s rate. On two bodies, we know which readings belong to Body 1 and which belong to Body 2, so pure noise on Body 2 has no physical or statistical warrant to erase a lower bound already established from Body 1 alone.

---

## 1. The Two-Body Noise-Dilution Paradox

Take Body 1 at $F_1 = (50, 0, 0), a_1 = (10, 0, 0), \sigma_F = \sigma_a = 1$ ($\hat m_1 = 5.0 \pm 0.51$). Body 1 **alone** rejects $m_1 = 4.0$ cleanly ($D_1(4.0) = 5.882$, two-sided $p = 0.0153$, one-sided $p = 0.0076$). Now lump Body 1 with an untouched Body 2 (`push = 0`) that has $n_2$ pure-noise components, and test candidate total $M = 4.0$.

Under any unweighted profile-LR rule (`fitted`, `sup_unr`, `sup_max`, `sup_joint`), at split $s = M = 4.0$ ($m_2 = 0$), the observed rise is $D(4.0) \approx D_1(4.0) + D_2(0)$, while the conditional null rise is $D^*(4.0) \approx (Z_1^*)_+^2 + D_2^*(0)$. Because $D_2(0)$ and $D_2^*(0)$ both fluctuate at scale $\pm O(\sqrt{n_2})$, the fixed positive evidence $D_1(4.0) = 5.882$ is swamped as $n_2$ grows: $\mathbb{P}(D^*(4.0) \ge D(4.0)) \to 1/2$, driving Body 1's lower bound on $M$ all the way to $0$:

| Pure-noise components on Body 2 ($n_2$) | E25 `sup_max(16)` mean $p$ | `sup_max(16)` power ($M = 4.0$) | E26 `T_mc` mean $p$ | E26 `T_mc` power ($M = 4.0$) |
|---:|---:|---:|---:|---:|
| $n_2 = 3$ (1 3D reading) | `0.0437` | `70.0%` | **`0.0124`** | **`100.0%`** |
| $n_2 = 30$ (10 3D readings) | `0.1970` | `20.0%` | **`0.0115`** | **`100.0%`** |
| $n_2 = 300$ (100 3D readings) | `0.3220` | `15.0%` | **`0.0115`** | **`100.0%`** |
| $n_2 = 3000$ (1000 3D readings) | `0.4225` | `5.0%` | **`0.0113`** | **`100.0%`** |

---

## 2. Theorem E26-1 (The Marginal-Coherence Dichotomy)

Fix any two independent Gaussian body experiments ($n_1, n_2 \ge 1$, nonsingular covariances $\Sigma_1, \Sigma_2$) and candidate total $M \in (0, \infty)$. Let $R_M \subseteq \mathbb{R}^{2n_1 + 2n_2}$ be any measurable rejection region for $H_0(M) : m_1 + m_2 = M$ ($m_1, m_2 > 0$) that is finite-sample valid: $\mathbb{P}_\theta(Y \in R_M) \le \alpha$ for all $\theta \in \mathcal{M}_M$.

**Part I (Exact one-sided level-$\alpha$ marginal coherence is impossible).**
Suppose $R_M \supseteq R_1^{\text{1-sided}, \alpha}(M) \times \mathbb{R}^{2n_2}$, where $R_1^{\text{1-sided}, \alpha}(M) \subseteq \mathbb{R}^{2n_1}$ is any Body-1 rejection region having exact size $\alpha$ at $m_1 = M$: $\mathbb{P}_{(M, \boldsymbol{\mu}_1)}(Y_1 \in R_1^{\text{1-sided}, \alpha}(M)) = \alpha$ for some $\boldsymbol{\mu}_1$. Then
$$R_M = R_1^{\text{1-sided}, \alpha}(M) \times \mathbb{R}^{2n_2} \quad \text{almost everywhere (Lebesgue)}.$$
In particular, $R_M$ must completely ignore Body 2 forever (zero power against $m_1 + m_2 < M$ even at $\mathrm{SNR}_2 = \infty$).

*Proof (4 lines).* Write $R_M = (R_1^{\text{1-sided}, \alpha}(M) \times \mathbb{R}^{2n_2}) \sqcup E_M$. By total-variation continuity of Gaussian laws as $s \uparrow M$, validity on $\mathcal{M}_M$ extends to the boundary point $(M, \boldsymbol{\mu}_1;\, 0, \boldsymbol{\mu}_2)$:
$$\alpha \ge \mathbb{P}_{(M, \boldsymbol{\mu}_1;\, 0, \boldsymbol{\mu}_2)}(R_M) = \underbrace{\mathbb{P}_{(M, \boldsymbol{\mu}_1)}(R_1^{\text{1-sided}, \alpha}(M))}_{= \alpha} + \mathbb{P}_{(M, \boldsymbol{\mu}_1;\, 0, \boldsymbol{\mu}_2)}(E_M).$$
Hence $\mathbb{P}_{(M, \boldsymbol{\mu}_1;\, 0, \boldsymbol{\mu}_2)}(E_M) = 0$. Since the Gaussian density is strictly positive everywhere on $\mathbb{R}^{2n_1 + 2n_2}$, $E_M$ has Lebesgue measure zero. $\square$

**Part II (Two-sided / level-$\alpha/2$ marginal coherence IS universally feasible and sharp).**
Let $R_i^{(\alpha/2)}(M)$ be any finite-sample-valid level-$\alpha/2$ one-sided rejection region for $H_0^{(i)} : m_i \le M$ on Body $i$ alone (which coincides with `ours37e`'s two-sided 95% lower bound $l_i$ at `1.9600 SE` everywhere in the strong interior). Because Body 1 and Body 2 are independent, at every split $(s, M - s) \in [0, M]$,
$$\mathbb{P}\!\big(Y_1 \in R_1^{(\alpha/2)}(M) \;\text{or}\; Y_2 \in R_2^{(\alpha/2)}(M)\big) \le 1 - \left(1 - \frac{\alpha}{2}\right)^2 = \alpha - \frac{\alpha^2}{4} = 0.049375 < 0.05.$$
Thus deterministic inclusion of **both** lower bounds $\{M < l_1^{(\alpha/2)}\} \cup \{M < l_2^{(\alpha/2)}\} \subseteq R_M$ fits inside the level-$\alpha$ budget universally for all $M, s_1, s_2, n_1, n_2$.

**Part III (Why `ours37e`'s boundary-shrunk two-sided $l_1$ still hits Part I as $M / s_1 \to 0$).**
By Proposition E25-1b, as $M / s_1 \to 0$, `ours37e`'s one-body two-sided 95% rejection event $\{M < l_1^{\text{ours37e}}\}$ shifts from `1.9600 SE` (size $\alpha/2 = 0.025$) to the one-sided boundary cutoff `1.6449 SE` (size $\to \alpha = 0.05$). Demanding deterministic inclusion of $\{M < l_1^{\text{ours37e}}\}$ down to $M \ll s_1$ therefore leaves only $O(M/s_1) \to 0$ budget for Body 2 at $(M, 0)$, inflating Body 2's cutoff to $\sqrt{2\ln(s_1/M)} \to \infty$. Universal deterministic coherence therefore pairs cleanly with the fixed-level $\alpha/2$ lower bound $l_i^{(\alpha/2)}$ (`1.9600 SE` everywhere), while conditioned signal weighting recovers the sharper `1.6449 SE` one-sided bound whenever the other body is at rest.

---

## 3. Theorem E26-2 (Signal-Weighted Marginal-Coherent Cut $T_s^{\mathrm{mc}}$)

Fix split $s \in [0, M]$ and condition on $(U_1(s), U_2(M - s))$, which fixes the along-line energies $\tau_1 = \|U_1(s)\|^2$ and $\tau_2 = \|U_2(M - s)\|^2$ as **constants** under the conditional null. Define:

1. **Conditioned push weight** $w_i := w(\tau_i, n_i) \in [0, 1]$ from the exact rest tail $p_{\mathrm{push}}(\tau_i, n_i) = \mathbb{P}(\chi_{n_i}^2 \ge \tau_i)$: $w_i = 0$ for $p_{\mathrm{push}} \ge 0.01$ (99% of pure-noise draws for *every* $n_i$), $w_i = 1$ for $p_{\mathrm{push}} \le 0.001$ (turning on right at `L11`'s $L_i^2 \gg \sqrt{n_i}$ threshold), log-linear between.
2. **Closed-form $O(1)$ eigenvalue screen** $q_{\mathrm{ub}}(\tau_i, n_i) := \frac{1}{2}\big(S_{\max} - \tau_i + \sqrt{(S_{\max} - \tau_i)^2 + 4\tau_i Z_{\max}^2}\big)$ with $S_{\max} = Z_{\max}^2 + Q_{1 - \varepsilon_0/2}(\chi_{n_i - 1}^2)$ and $Z_{\max} = \Phi^{-1}(1 - \varepsilon_0/4)$ ($\varepsilon_0 = 10^{-4}$), which analytically guarantees $\mathbb{P}(D_i^*(s) > q_{\mathrm{ub}} \mid U_i(s)) \le \varepsilon_0$ while equaling $\approx 16.5$ at strong signal and $O(\sqrt{n_i})$ at rest.
3. **One-sided marginal rise** $D_i^{\text{1s}}(M) := \min_{s' \in [0, M]} D_i(s')$ (exact closed form $\min(K_i(0), K_i(M)) - k_{i,\min}$ whenever the global minimum exceeds $M$, for any $\rho_i \in (-1, 1)$), its split-screened rise $R_{i, s} := \mathbf{1}\{D_i^{\text{1s}}(M) > 0\}(D_i^{\text{1s}}(M) + (D_i(s) - q_{\mathrm{ub}, i})_+)$, and its floored conditional $(1 - \alpha/2)$ cutoff $c_{\alpha/2}^{(i)}(s) := \max\!\big(z_{1-\alpha/2}^2,\; Q_{1-\alpha/2}(R_{i, s}^* \mid U_i(s))\big)$ (flooring at $z_{1-\alpha/2}^2 = 3.8415$ prevents interior splits $s < M$ from firing on tiny rises while preserving exact $\le \alpha/2$ conditional size).
4. **Weighted infimal convolution** $D_{w_1, w_2}(M) := \min_{s' \in [0, M]} (w_1 D_1(s') + w_2 D_2(M - s'))$.

Define the single conditional test statistic at split $s$ with $M_{\mathrm{big}} := \max(50, q_{\mathrm{ub}, 1} + q_{\mathrm{ub}, 2})$:
$$T_s^{\mathrm{mc}}(Y) := D_{w_1, w_2}(M) + M_{\mathrm{big}}\,\mathbf{1}\!\big\{R_{1, s} \ge c_{\alpha/2}^{(1)}(s) \;\text{or}\; R_{2, M-s} \ge c_{\alpha/2}^{(2)}(M - s)\big\} + (D_1(s) - q_{\mathrm{ub}, 1})_+ + (D_2(M - s) - q_{\mathrm{ub}, 2})_+,$$
and $p_{\mathrm{sup}}^{\mathrm{mc}}(M; Y) := \sup_{s \in [0, M]} \mathbb{P}(T_s^{\mathrm{mc}}(Y^*) \ge T_s^{\mathrm{mc}}(Y) \mid U_1(s), U_2(M - s))$ (using the finite additive boost $M_{\mathrm{big}}$ so impossible splits with huge $(D_i(s) - q_{\mathrm{ub}, i})_+ \gg M_{\mathrm{big}}$ are never rescued by a $2.5\%$ marginal draw, while genuine marginal violations clear $M_{\mathrm{big}}$ at every split).

### Properties proved & verified

1. **Exact finite-sample validity ($\ge 95\%$ everywhere):** Because $w_1, w_2, q_{\mathrm{ub}, 1}, q_{\mathrm{ub}, 2}, M_{\mathrm{big}}, c_{\alpha/2}^{(1)}, c_{\alpha/2}^{(2)}$ all depend only on $(U_1(s), U_2(M - s))$, $T_s^{\mathrm{mc}}$ is a fixed measurable statistic under the conditional null at the true split $s_0$, giving $\mathbb{P}(p_{\mathrm{sup}}^{\mathrm{mc}} \le \alpha) \le \mathbb{P}(p_{s_0}^{\mathrm{mc}} \le \alpha) \le \alpha$.
2. **Deterministic marginal coherence:** Whenever $M < \max(l_1^{(\alpha/2)}, l_2^{(\alpha/2)})$, the marginal trigger fires at *every* split $s \in [0, M]$ ($T_s^{\mathrm{mc}}(Y) \ge M_{\mathrm{big}} + \text{screen}$), giving $p_s^{\mathrm{mc}} \le 1 - (1 - \alpha/2)^2 = 0.049375 < 0.05$ everywhere $\implies$ **$M$ is deterministically rejected on every dataset, even at $n_2 = 10^6$**.
3. **Zero noise dilution & boundary-exactness (`~95.0%`, `1.645 SE`):** When Body 2 is at rest (for any $n_2 = 3, 30, 300, 3000$), $w_2 = 0$ on 99% of draws, collapsing $D_{1, 0}(M) = D_1^{\text{1s}}(M)$ to the exact one-sided `1.6449 SE` test. Realized boundary coverage at $m_1 = M = 5.0$ ($N = 300$): `0.940` at $n_2 = 3$ and `0.950` at $n_2 = 300$.
4. **Sharp on BOTH E24 Boundary Limits:**
   - **Limit #1 ($L_1 \ll L_2$):** Rejects all of $\{X > 1.9600\} \cup \{Y > 1.9600\}$ plus the diagonal corner $X^2 + Y^2 \ge 6.0434$ ($X = Y \ge 1.7383$ SE, sharper than the $L_\infty$ square's `1.9545 SE`) at exact size `0.050000`.
   - **Limit #2 ($L_1 = L_2, a = 0$):** Exact cutoff `3.848381` vs unweighted `3.846558` (difference `+0.0018`, zero inflation!).
5. **Exact `1.9600 SE` strong interior (including $\rho > 0$ trap):** At every strong interior split ($m_1, m_2 > 0$), $w_1 = w_2 = 1$ and the marginal trigger has zero asymptotic probability, recovering `1.9600 SE` quadrature width and killing the correlated $\rho = +0.8$ orthogonal-split trap (`p < 0.06` at $D = 4.15, \chi_1^2\; p = 0.042$).
6. **Never empty & exact invariances:** `L3` units, `L4` swap duality (`common_force`), `L16` rotations, and Body 1 $\leftrightarrow$ Body 2 exchange symmetry hold exactly.
7. **Honest remaining freedom:** The push-weight gate `(p_hi, p_lo)` and screen tail `eps0` remain free Layer-2 choices (not forced by the premises).

[Reproducible checks](../tests/test_e26_marginal_coherence.py) · [Reference implementation](e26_methods.py)
