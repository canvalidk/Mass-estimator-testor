# E25 · Sharpest Valid Two-Body Layer-2 Calibration

By [Theorem E25-2](e25_two_body_obstruction.md), exact 95% coverage on $\mathcal{M}_M$ is incompatible with `T74 (6)`. This note resolves E24's `94.14%` fitted-split undercoverage wall (`explore/e24_total_boundary.md`) without paying the `+24.9%` 2-dof box width tax (`T74 (7)`), and exposes a new failure mode of the unscreened profile supremum (`sup_unr`) under positively correlated errors ($\rho > 0$).

## Standard mathematics first

- **Supremum-over-nuisance valid p-values:** Berger & Boos (1994), *JASA* 89, 1012–1016 (confidence-set screening with Bonferroni penalty $\gamma$); Silvapulle (1996); Lehmann & Romano (2005), §4.3.
- **Exact inclusive upper-tail validity:** For any real-valued random variable $X$ and $F_+(x) := \mathbb{P}(X \ge x)$, $\mathbb{P}(F_+(X) \le \alpha) \le \alpha$ for every $\alpha \in (0, 1)$, with no continuity or ray-convexity requirement.
- **Profile / conditional nuisance-parameter tests in weak-IV subvector inference:** Guggenberger, Kleibergen, Mavroeidis & Chen (2012), *Econometrica* 80, 2649–2666; Ketz (2018), *J. Econometrics* 207, 285–306.

---

## 1. The Unified Valid Family $T_s^{(c_0)}$

Fix two independent bodies with Layer-1 curves $K_1, K_2$, unconstrained minima $k_1, k_2$, and candidate total $M \in (0, \infty)$. Write the profiled total-mass LR rise and the split-pinning LR penalty at split $s \in [0, M]$ as:
$$D(M) := \min_{s' \in [0, M]} \big(K_1(s') + K_2(M - s')\big) - (k_1 + k_2),$$
$$\Delta(s) := \big(K_1(s) + K_2(M - s)\big) - \min_{s' \in [0, M]} \big(K_1(s') + K_2(M - s')\big) = D_1(s) + D_2(M - s) - D(M) \ge 0.$$

For any screening threshold $c_0(s) \in [0, \infty]$ depending **only** on the conditioned along-line sufficient statistics $(U_1(s), U_2(M - s))$ (for instance, a fixed constant $c_0 = 16$ or the logarithmic schedule $c_0(s) = 12 + 2\ln(1 + \min(\tau_1(s), \tau_2(M - s)))$), define the **screened profile statistic**
$$T_s^{(c_0)}(Y) := D(M) + \big(\Delta(s) - c_0(s)\big)_+ = \max\!\big(D(M),\; D_1(s) + D_2(M - s) - c_0(s)\big),$$
its split-conditional inclusive upper-tail p-value
$$p_s^{(c_0)}(M; Y) := \mathbb{P}\!\big(T_s^{(c_0)}(Y^*) \ge T_s^{(c_0)}(Y) \;\big|\; U_1(s), U_2(M - s)\big),$$
and the **screened profile-supremum p-value**
$$p_{\mathrm{sup}}^{(c_0)}(M; Y) := \sup_{s \in [0, M]} p_s^{(c_0)}(M; Y).$$

This single formula unifies the three natural valid Layer-2 endpoints:
- **$c_0 \equiv 0$ (`sup_joint`):** $T_s^{(0)} = D_1(s) + D_2(M - s)$, the 2-dof joint CLR test (`+24.89%` strong-signal width tax).
- **$c_0 \equiv \infty$ (`sup_unr`):** $T_s^{(\infty)} = D(M)$, the zero-parameter unscreened profile supremum.
- **$c_0 \in (0, \infty)$ (`sup_max`):** screens out impossible splits where $\Delta(s) > c_0(s)$ without paying any Bonferroni tax $\gamma$.

---

## 2. Theorem E25-3 (Finite-Sample Validity and Asymptotic Sharpness)

**Part I (Exact finite-sample validity — 4-line proof).**
Fix any two independent Gaussian body experiments (arbitrary dimensions $n_1, n_2 \ge 1$, arbitrary nonsingular covariances $\Sigma_1, \Sigma_2$, including heterogeneous mixed instruments), any candidate total $M \in (0, \infty)$, any $\alpha \in (0, 1)$, and any threshold function $c_0(s; U_1(s), U_2(M - s)) \in [0, \infty]$. Under any true split $(s_0, M - s_0) \in [0, M]$ and any latent pushes $(\boldsymbol{\mu}_1, \boldsymbol{\mu}_2)$:
1. Conditional on $(U_1(s_0), U_2(M - s_0))$, the observation $Y$ has the exact law of $Y^*$ and $c_0(s_0)$ is a constant.
2. Hence $\mathbb{P}(p_{s_0}^{(c_0)}(M; Y) \le \alpha \mid U_1(s_0), U_2(M - s_0)) \le \alpha$.
3. Because $p_{\mathrm{sup}}^{(c_0)}(M; Y) \ge p_{s_0}^{(c_0)}(M; Y)$ pointwise, averaging over $(U_1(s_0), U_2(M - s_0))$ gives
   $$\mathbb{P}_{(s_0, M - s_0;\, \boldsymbol{\mu}_1, \boldsymbol{\mu}_2)}\!\big(p_{\mathrm{sup}}^{(c_0)}(M; Y) \le \alpha\big) \le \alpha.$$
4. **Never empty & exact invariances:** At the Layer-1 infimal-convolution point $M^* = m_1^* + m_2^*$, $s = m_1^*$ gives $D(M^*) = \Delta(m_1^*) = 0 \implies p_{\mathrm{sup}}^{(c_0)}(M^*) = 1 > \alpha$. Parameterizing splits by the dimensionless fraction $u = s / M \in [0, 1]$ with exchange-symmetric draws preserves exact `L3` unit invariance, `L16` rotation invariance, Body 1 $\leftrightarrow$ Body 2 exchange symmetry, and (via swap duality) `L4` `common_force` duality.

**Part II (Why unscreened `sup_unr` fails strong-signal `1.96 SE` — two traps).**
1. **Unequal-precision boundary trap ($L_1 \ll L_2$):** Even at a strongly identified interior split $(0.5, 0.5)$ with $L_1 \ll L_2$, `sup_unr` still evaluates $s = 0$, where the conditional null has $D^*(M) \xrightarrow{d} (X^*)_+^2 + (Y^*)_+^2$ (cutoff $4.2306$ vs $\chi_{1, 0.95}^2 = 3.8415$, a **`+4.94%`** width tax).
2. **Positively correlated orthogonal-split trap ($\rho > 0$):** When Body 1 has correlation $\rho > 0$, its whitened arc length $\theta_{\mathrm{arc}} = \arccos(-\rho) > \pi/2$ exceeds $90^\circ$. Consequently, even when both bodies have $\mathrm{SNR} = 200$ at a strongly identified interior split, there exists an admissible positive split $s_{\mathrm{orth}} \in (0, M)$ whose line direction is **orthogonal** to Body 1's true signal ($\theta(s_{\mathrm{orth}}) = \theta_1 + \pi/2 < \theta_{\mathrm{arc}}$), giving $\tau_1(s_{\mathrm{orth}}) = O(1)$! Under `sup_unr`, the conditional null at $s_{\mathrm{orth}}$ treats Body 1 as **at rest**, inflating the cutoff from $3.8415$ to the $n_1$-dimensional rest cutoff (growing as $O(\sqrt{n_1})$!). On Scene D2 ($\rho_1 = +0.8, \mathrm{SNR} = 200, D = 4.05, \chi_1^2\; p = 0.0442$), `sup_unr` returns **`p = 0.253`** (failing to reject by over $5\times$!).

**Part III (How `sup_max` eliminates both traps with near-zero width tax).**
1. **All strong interior splits (all $L_1/L_2$, all $n_1, n_2$, all $\rho_1, \rho_2 \in (-1, 1)$):** Every split $s$ outside an $O(1/\min(L_1, L_2))$-ball around $s_0$ (including $s = 0$ and $s_{\mathrm{orth}}$) has $\Delta(s) \asymp \min(L_1^2, L_2^2) \to \infty$, so $T_s^{(c_0)}(Y) \to \infty$ while $T_s^{(c_0)}(Y^*) = O_p(1)$, driving $p_s^{(c_0)} \to 0$ exponentially fast. Inside the local ball around $s_0$, $D^*(M) \xrightarrow{d} Z_1^2$ and $\Delta^*(s) \xrightarrow{d} Z_2^2$ independently, giving limiting cutoff $q_\alpha(c_0)$ solving $\mathbb{P}(Z_1^2 + (Z_2^2 - c_0)_+ \ge q_\alpha) = \alpha$:
   - Constant $c_0 = 16$: $q_{0.05}(16) = 3.841914$ ($\sqrt{q} = 1.960080$ SE, **`+0.0059%`** width — **75× sharper** than Berger–Boos $\gamma = 0.001$ and **4,200× sharper** than 2-dof `sup_joint`!).
   - Constant $c_0 = 20$: $q_{0.05}(20) = 3.841515$ ($\sqrt{q} = 1.959978$ SE, **`+0.0007%`** width!).
   - Conditioned-signal logarithmic $c_0(s) = 12 + 2\ln(1 + \min(\tau_1(s), \tau_2(M - s)))$: grows logarithmically at $s_0$ while $\Delta(s)$ grows quadratically away from $s_0$, achieving the **exact `3.841459` (`1.959964 SE`, `0.0000%` asymptotic tax)** limit everywhere while keeping $c_0(s_{\mathrm{orth}}) \approx 12$ at orthogonal splits!
2. **Exact oracle recovery on BOTH E24 boundary limits:**
   - **E24 Boundary Limit #1 (`e24_total_boundary.md`, $L_1 \ll L_2$):** $D_y^* = (X^*)_+^2 + (Y^* + y)_+^2$ is stochastically maximized at $y = 0$, so `sup_unr` achieves **exact `95.0000%` oracle coverage** (cutoff `4.230599`) and `sup_max(16)` matches it to $+0.0002$ (`4.230807`, vs `fitted`'s `94.1405%`).
   - **E24 Equal-Precision Limit #2 (`e24_total_mass.md`, $L_1 = L_2$):** E24 proved $q(t) < q(0) \approx 3.846558$ for all $t > 0$, so `sup_unr` and `sup_max(16)` achieve **exact `95.0000%`** at $a = 0$ (vs `fitted`'s `94.7171%`) and `95.015%` as $a \to \infty$ (`+0.066%` width).

---

## 3. Unified Comparison Table (Exact Quadrature & Seeded 3D Benchmarks)

| Method | Finite-sample valid ($\ge 95\%$)? | E24 Limit #1 ($L_1 \ll L_2$) | E24 Limit #2 ($L_1 = L_2$) | Strong-interior cutoff ($L_1 \ll L_2$) | Width tax vs `1.96 SE` | Scene D2 ($\rho=+0.8$, $\chi_1^2\; p=0.044$) | `T74 (6)` resting Body 2 ($M = 3.5 < 5$) |
|---|---:|---:|---:|---:|---:|---:|---:|
| **`fitted`** (PR #8) | **No** (`94.14%`) | `94.14%` (fail) | `94.72%` (fail) | `3.8415` | `+0.000%` | `0.048` | `0.001` |
| **`sup_joint`** ($c_0 = 0$) | **Yes** | $\ge 95\%$ | $\ge 95\%$ | `5.9915` | `+24.887%` | `0.141` | `0.001` |
| **`sup_unr`** ($c_0 = \infty$) | **Yes** | **`95.00%`** | **`95.00%`** | `4.2306` *(diverges at $\rho > 0$)* | `+4.94%` *(diverges)* | **`0.253` (fail)** | `0.001` |
| **Berger–Boos** ($\gamma=0.001$) | **Yes** | $\ge 95\%$ | $\ge 95\%$ | `3.8754` | `+0.440%` | `~0.049` | `0.001` |
| **`sup_max(c_0 = 16)`** | **Yes** | **`95.00%`** | **`95.00%`** | **`3.8419`** | **`+0.0059%`** | **`0.048`** | **`0.001`** |
| **`sup_max(c_0 = 20)`** | **Yes** | **`95.00%`** | **`95.00%`** | **`3.8415`** | **`+0.0007%`** | **`0.048`** | **`0.001`** |
| **Adaptive `sup_max`** | **Yes** | **`95.00%`** | **`95.00%`** | **`3.8415`** | **`0.0000%` (asymp.)** | **`0.048`** | **`0.001`** |

### Seeded Finite-Sample Monte Carlo Coverage Checks

| Regime | `fitted` | `sup_unr` | `sup_max(16)` | `sup_joint` |
|---|---:|---:|---:|---:|
| E24 Boundary Witness ($L = 10, n_1 = n_2 = 1$, $N = 1500$, SE $\approx 0.0056$) | `0.9380` | `0.9540` | `0.9460` *(oracle `0.9500`)* | `0.9753` |
| Both bodies at rest (`push = 0`, 3D, $M = 2$, $N = 600$) | `0.9533` | `0.9817` | `0.9817` | `0.9950` |
| Body 1 strong ($m_1 = 5$), Body 2 at rest ($m_2 = 1$), $M = 6$, 3D ($N = 600$) | `0.9417` | `0.9850` | `0.9817` *(Theorem E25-2 transition)* | `0.9900` |

## 4. Honest Non-Uniqueness and Numerical Scope

- **Non-uniqueness of $c_0$:** Once exact similarity is ruled out by Theorem E25-2, the screening threshold $c_0$ (constant $16$ vs $20$ vs logarithmic $c_0(\tau_1, \tau_2)$) is a genuine Layer-2 degree of freedom — **not** uniquely forced by the premises. Larger $c_0$ pushes the strong-signal width arbitrarily close to `1.9600 SE` at the cost of waiting for slightly larger $\Delta(s)$ before screening out an impossible split.
- **Numerical scope:** Evaluating $\sup_{s \in [0, M]} p_s^{(c_0)}$ on a finite dimensionless split grid with finite seeded Monte Carlo draws has discretization error on the grid and Monte Carlo rank variance. Any single grid split with $p_s > \alpha$ certifies acceptance (allowing exact short-circuiting during interval inversion), whereas rejection requires the grid to cover the maximizer over $[0, M]$.

[Reproducible checks](../tests/test_e25_two_body.py) · [Reference implementation](e25_methods.py)
