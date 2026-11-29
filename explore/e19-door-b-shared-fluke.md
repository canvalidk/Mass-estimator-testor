# E19: Door B2 — The Shared-Fluke (Jointly Spherical) Class, Walls 1–4, and the Frequentist Verdict

Branch: `explore/e19-door-b-shared-fluke` (from `main` `62e0390`). Exploration only; nothing in `definition/`, `problems/`, `rulings.md`, or `met/` is modified.

Executable verification: [`explore/e19_shared_fluke.py`](e19_shared_fluke.py) (pure Python 3 stdlib) and `python3 -m unittest -v tests/test_e19_door_b_shared_fluke.py`.

---

## 0. Why E19 exists (splitting Door B after E18 and 24 Nov rulings)

`explore/e18-door-b-spherical` (`E18-1`–`E18-4`) already proved that **Door B1 (per-reading spherical $\mathcal W_{\rm sph}$, `T75 (4)`–`(6)`)** is structurally closed for `F2` uniqueness:
- per-reading radial factors $g_i'(\rho_i^2)$ shatter uniqueness into an infinite continuum of admissible LMP radial weights (`E18-2`);
- 2-point symmetric laws force universal vacuity on $N \le 4$ (one-sided) / $N \le 5$ (two-sided) scalar readings (`E18-1`);
- heavy-tailed / moment-bound per-reading rules reject `5.5` on `(5.0, 6.0)` (splitting into two islands) and still preserve anti-aligned hilltops (`E18-3`).

Meanwhile, the 24 Nov rulings (`R-2026-11-24-3` type safety `T80 (6)`, `R-2026-11-24-4`/`-5` "The fluke") point to a **different** Door B class: **Door B2 — Jointly Spherical / Shared-Fluke ($\mathcal W_{\rm joint\text{-}sph}$)**, where all $2M$ whitened error coordinates across the series share *one* realized fluke scale $v$ (or radial envelope $f(\sum_i \|e_i\|^2)$), optionally with a calibrated floor $v \ge 1$.

This branch tests Door B2 **under the frequentist type-safety promise** (`R-2026-11-24-3`: $\sup_{P \in \mathcal W} P(m_0 \notin S) \le \alpha$ uniformly without uncertifiable regime switches), proving four theorems (`E19-1`–`E19-4`) and assembling the side-by-side `definition/proof.md` ledger (`E19-5`).

---

## 1. Standard mathematics first (`GOAL.md` standing rule 6)

1. **Elliptically contoured / jointly spherical linear models:** Kariya (1981), *Robustness of multivariate tests*, Ann. Statist. 9(6), 1267–1275; Anderson, Fang & Hsu (1986), *Maximum-likelihood estimates and likelihood-ratio criteria for multivariate elliptically contoured distributions*, Canad. J. Statist. 14(1), 55–59; Fang & Zhang (1990), *Generalized Multivariate Analysis*. For any radially decreasing density $f(\|e\|^2)$ on $\mathbb{R}^{2M}$, the null distribution of any scale-invariant statistic depending on $V$ only through $\hat V = V/\|V\|$ is identical to the Gaussian distribution, and the one-parameter Student-$t$ test is UMPU uniformly over all radially decreasing $f$.
2. **Characterization of Gaussian independence:** Herschel (1850), Maxwell (1860), Kac (1939), Bernstein (1941) (`T73`). A distribution on $\mathbb{R}^{2M}$ is *both* jointly spherical and independent across readings iff it is Gaussian (`L13`).
3. **Neyman structure & weak-identification conditional tests:** Lehmann & Romano (2005), *Testing Statistical Hypotheses*, Theorem 4.3.2 (exact conditional tests given a complete sufficient statistic); Kleibergen (2002), *Econometrica* 70(5); Moreira (2003), *Econometrica* 71(4) (conditional LR given $U$).
4. **Order-restricted variance LR tests:** Robertson, Wright & Dykstra (1988), *Order Restricted Statistical Inference*; Silvapulle & Sen (2005), *Constrained Statistical Inference* (restricted MLE $\hat v = \max(1, K/M)$ under $v \ge 1$).
5. **Effective sample size / participation ratio & additive monoids:** Kish (1965), *Survey Sampling* ($n_{\rm eff} = (\sum w_i)^2 / \sum w_i^2$); Aczél (1966) (`L25 (b)`).

---

## 2. Theorem `E19-1` — Jointly Spherical Rescue of `F2` Uniqueness and the Herschel–Maxwell Boundary (Wall 4)

Let $z_i = \Sigma_i^{-1/2} y_i \in \mathbb{R}^{2k_i}$ ($i = 1, \dots, N$, total $M = \sum_i k_i$) be the whitened readings (`T36`), with $z_i = \mu_i + e_i$, $\mu_i \in L_i(\phi_0)$. Define the **jointly spherical (shared-fluke) class**
$$\mathcal W_{\rm joint\text{-}sph} = \big\{ e \in \mathbb{R}^{2M} : e \stackrel{d}{=} R \cdot \Omega,\; \Omega \sim \mathrm{Unif}(S^{2M-1}) \perp R > 0 \big\}$$
(including all shared-scale mixtures $e = \sqrt{v}\,\varepsilon$ such as multivariate-$t_\nu$ / multivariate Cauchy $\nu=1$, and bounded radial laws such as uniform on a $2M$-ball).

### Statement

1. **Exactness of `t_joint` at $M \ge 2$:** At true angle $\phi_0$, orthogonal invariance of $\mathcal W_{\rm joint\text{-}sph}$ under $(e_U, e_V) \mapsto (e_U, Q e_V)$ ($Q \in O(M)$) forces $\hat V = V / \|V\| \mid (U, \|V\|) \sim \mathrm{Unif}(S^{M-1})$ identically across every law in $\mathcal W_{\rm joint\text{-}sph}$. Therefore, for the `T45` score direction $\hat a(U)$ ($Z_{T45} = \hat a(U)^\top V$),
   $$\frac{Z_{T45}^2}{K} \;\Big|\; (U, \|V\|) \sim \mathrm{Beta}\!\left(\tfrac12, \tfrac{M-1}{2}\right), \qquad t_{\rm joint}(\phi_0) = \frac{Z_{T45}}{\sqrt{(K - Z_{T45}^2)/(M-1)}} \sim t_{M-1}$$
   is **exact** at every $M \ge 2$ (no `< 6` scalar vacuity wall from `E18-1`).
2. **Rescue of `F2` uniqueness (contrast with `E18-2`):** For any radially decreasing density $f(\|e\|^2)$ and local mass perturbation $\phi = \phi_0 + \delta$,
   $$\left.\frac{\partial}{\partial \delta} \log p_\delta(\hat V \mid U, \|V\|)\right|_{\delta = 0} = \frac{-2 f'(\|U - \mu_U\|^2 + \|V\|^2)}{f(\|U - \mu_U\|^2 + \|V\|^2)} \sum_{i=1}^N V_i^\top (P_i'(\phi_0)\mu_{U,i}).$$
   Because **one** common positive scalar factor pulls outside $\sum_i$, it cancels identically in the conditional test given $(U, \|V\|)$ — eliminating the infinite radial-weight continuum of `E18-2` and selecting `t_joint` as **uniquely UMPU** on one instrument across all radially decreasing laws in $\mathcal W_{\rm joint\text{-}sph}$ (Kariya 1981). The ML curve remains $K(m) = \sum_i K_i(m)$ and the point remains `T81`'s $\arg\min K$ (keeping `5.5` on `(5, 6)`).
3. **Wall 4 (Herschel–Maxwell / Independence Price):** By Herschel–Maxwell / Kac–Bernstein, Gaussian (`L13`) is the *only* distribution in $\mathcal W_{\rm joint\text{-}sph}$ with independent readings. Moving from Gaussian to $\mathcal W_{\rm joint\text{-}sph}$ replaces independent errors with a **shared realized fluke**; under independent per-reading Cauchy scales, EIV leverage drops `t_joint` below 95%.

### Verified numerics (`test_e19_1_jointly_spherical_exact_coverage_and_wall4_control`, mixed 1D + 2D + 2D readings, $M=5$, $m_0 = 3.0$, 4000 reps)

| Error law | Class | `T45` cov | `t_joint` cov | `t_PR` cov (`E19-4`) |
| --- | --- | ---: | ---: | ---: |
| Gaussian | `L13` $\cap \mathcal W_{\rm joint\text{-}sph}$ | `0.9477` | **`0.9527`** | `0.9645` |
| Multivariate Cauchy ($\nu=1$, shared $v$) | $\mathcal W_{\rm joint\text{-}sph}$ | `0.6990` (fail) | **`0.9567`** | `0.9698` |
| Multivariate $t_3$ (shared $v$) | $\mathcal W_{\rm joint\text{-}sph}$ | `0.8555` (fail) | **`0.9480`** | `0.9653` |
| Uniform on $2M$-ball (bounded) | $\mathcal W_{\rm joint\text{-}sph}$ | `0.9570` | **`0.9515`** | `0.9623` |
| Per-reading Cauchy ($\nu=1$, indep $v_i$) | $\mathcal W_{\rm sph} \setminus \mathcal W_{\rm joint\text{-}sph}$ | `0.5403` (fail) | `0.9277` (fail) | `0.9790` |

**Premise named:** `L13` (Gaussianity) vs independence of readings (`L19` / Herschel–Maxwell): Door B2 keeps `F2` uniqueness and $M=2$ sharpness by modeling a shared fluke, not independent per-reading heavy tails.

---

## 3. Theorem `E19-2` (Wall 2) — Assumption-Free Scene A Lower Bound under $v \ge 1$ and Exact $\text{LR}_{v \ge 1}$

Under the calibrated-floor shared-scale model $e \sim \mathcal N(0, v I_{2M})$ with $v \ge 1$ (`T82 (6)`), conditional on $U$ we have $X = Z_{T45} \sim \mathcal N(0, v)$ independent of $W^2 = K - Z_{T45}^2 \sim v \chi^2_{M-1}$.

### Statement

1. **Assumption-free sharp lower bound (`E19-2a`):** For **every** measurable symmetric acceptance boundary $|X| \le B(W)$ (monotonicity NOT assumed) satisfying type safety $\sup_{v \ge 1} P_v(|X| > B(W)) \le \alpha$, let $\bar B(w_0) = \sup_{0 \le w \le w_0} B(w)$. Then for every $w_0 > 0$,
   $$\alpha \ge P_v(|X| > B(W),\, W \le w_0) \ge F_{\chi^2_{M-1}}(w_0^2 / v)\cdot 2\bar\Phi\!\big(\bar B(w_0)/\sqrt{v}\big),$$
   and hence
   $$\bar B(w_0) \;\ge\; B_{\rm low}(w_0; M, \alpha) \;:=\; \sup_{v \ge 1:\; F_{\chi^2_{M-1}}(w_0^2/v) > \alpha} \sqrt{v}\,\Phi^{-1}\!\left(1 - \frac{\alpha}{2\, F_{\chi^2_{M-1}}(w_0^2/v)}\right).$$
   At Scene A (`5.5, 5.6 ± 0.1`, $M = 2, w_0 = \sqrt{0.5} \approx 0.7071$), **`B_low = 3.824`** (achieved at $v^* = 26.10$) — **$1.95\times$ the Gaussian $1.96$**. No type-safe $v \ge 1$ rule can deliver the Gaussian width on two agreeing scalar readings.
2. **Exact restricted-scale likelihood ratio (`E19-2b`):** With $\hat v_0 = \max(1, (X^2+W^2)/M)$ and $\hat v_1 = \max(1, W^2/M)$,
   $$2\log \text{LR}_{v \ge 1} = M\log(\hat v_0 / \hat v_1) + \frac{X^2 + W^2}{\hat v_0} - \frac{W^2}{\hat v_1}.$$
   Its exact type-safe critical value $c_{\rm exact}(M, \alpha)$ is attained in the $v \to \infty$ Student-$t$ limit $c_{\rm exact} = M\log(1 + t_{M-1, 1-\alpha/2}^2 / (M-1))$ (verified by 64-node Gauss–Legendre quadrature over $v \ge 1$). Surprisingly, the simple union floor `ours34` (`T45 U t_joint`) is **strictly tighter** than exact $\text{LR}_{v \ge 1}$ on Scene A at every $M$, and already hits the exact Gaussian `1.960` floor by $M = 6$.

### Verified numerics (`test_e19_2_scene_a_lower_bound_and_exact_lr_v_ge_1`, $w_0 = \sqrt{0.5(M-1)}$, $\alpha = 0.05$)

| $M$ | $w_0$ | $B_{\rm low}$ ($v^*$) | $B_{\rm ours34}$ | $c_{\rm LR}$ ($\sup P_v$) | $B_{\rm LR}$ |
| ---: | ---: | ---: | ---: | ---: | ---: |
| `2` | `0.707` | **`3.824`** (`26.10`) | `8.985` | `10.181` (`0.0500`) | `12.368` |
| `3` | `1.000` | `1.724` (`2.40`) | `3.042` | `6.984` (`0.0500`) | `3.847` |
| `4` | `1.225` | `1.426` (`1.20`) | `2.250` | `5.905` (`0.0500`) | `2.805` |
| `6` | `1.581` | `1.217` (`1.00`) | **`1.960`** | `5.053` (`0.0500`) | `2.296` |
| `10` | `2.121` | `0.839` (`1.00`) | **`1.960`** | `4.502` (`0.0500`) | `2.122` |
| `20` | `3.082` | `0.000` (`1.00`) | **`1.960`** | `4.149` (`0.0500`) | `2.037` |

- **Scene A (`5.5, 5.6 ± 0.1`):** `T45` = `(5.42, 5.68)`, `ours34` = `(4.92, 6.18)`, `LR_{v >= 1}` = `(4.68, 6.42)`.
- **Scene B (`5.0, 6.0 ± 0.1`):** `T45` = `(5.37, 5.63)`, `ours34` = `(0.01, 11.85)`, `LR_{v >= 1}` = `(0.01, 11.85)`.

**Premise named:** `T82 (6)` / `R-2026-11-24-3` (frequentist type safety over $v \ge 1$) vs small-$M$ Scene A sharpness (`O14`).

---

## 4. Theorem `E19-3` (Wall 1) — The Hilltop + Weak-Signal + Disagreement-Widening Trilemma

We test all four natural candidates aimed at replacing Kleibergen (`T45`) so that $\chi^2(m)$ reaches zero at $m^*$ (`R-2026-11-24-4`/`-5`), widens under disagreement, stays type-safe on weak signal/noise, and kills anti-aligned hilltops (`(10, -3) & (10, -3.1)` at $m = 0.305$):

1. **Fixed-cut $F$-ratio ($F(m) = \frac{K(m) - K_{\min}}{K_{\min}/(M-1)}$ vs $F_{1, M-1, 1-\alpha}$):**
   - Kills hilltops at $M \ge 3$ (and yields $F_{\rm pos} = 10.75$ even at $M = 2$), **fails weak-signal type safety (`L2`/`T80`)**: on $M = 100$ pure-noise readings, $K(m_0) - K_{\min} = O(\sqrt{M})$ while $K_{\min}/(M-1) \to 1$, collapsing coverage to **`0.340`**.
2. **Single scalar reliability weight $\eta_{\rm share}(K(m) - K_{\min}) \le 3.841$ (`R-2026-11-24-4/-5`):**
   - With $\eta_{\rm share} = (\lambda_{\max} - \lambda_{\min})/\lambda_{\max}$, on $M = 20$ pure noise the statistic has mean **`2.945`** and 95th percentile **`9.639`**, collapsing coverage at `3.841` to **`0.723`**. Rescaling the cut to `9.639` inflates every strong-signal set by $\sqrt{9.639/3.841} = 1.58\times$.
3. **Jointly spherical conditional LR given $(U, \|V\|)$ (Neyman structure, Lehmann–Romano Thm 4.3.2):**
   - **On `domain="line"` (`LR_line`):** On one instrument, $K(\phi_0) - \lambda_{\min}(G) = \frac{1}{2}(\|V\|^2 - \|U\|^2 + \sqrt{(\|V\|^2-\|U\|^2)^2 + 4(U^\top V)^2})$ is **strictly increasing in $(U^\top V)^2$** when $(U, \|V\|)$ are held fixed. At any hilltop ($U^\top V = 0$), `LR_line` attains its **global minimum** over $\hat V \in S^{M-1}$, reviving the exact hilltop ghost (**`p_line = 0.9990`** on `(10, -3) & (10, -3.1)` at $m = 0.305$).
   - **On `domain="positive"` (`LR_pos`):** Fixes one real bug of `t_joint` — it keeps `T81`'s boundary minimum `∞` (**`p_pos(∞) = 1.0000`**, whereas `t_joint(∞) = 0.0104` rejects `T81`'s own point!). Yet on the hilltop $m = 0.305$ at $M = 2$, **`p_pos = 0.5045`** (still cannot reject the hilltop because half of $S^{M-1}$ flips the sign of $U^\top V$).
4. **Composite $v \ge 1$ Conditional LR given $U$ alone (Moreira-style without freezing $\|V\|$):**
   - At $v = 1$ (Door A Gaussian), it kills the hilltop cleanly (**`p_line = 0.0025`**, **`p_pos = 0.0025`**).
   - **Structural impossibility under $\sup_{v \ge 1}$:** Holding $U$ fixed and sending $v \to \infty$, a null draw $V \sim \mathcal N(0, v I_M)$ has $\|V\| \gg \|U\|$ with probability 1 — entering the hilltop regime itself — so $\lambda_{\min}(G) = O(\|U\|^2)$ while $K(\phi_0) = \|V\|^2 = O(v)$, driving $2\log\text{LR}_{v\ge 1} \to \infty$ in probability on `line`!
   - Numerically on `(10, -3) & (10, -3.1)` at $m = 0.305$:
     - `line`: $p_v$ rises **`0.0025` ($v=1$) $\to$ `0.3466` ($v=100$) $\to$ `0.8803` ($v=1000$) $\to$ `0.9825` ($v=10^4$)** ($\to 1$).
     - `pos`: $p_v$ rises **`0.0025` ($v=1$) $\to$ `0.4613` ($v=100$) $\to$ `0.5411` ($v=10^4$)**.

**Verdict for Wall 1:** Under frequentist type safety over unbounded shared scale $v \ge 1$ (or $\mathcal W_{\rm joint\text{-}sph}$), **Moreira's hilltop-killing mechanism is provably destroyed** — both when conditioning on $(U, \|V\|)$ and when taking $\sup_{v \ge 1}$ given $U$ alone.

---

## 5. Theorem `E19-4` (Wall 3) — Participation-Ratio Effective df $M_{\rm PR}$ and the `L19` Break

To attack the `T82 (8)` / `T83 (4)` Row 2 discontinuity of `M_nz` at `0/0` without introducing a tuning parameter or losing `L25 (b)` fixed-size additive state, define the scale-invariant **participation ratio**:
$$S_1 = \sum_{i=1}^N E_i, \qquad S_2 = \sum_{i=1}^N \frac{E_i^2}{k_i}, \qquad M_{\rm PR} = \frac{S_1^2}{S_2} \quad (0 \text{ if } S_2 = 0),$$
and replace `df = M_nz - 1` in `t_joint` by continuous `df = M_PR - 1` via `beta_cosine_sf(Z^2 / K, M_PR - 1)`.

### Statement & Verified Properties

- **Passes type safety ($\ge 95\%$) with ZERO data-snooping inflation:** By Cauchy–Schwarz on non-zero readings, $M_{\rm PR} \le M_{\rm nz}$ holds **deterministically** for every realization. Because $\mathrm{Beta}(\frac12, \frac{d}{2})$ is stochastically decreasing in $d$, $p_{\rm PR}(m) \ge p_{t_{\rm joint}}(m)$ pointwise everywhere, so $P(p_{\rm PR}(m_0) \le \alpha) \le P(p_{t_{\rm joint}}(m_0) \le \alpha) \le \alpha$ across all of $\mathcal W_{\rm joint\text{-}sph}$ (`0.962`–`0.970` in `E19-1`; even `0.979` under per-reading Cauchy!).
- **Passes exact `Z` (`L20`), `0/0`-continuity, and noise-dilution resistance:**
  - Scene A: `M_PR = 2.000000`; adding `20 × (1e-9, 1e-9)` gives **`M_PR = 2.000000`** (vs `M_nz` jumping `2 -> 22`).
  - Scene B: `M_PR = 2.0000`; adding `40` pure-noise readings gives **`M_PR = 2.0000`** (vs `M_nz = 42`).
- **Passes `L25 (b)` fixed-size additive state:** State is `(K(phi), C(phi), S1, S2)` — exact associative/commutative monoid with exact `0/0` identity.
- **Fails `L19` (mixed-strength agreeing pairs):** On two strong agreeing readings at $m \approx 5$ with a $10\times$ push-strength ratio — `(F=50, a=10)` beside `(F=5.05, a=1)` — `M_PR = 1.0204`, sending $t_{0.0204, 0.975} = 1.08 \times 10^{12}$. At $m = 1.0$ ($5\times$ off truth), `t_joint` rejects cleanly (`p = 0.0003`) while `t_PR` and `floor_PR` keep it (`p = 0.8413`)!

**Premise named:** `L19` (arbitrary signal strengths across readings) vs `T83 (4)` Row 2 (`0/0`-continuity + `L25 (b)` additive state).

---

## 6. Theorem `E19-6` — Zero-Hitting Fixed-Cut Family $\eta_{\rm share}^p \cdot (K - K_{\min})$ and the Small-$M$ Wall

Directly testing the `R-2026-11-24-4`/`-5` goal of constructing a single curve $\chi^2_{\rm eff}(m) \ge 0$ that hits zero *only* at $m^*$ (killing hilltops) and is cut at a fixed pre-data threshold (`3.841` for known $\sigma$, or $F_{1, M-1, 0.95}$ for scale-invariant shared fluke):
$$T_{p, v=1}(m) = \eta_{\rm share}^p \cdot \big(K(m) - K_{\min}\big) \le 3.841, \qquad T_{p, \rm sph}(m) = \eta_{\rm share}^p \cdot \frac{K(m) - K_{\min}}{K_{\min}/(M-1)} \le F_{1, M-1, 0.95}.$$

### Verified worst-case rejection rates $\sup_{\Delta \ge 0} P_\Delta(\text{reject true } m_0)$ (`test_e19_6_zero_hitting_fixed_cut_eta_power_wall`, 4000 reps across $\Delta \in [0, 500]$)

| $M$ | $p = 1$ ($v=1$ / scale-inv) | $p = 2$ ($v=1$ / scale-inv) | $p = 3$ ($v=1$ / scale-inv) | $p = 4$ ($v=1$ / scale-inv) | $p = 6$ ($v=1$ / scale-inv) |
| ---: | :---: | :---: | :---: | :---: | :---: |
| `2` | `0.091` / **`0.099`** | `0.079` / **`0.099`** | `0.071` / **`0.099`** | `0.065` / **`0.099`** | `0.058` / **`0.098`** |
| `4` | `0.147` / `0.215` | `0.117` / `0.194` | `0.095` / `0.174` | `0.075` / `0.159` | `0.055` / `0.139` |
| `10` | `0.215` / `0.282` | `0.128` / `0.194` | `0.084` / `0.143` | `0.057` / `0.109` | `0.045` / `0.068` |
| `40` | `0.271` / `0.310` | `0.092` / `0.129` | **`0.035`** / `0.052` | **`0.028` / `0.030`** | **`0.017` / `0.021`** |
| `100` | `0.295` / `0.326` | `0.064` / `0.081` | **`0.015` / `0.019`** | **`0.010` / `0.011`** | **`0.003` / `0.004`** |

### Structural findings
1. **Large-$M$ pass ($M \ge 40, p \ge 4$):** Hits zero only at $m^*$, kills hilltops, fixed cut, and holds $\le 5\%$ rejection across all $\Delta$ — at the cost of ~31% over-wide moderate-SNR intervals (`max_rej = 0.015` at $M=100, \Delta=500$).
2. **Exact small-$M$ pure-noise wall ($M = 2, 4$):** At $M = 2$, scale-invariant rejection stays locked at **`0.099`** (`2×` nominal `0.05`) for *every* $p \in \{1, 2, 3, 4, 6\}$. Whenever $F(m_0) > 161.4$ on pure noise at $M = 2$, the two random vectors are already nearly collinear ($\lambda_{\min}/\lambda_{\max} < 0.006 \implies \eta_{\rm share} > 0.994$), so no weight $W(\eta)$ with $W(1) = 1$ can separate that pure-noise draw from strong signal; the extra `~0.05` comes from the hilltop half ($\|V\| > \|U\|$) of pure noise. At $M = 4$, even $p = 6$ stays at `0.139`.
3. **No `F2` uniqueness:** The exponent $p$ (or weight function $W(\eta)$) is an unforced free choice.

**Premise named:** `R-2026-11-24-3` (frequentist type safety at small $M$) and `F2` (uniqueness of $W(\eta)$).

---

## 7. Theorem `E19-7` — Unconditional Shared-Fluke Hilltop Killer $R_{\rm hill} = \|V\|^2 / \|U\|^2$ (Refining `E19-3`)

`E19-3` showed that *conditional* shared-fluke tests fail to kill hilltops because conditioning either freezes $\|V\|^2 / \|U\|^2$ (given $(U, \|V\|)$) or breaks the shared-fluke symmetry by scaling $\|V\|^2 \to \infty$ at fixed $U$ (given $U$ alone).

**Unconditionally**, under $\mathcal W_{\rm joint\text{-}sph}$, $U$ and $V$ share the same realized fluke $v$ across orthogonal $M$-dimensional subspaces of $\mathbb{R}^{2M}$. Therefore, on the **full type** (mixed 1D/2D/3D, anisotropic $\Sigma_i$, subspaces $N_i$):
$$R_{\rm hill}(\phi) \;=\; \frac{\|V(\phi)\|^2}{\|U(\phi)\|^2} \;=\; \frac{K(\phi)}{E - K(\phi)} \qquad \Big(E = \sum_{i=1}^N E_i\Big)$$
satisfies:
1. **Exact $F_{M, M}$ at pure noise ($\Delta = 0$)** across all of $\mathcal W_{\rm joint\text{-}sph}$, and **stochastically $\le F_{M, M}$** for every $\Delta > 0$ (for all shared-scale Gaussian mixtures).
2. **Exact independence from $t_{\rm joint}(\phi)$** on the full type (since $\hat V \mid (U, \|V\|) \sim \mathrm{Unif}(S^{M-1})$ is independent of $(\|U\|, \|V\|)$).
3. **Zero Monte Carlo, closed-form, fixed-size `L25 (b)` additive state** `(K(phi), C(phi), E, M_nz)`.
4. **One-sided boundary safety (Chernoff / `T76`):** At $\phi \in \{0, \pi/2\}$, using the one-sided boundary score keeps `T81`'s boundary minimum $m^* = \infty$ on anti-aligned pairs (`p = 1.0`, never empty, `R-2026-11-24-4`).

### Verified numerics (`test_e19_7_unconditional_r_hill_hilltop_killer_and_boundary_safety`, Šidák split $\alpha_{\rm hill} = 0.005, \alpha_t = 0.0452$)
- **Anti-aligned hilltop `(10, -3) & (10, -3.1)` at $m = 0.305$ ($M = 2$, unknown $v > 0$):** `t_joint = 0.9991`, **`R_hill = 0.000021` $\implies$ `p_eff = 0.000209`** (hilltop killed cleanly at $M = 2$); boundary minimum $m = \infty$ kept at **`p_eff = 1.0000`**.
- **Full-type coverage ($M = 5$, mixed 1D+2D+2D, 3000 reps):** $\Delta = 0$: Gaussian `0.9430`, multiv. Cauchy `0.9543`, uniform-on-ball `0.9497`; $\Delta > 0$: `0.9543–0.9643` across all three laws (~3% strong-signal width tax).

**Premise named:** `F2` (the split parameter $\alpha_{\rm hill}$ between `t_joint` and `R_hill` is not forced), while Walls 2 (`E19-2`), 3 (`E19-4`), and 4 (`E19-1`) remain.

---

## 8. Theorem `E19-8` — Exact Pareto Frontier of $(p_t, p_{\rm hill})$ and Unconditional $\Lambda_{\rm line}$ Blow-up

1. **Unconditional $\Lambda_{\rm line} = K(m) / K_{\min}^{\rm line}$ (zero parameters):** On one instrument, $\Lambda_{\rm line}$ is a closed-form function of $(T_1, T_2) = (Z_{T45}^2/K,\; K/E)$ that hits zero at $m^*$, reduces to `t_joint` as $T_2 \to 0$, and reduces to `R_hill` at hilltops. Because $\partial\Lambda_{\rm line}/\partial T_2 > 0$, $\sup_{\Delta \ge 0} P_\Delta(\Lambda_{\rm line} > c) = P_{\Delta=0}(\Lambda_{\rm line} > c)$. However, calibrating at $\Delta = 0$ makes strong-signal width grow as $O(M^{1/4})$: `2.03×` at $M=2$, `2.25×` at $M=10$, `2.86×` at $M=40$, `3.40×` at $M=100$.
2. **Unit-Square Pareto Frontier Theorem (`E19-8`):** At $\Delta = 0$, $(p_t, p_{\rm hill}) \sim \mathrm{Unif}([0,1]^2)$ exactly. Any monotone type-safe rejection region $R \subset [0,1]^2$ with strong-signal size $w$ (at $p_{\rm hill}=1$) and hilltop threshold $h$ (at $p_t=1$) contains $[0,w]\times[0,1] \cup [0,1]\times[0,h]$, forcing
   $$(1 - w)(1 - h) \;\ge\; 1 - \alpha$$
   with equality **iff** $R$ is the exact Šidák rectangle $\{p_t \le w\} \cup \{p_{\rm hill} \le h\}$.
   - Zero width tax ($w = 0.05$) forces $h = 0$ (kills zero hilltops).
   - Fisher ($-2\log p_t - 2\log p_{\rm hill} \le 9.488$, zero parameters) lies strictly inside the frontier (`+33.9%` width tax, $z = 2.623$).
   - **Tippett** (unique symmetric Šidák point, $w = h = 0.0253$, zero parameters) lies on the frontier (`+14.1%` width tax, $z = 2.236$).
   - **Šidák** ($h = 0.005, w = 0.0452$) lies on the frontier (`+2.2%` width tax, $z = 2.003$).

---

## 9. Result `E19-9` — Saturating Additive $M_{\rm eff}$ and Strictly Type-Correct Door B2 Probe (`e19_probe.py`)

Replacing discrete `M_nz` with the saturating per-reading effective count calibrated against the known noise unit $\sigma = 1$ (`L18`):
$$M_{\rm eff} = \sum_{i=1}^N k_i \,\frac{E_i}{E_i + c k_i} \qquad (c = 1.0)$$
resolves the `0/0` jump of `M_nz` (`T82 (8)`) **without** breaking `L19` mixed-strength agreeing pairs (unlike `M_PR` in `E19-4`):
- **Deterministic type safety:** $M_{\rm eff} \le M_{\rm nz}$ holds deterministically for every realization, so both `beta_cosine_sf(Z^2/K, M_eff - 1)` and `f_sf(K/(E-K), M_eff, M_eff)` (for $K/(E-K) > 1$) are strictly conservative $\implies \ge 1 - \alpha$ coverage across all $\Delta \ge 0$, all $v \ge 1$, and all $\mathcal W_{\rm joint\text{-}sph}$ (verified `0.977–1.000` on $M = 5$ mixed 1D+2D+2D).
- **Exact `Z` (`L20`), `0/0`-continuity, and `L25 (b)` additive state:** 5-piece monoid `(K, S, C, E, M_eff)`. On `Scene A + 20 × (1e-9, 1e-9)`, interval stays identical at `(4.86, 6.23)` (`M_eff = 2.000`).
- **Passes `L19` mixed-strength:** `(50, 10) + (5.05, 1)` gives `M_eff = 1.963` and `(4.17, 6.23)`.
- **Honest `M = 1` (`[0, ∞]`) & `L5` lumping (`explore/e19_probe.py`, `tests/test_e19_probe.py`):** passes `M = 1 -> [0, ∞]`, `M = 1 + Clean 10 -> [~10, ∞]`, `1D/2D` hilltops killed while boundary `∞` is kept, `L18` over-agreement floor, perpendicular & bimodal `[0, ∞]`.
- **Canonical zero-parameter upgrade (`E19-10`):**
  1. **Zero-parameter $\chi^2$-CDF effective count:** $M_{\rm eff} = \sum_i k_i F_{\chi^2_{2 k_i}}(E_i)$ (for scalar $k_i = 1$, literally $1 - e^{-E_i/2}$) removes the free constant `c`, saturates exponentially (`M_eff = 2.00000` on `Scene A`, `Scene A + 20*(1e-9)`, `Mixed (50,10)+(5.05,1)`, and `Hilltop (10,-3)&(10,-3.1)` with zero shoulder slivers), and satisfies $F_{\chi^2_{2 k_i}}(E_i) \sim \mathrm{Unif}[0,1]$ on calibrated noise.
  2. **Asymptotically `1.960`-exact hilltop schedule:** $h(M_{\rm eff}) = \min(\alpha/2, \alpha / M_{\rm eff}^2)$ kills every hilltop as $M \to \infty$ (exponential $F_{M, M}$ tail beats polynomial $\alpha / M^2$) while driving the strong-signal width tax to **`0.00%`** (`5.88%` at $M=2$, `0.58%` at $M=6$, `0.01%` at $M=40$, `0.00%` at $M=100$, recovering exact `L11` Gaussian efficiency unlike fixed Tippett's `+14.1%`). Verified coverage $\ge 0.965$ across all 27 `(M, Delta, law)` cells in $\mathcal W_{\rm joint\text{-}sph}$.
  3. **Exact `L4` swap equivariance & `L14` `common_force` dual:** verified to machine precision (`M_eff diff = 0.00e+00`, `lo1 = 1/hi2`, `hi1 = 1/lo2`; `Clean 6 || Clean 3 -> 2.01`; `M=1 || Clean 6 -> [0, ~6]` upper bound).
  4. **`T77` zero-signal limit & `R-2026-11-24-2` interpretation:** Exact `0/0` readings add `(0, 0, 0, 0, 0)` (exact `Z`). Under $N \to \infty$ measured pure-noise readings (`T77`, $v = 1$), $\mathbb{E}[F_{\chi^2_{2 k_i}}(E_i)] = \frac12$, so $M_{\rm eff} \approx \frac12 N$, $K \approx N$, $E \approx 2N$, `R_hill -> 1`, and $\hat v = K / M_{\rm eff} \to 2.0$ (strictly conservative on pure noise, consistent with `T77`). On $N \to \infty$ *fixed-low-SNR* readings, `e19_probe` preserves the exact $O(1/\sqrt{N})$ `L11` rate with a constant width factor $\sqrt{N / M_{\rm eff}} \in (1, \sqrt{2}]$ that decays exponentially to `1.0` as per-reading SNR grows. Note also (`R-2026-11-24-2`): dividing $Z_{T45}^2$ by $\hat v$ is algebraically identical whether interpreted as inflating $\sigma^2$ or as reducing confidence in the score by $1/\hat v$ due to the realized fluke $K_{\min}$.
- **Remaining `F2` / model facts:** (1) `T82 (8)` still notes other `0/0` smoothers and polynomial decay schedules $h(M)$ exist at finite $M$; (2) `Scene B + 40 noise` (`5.27–5.74`) marks the Herschel–Maxwell boundary (`Wall 4`) between a shared fluke and independent per-reading outliers.

---

## 10. `E19-5`: Side-by-Side `definition/proof.md` Ledger — Door A vs Door B1 vs Door B2

| Premise / Gap (`proof.md`) | Door A1/A2 (`E15` / `ours35`: `T45` / `GCLR`) | Door B1 (`E18`: per-reading $\mathcal W_{\rm sph}$) | Door B2 (`E19`: shared-fluke $\mathcal W_{\rm joint\text{-}sph}$ / $v \ge 1$) |
| --- | --- | --- | --- |
| `G1` (`L13` Gaussianity) | **Requires `L13`** | **Dropped** ($\mathcal W_{\rm sph}$) | **Replaced** by shared-fluke $\mathcal W_{\rm joint\text{-}sph}$ |
| `F2` Uniqueness | **Proved** (`E15-1`: Laguerre UMPU) | **Shattered** (`E18-2`: radial continuum) | **Rescued** for `t_joint` (`E19-1`), open split $\alpha_{\rm hill}$ for `R_hill` (`E19-7`) |
| `L19` Independence / Outliers | **Passes** (independent Gaussian) | **Passes** (independent per-reading scales) | **Fails** per-reading Cauchy (`E19-1` Wall 4, Herschel–Maxwell) |
| Small-$M$ ($M = 2$ scalars) | **Sharp** (`5.42–5.68` on Scene A) | **Vacuous** for $N \le 4/5$ (`E18-1`) | **Works**, but **forced $\ge 3.824\sigma$** (`E19-2`, Scene A `4.92–6.18`) |
| Disagreement widening (`O14`) | **None** (stays tight on `5, 6`) | **Splits** `(5, 6)` into 2 islands (`E18-1`) | **Widens** `(5, 6)` around `5.5` (`0.01–11.85`) |
| `T81` point $\arg\min K$ | **Kept** | **Broken** by Cauchy score (`E18-2`) | **Kept** (boundary-safe `E19-7` keeps $m^* = \infty$ too) |
| Hilltop ghosts (`R-2026-11-24-5`) | **Killed** by Door A2 `GCLR` (`E15-3`) | **Survives** (`E18-3`: `p_line = 1.000`) | **Killed unconditionally** by `R_hill` (`E19-7`: `p = 2.1e-5` at $M=2$, zero MC; conditional tests fail `E19-3`) |
| `L25 (b)` additive state + `0/0`-cont. | **Passes** `(K, C)` (`ours35`) | **Fails** (needs raw readings) | **Passes** `(K, S, C, E, M_eff)` (`E19-9`/`E19-10`: $C^\infty$ at `0/0`, passes `L19`; `M_eff` smoother choice open under `F2`) |
| `R-2026-11-24-3` Type safety | **Passes** under `L13` | **Passes** under $\mathcal W_{\rm sph}$ | **Passes** under $\mathcal W_{\rm joint\text{-}sph}$ / $v \ge 1$ (honest `M=1 -> [0, ∞]`, zero MC) |

---

## 11. Synthesis: What E19 Achieved and What Remains Open

Following type correctness (`R-2026-11-24-3`) all the way through Door B2 resolved two of the four initial walls and isolated the exact remaining boundaries:

1. **Resolved — Hilltops (`E19-7`, `E19-8`, `E19-10`):** Unconditional $R_{\rm hill} = K/(E - K) \le_{\rm st} F_{M, M}$ + one-sided boundary score + $h(M_{\rm eff}) = \alpha / M_{\rm eff}^2$ kills hilltops even at $M = 2$ (`p = 2.1e-5`), keeps `T81`'s boundary $m^* = \infty$ (never empty), uses zero MC and additive state `(K, S, C, E, M_eff)`, and recovers exact `1.960` asymptotic width (`0.00%` tax at $M = 100$).
2. **Resolved — `0/0`-continuity + `L19` + `L25 (b)` (`E19-9`, `E19-10`):** Zero-parameter $M_{\rm eff} = \sum k_i F_{\chi^2_{2 k_i}}(E_i) \le M_{\rm nz}$ eliminates the `0/0` jump without breaking mixed-strength agreeing pairs or deterministic type safety, and passes `L4` swap, `L5` lumping, and `L14` common force (`explore/e19_probe.py`, 9/9 adversarial tests passing).
3. **Resolved — The $M = 1$ vs. $M = 2$ paradox:** Honest `M = 1 -> [0, ∞]` removes the apparent contradiction where two agreeing readings looked wider than one.
4. **Genuine remaining boundaries (named, not hidden):**
   - **Wall 2 (`E19-2`):** Under $\sup_{v \ge 1}$, $M = 2$ Scene A width is mathematically forced $\ge 3.824\sigma$ (back to `1.960` by $M = 6$).
   - **Wall 4 (`E19-1`):** By Herschel–Maxwell, shared-fluke exactness does not cover independent per-reading Cauchy outliers (`0.928`) or `Scene B + 40 noise`.
   - **`F2` finite-$M$ choices & analytic check:** Finite-$M$ smoother $F_{\chi^2_{2 k_i}}(E_i)$ and decay schedule $h(M_{\rm eff}) = \alpha / M_{\rm eff}^2$ are canonical zero-parameter picks rather than uniquely forced by `F2` (`T82 (8)`), and the data-dependent $h(M_{\rm eff})$ coverage ($\ge 0.965$ numerically across all 27 cells) awaits a closed-form analytic proof (fixed $h$ already has an exact 1-line proof).
   - **Literature link:** Directly extends Bodnar & Elster (2014, *Metrologia* 51:516) — elliptically contoured Birge-ratio inference — from direct location to full-type anisotropic EIV ratios with `0/0` weak identification and hilltop killing.
