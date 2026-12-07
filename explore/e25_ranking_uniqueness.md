# E25 · One-Body Ranking Uniqueness and Positive-Ray Power

This note closes the one-body ranking non-uniqueness left open by E24 (`explore/e24_concentration.md`), audits `ours37e`'s boundary sublevel-set behavior, and benchmarks its positive-ray conditional power against the Andrews–Moreira–Stock (2006) weighted average power (WAP) envelope.

## Standard mathematics first

- **Cauchy functional equation with one-sided local boundedness:** Darboux (1875); Aczél (1966), *Lectures on Functional Equations and Their Applications*, §2.1. An additive map $f : \mathbb{R}^d \to \mathbb{R}$ bounded below on a nonempty open ball is $\mathbb{R}$-linear with no continuity or measurability assumption.
- **2D strictly convex support curves:** Minkowski (1903); Blaschke (1916); Schneider (2014), *Convex Bodies: The Brunn–Minkowski Theory*, §1.7. A map $\mathbf{r} : [0, \theta_{\mathrm{arc}}] \to \mathbb{R}^2$ obeying $\langle \mathbf{u}(\theta_0), \mathbf{r}(\theta_0) \rangle > \langle \mathbf{u}(\theta_0), \mathbf{r}(\theta) \rangle$ for $\theta \ne \theta_0$ is the inverse Gauss map of a strictly convex arc and has a unique positive Stieltjes tangent measure $d\mathbf{r}(u) = 2\mathbf{t}(u)\,d\mu(u)$.
- **Stieltjes transform inversion:** Widder (1941), *The Laplace Transform*, Ch. VIII; Perron–Stieltjes inversion formula. A positive Radon measure $\tilde\nu$ on $(0, \infty)$ with $\int (1+y)^{-1} d\tilde\nu(y) < \infty$ is uniquely determined by $S(t) = \int_0^\infty (t + y)^{-1} d\tilde\nu(y)$ on any open interval of $t > 0$.
- **Fenchel–Rockafellar infimal convolution duality:** Rockafellar (1970), *Convex Analysis*, Theorem 16.4: $(g_1 \mathbin{\square} g_2)^* = g_1^* + g_2^*$ holds for arbitrary functions $g_1, g_2 : \mathbb{R} \to [0, \infty]$ without assuming convexity.
- **Conditional similar tests and weak-IV power envelopes:** Moreira (2003), *Econometrica* 71, 1027–1048; Andrews, Moreira & Stock (2006), *Econometrica* 74, 715–752; Andrews, Moreira & Stock (2007); Mikusheva (2010), *J. Econometrics* 158, 129–144; Lehmann & Romano (2005), *Testing Statistical Hypotheses*, §4.3.

---

## 1. What shift-invariance (`R-2026-11-24-5`) kills and leaves

E24 (`explore/e24_concentration.md`) showed that exact 95% coverage, `L3`/`L4`/`L16` symmetries, best-fit inclusion, and the `1.96 SE` strong-signal limit do not force the profile likelihood-ratio rise $D(m) = K(m) - k_{\min}$: the perturbed statistic
$$J_\lambda(m) = D(m)\!\left(1 + \frac{\lambda\, K(m)}{1 + |U(m)|^2 + K(m)}\right)$$
satisfies all of those properties while disagreeing with `ours37e` at finite signal.

- **What `R-2026-11-24-5` kills:** $J_\lambda$ violates shift-invariance $K \mapsto K + c$ (`R-2026-11-24-5`) because it reads the absolute curve level $K(m) = D(m) + k_{\min}$.
- **Subtle algebraic separation:** On a single common instrument with arc angle $\theta$, the identity
  $$K(\theta) = \tau(\theta) - \tfrac{1}{2} D''(\theta)$$
  recovers $k_{\min}$ from the pair $(D(\cdot), \tau(\theta))$ together! Therefore shift-invariance applies to the **Layer-1 ranking functional** $\Phi(K, m)$ (which reads only the curve $K$ up to additive constants, without $\tau$ or $k_{\min}$), while **Layer 2** uses the conditioned along-line sufficient statistic $\tau(\theta) = \|U(\theta)\|^2$ to set the exact 95% cutoff $c_\alpha(\tau, \theta)$.
- **Shift-invariance + symmetries + exact 95% + `1.96 SE` STILL do not force $D$:** Two genuinely distinct shift-invariant competitor families survive all of those checks:

### Family A: $\mathrm{PGL}_2^+(\mathbb{R})$ Möbius-invariant ratio competitors (`T_ratio`)
On a common instrument with $2\times 2$ whitened Gram matrix $S$, let $R(S) = \lambda_{\max}(S) - \lambda_{\min}(S) = \sup_{m \in \mathbb{R}} K(m) - \inf_{m \in \mathbb{R}} K(m)$ be the global real-line range of the degree-2 rational curve $K$. For any $\gamma > -1/2$, define
$$T_\gamma^{\mathrm{ratio}}(m \mid K) := D(m)\!\left(1 + \gamma\,\frac{D(m)}{R(S)}\right).$$
- Strictly shift-invariant ($S \mapsto S + c I_2$ fixes $D$ and $R$), best-fit zero, homogeneous of degree 1, piecewise algebraic (atom-free on $D > 0$, hence exact 95% everywhere when conditionally calibrated given $\tau$), exact `1.96 SE` strong-signal limit ($D/R \to 0$).
- **Exact $\mathrm{PGL}_2^+(\mathbb{R})$ Möbius invariance:** Every positive Möbius map $M = \frac{am+b}{cm+d}$ ($ad - bc > 0$) preserves $D$ and the global projective range $R$. Thus $T_\gamma^{\mathrm{ratio}}$ satisfies `L3` (units), `L4` (swap), `L5` (`lump_known`), and `L14` (`common_force_known`) simultaneously!
- **What kills it:** It **violates** `L25` re-zeroed block additivity even on a single instrument (discrepancy $0.785$ on random $3\times 2$ Gram matrices) and **violates** two-body tropical lumping (`L5`, gap $0.500$ vs $0.512$ at $R_1 = R_2 = 20, M = 2.5$).

### Family B: One-instrument `L25`-additive, ray-convex integral competitors (`Phi_mu`)
On a single isotropic common instrument ($\rho = 0$, $\theta(m) = \arctan(m/s_0) \in [0, \pi/2]$), take any finite positive Borel measure $\mu$ on $[0, \pi/2]$ with full support and symmetric first cosine moment $\int_{[0, \pi/2]} \cos(2u)\,d\mu(u) = 0$ — for example $d\mu_\lambda(u) = (1 + \lambda \sin 2u)\,du$ with $|\lambda| < 1$. Define
$$\Phi_\mu(K, \theta) := \int_{\theta^*(K)}^\theta K'(u)\,d\mu(u),$$
where $\theta^*(K) \in \arg\min_{u \in [0, \pi/2]} K(u)$.
- Strictly shift-invariant, best-fit zero, **satisfies exact `L25` re-zeroed block additivity** $\Phi_\mu(K_A + K_B) = \Phi_\mu(K_A) + \Phi_\mu(K_B) - \min(\Phi_\mu(K_A) + \Phi_\mu(K_B))$ on that instrument (verified to $3.6 \times 10^{-15}$), **ray-convex in $V = r v$** (hence atom-free on $\Phi_\mu > 0$ and exact 95% by E24's proof!), exact `1.96 SE` strong-signal limit, and strictly disagrees with $D$ whenever $d\mu \ne c\,du$.
- **What kills it:** Combining readings from **two distinct instrument scales** $s_1 \ne s_2$ under `L25` breaks best-fit zero (or, on a single instrument, curve-level `L3` scaling or `L5` `lump_known` breaks $\Phi_\mu$).

---

## 2. Theorem E25-1 (Zero-Regularity Classification and Mixed-Instrument Uniqueness of $D$)

Consider the space of residual curves $K = \sum_{j=1}^r K_j$ generated by independent isotropic common-instrument blocks of scales $s_j > 0$. Let $\Phi(K, m)$ be **any** map into $[0, \infty)$ — with **no continuity, smoothness, or measurability assumption** — obeying three Layer-1 axioms:
1. **Shift-invariance (`R-2026-11-24-5`):** $\Phi(K + c, m) = \Phi(K, m)$ for constants $c$.
2. **Best-fit zero:** $\Phi(K, m) \ge 0$, with $\Phi(K, m) = 0 \iff m \in \arg\min_{x \in [0, \infty]} K(x)$.
3. **Re-zeroed block additivity (`L25`):** For any readings $K_A, K_B$,
   $$\Phi(K_A + K_B, m) = \Phi(K_A, m) + \Phi(K_B, m) - \min_{x \in [0, \infty]} \big(\Phi(K_A, x) + \Phi(K_B, x)\big).$$

**Part I (Exact classification on one fixed instrument of scale $s_0$, arbitrary $\rho \in (-1, 1)$).**
Restricting to a single fixed instrument with arc $\theta_{\mathrm{arc}} = \arccos(-\rho) \in (0, \pi)$, there exists a unique finite positive Borel measure $\mu$ on $[0, \theta_{\mathrm{arc}}]$ with $\operatorname{supp}(\mu) = [0, \theta_{\mathrm{arc}}]$ and $\int_{[0, \theta_{\mathrm{arc}}]} \sin(\theta_{\mathrm{arc}} - 2u)\,d\mu(u) = 0$ such that
$$\Phi(K, \theta) = \int_{\theta^*(K)}^\theta K'(u)\,d\mu(u)$$
(with exact Stieltjes convention at any atom of $\mu$). For $\rho \le 0$ ($\theta_{\mathrm{arc}} \le \pi/2$), every such measure $\mu$ satisfies (1)–(3).

**Part II (Mixed-instrument uniqueness — WITHOUT assuming `L3` or `L5`!).**
If $\Phi$ satisfies (1)–(3) on sums of isotropic readings across any set of instrument scales $s > 0$ containing an accumulation point in $(0, \infty)$ (in particular, across all scales $s > 0$), then there is a single constant $C > 0$ such that for **every** mixed-instrument curve $K$ and **every** $m \in [0, \infty]$,
$$\Phi(K, m) = C\,\big(K(m) - \min_{x \in [0, \infty]} K(x)\big) = C\,D(m).$$

**Part III (Alternative single-instrument & tropical closures).**
1. On a **single** fixed instrument, adding **either** ordinal curve-level `L3` ($\Phi(K_\lambda, \lambda m) = c(\lambda)\Phi(K, m)$) **or** ordinal `L5` `lump_known` ($\Phi(K_{+m_0}, m + m_0) = c(m_0)\Phi(K, m)$) independently forces $d\nu = C\,dx$ and $\Phi = C\,D$.
2. On **strong-signal quadratics** $D(m) = \kappa(m - \hat m)^2$, any nondecreasing ranking $\Phi(D, m) = f(D(m))$ with $f(0) = 0$, $\liminf_{u\to\infty} f(u)/\sqrt{u} > 0$, and exact two-body tropical lumping $\inf_s (f(a s^2) + f(b(1-s)^2)) = f(\frac{ab}{a+b})$ (no continuity or convexity assumed) is uniquely $f(u) = C u$.

### Proof of Theorem E25-1

**Step 1 (Additivity $\Rightarrow$ $\mathbb{R}$-linearity with zero regularity).**
Fix one instrument $(s, \rho)$ with arc $\theta_{\mathrm{arc}} \in (0, \pi)$. Modulo constants, $K_S(\theta) = \text{const} + \langle \mathbf{v}, \mathbf{u}(\theta) \rangle$ where $\mathbf{u}(\theta) = (\cos 2\theta, \sin 2\theta)$ and $\mathbf{v} = \big(\frac{S_{11}-S_{22}}{2}, S_{12}\big)$ sweeps all of $\mathbb{R}^2$ as $S$ ranges over $\mathrm{PSD}_2$. Set $\Psi(\mathbf{v}, \theta) := \Phi(\mathbf{v}, \theta) - \Phi(\mathbf{v}, 0)$. Subtracting axiom (3) at $\theta$ and at $0$ cancels the re-zeroing minimum identically:
$$\Psi(\mathbf{v}_1 + \mathbf{v}_2, \theta) = \Psi(\mathbf{v}_1, \theta) + \Psi(\mathbf{v}_2, \theta) \qquad \forall\, \mathbf{v}_1, \mathbf{v}_2 \in \mathbb{R}^2.$$
The cone $C_0 = \{\mathbf{v} \in \mathbb{R}^2 : 0 \in \arg\min_{u \in [0, \theta_{\mathrm{arc}}]} \langle \mathbf{v}, \mathbf{u}(u) \rangle\}$ contains a nonempty open ball around $\mathbf{v}_0 = (-1, \frac{1}{2}\sin\theta_{\mathrm{arc}})$ (since $\theta_{\mathrm{arc}} < \pi \implies \sin\theta_{\mathrm{arc}} > 0$). On $C_0$, $\Phi(\mathbf{v}, 0) = 0$, so $\Psi(\mathbf{v}, \theta) = \Phi(\mathbf{v}, \theta) \ge 0$. By Darboux's theorem (if $|\Psi(\mathbf{h})| \le M$ on $\|\mathbf{h}\| < \delta$, approximating real $t$ by rational $q$ with $|t-q|\|\mathbf{x}\| < \delta/N$ gives $|\Psi(t\mathbf{x}) - t\Psi(\mathbf{x})| \le M/N + |t-q||\Psi(\mathbf{x})| \to 0$), $\Psi(\cdot, \theta)$ is $\mathbb{R}$-linear: there exists $\mathbf{r}(\theta) \in \mathbb{R}^2$ with $\mathbf{r}(0) = \mathbf{0}$ such that $\Psi(\mathbf{v}, \theta) = \langle \mathbf{v}, \mathbf{r}(\theta) \rangle$, and hence by axiom (2) at $\theta^*(\mathbf{v})$:
$$\Phi(\mathbf{v}, \theta) = \langle \mathbf{v}, \mathbf{r}(\theta) - \mathbf{r}(\theta^*(\mathbf{v})) \rangle.$$

**Step 2 (2D convex support curve $\Rightarrow$ integral representation).**
For every $\theta_0 \in [0, \theta_{\mathrm{arc}}]$, since $\theta_{\mathrm{arc}} < \pi$, the vector $\mathbf{v} = -\mathbf{u}(\theta_0)$ has unique minimizer $\theta_0$ on $[0, \theta_{\mathrm{arc}}]$. Axiom (2) therefore yields
$$\langle \mathbf{u}(\theta_0),\, \mathbf{r}(\theta_0) \rangle > \langle \mathbf{u}(\theta_0),\, \mathbf{r}(\theta) \rangle \qquad \forall\, \theta \ne \theta_0 \in [0, \theta_{\mathrm{arc}}].$$
For any $0 \le \theta_1 < \theta_2 \le \theta_{\mathrm{arc}}$ with $\theta_2 - \theta_1 < \pi/2$, combining $\langle \mathbf{u}(\theta_1), \Delta\mathbf{r} \rangle < 0 < \langle \mathbf{u}(\theta_2), \Delta\mathbf{r} \rangle$ forces the chord $\Delta\mathbf{r} = \mathbf{r}(\theta_2) - \mathbf{r}(\theta_1)$ to lie strictly inside the open angular wedge $(2\theta_1 + \pi/2,\, 2\theta_2 + \pi/2)$. Consequently $\mathbf{r}$ has bounded variation, its Stieltjes vector measure $d\mathbf{r}$ satisfies $\frac{d\mathbf{r}}{d|d\mathbf{r}|}(u) = \mathbf{t}(u) := (-\sin 2u, \cos 2u)$ a.e., and defining $d\mu := \frac{1}{2}|d\mathbf{r}|$ gives $\mathbf{r}(\theta) - \mathbf{r}(0) = \int_{[0, \theta]} 2\mathbf{t}(u)\,d\mu(u)$. Since $K_{\mathbf{v}}'(u) = \langle \mathbf{v}, 2\mathbf{t}(u) \rangle$, this gives $\Phi(\mathbf{v}, \theta) = \int_{\theta^*}^\theta K_{\mathbf{v}}'(u)\,d\mu(u)$. Strict best-fit zero forces $\operatorname{supp}(\mu) = [0, \theta_{\mathrm{arc}}]$. Finally, $\mathbf{v}_+ = (\cos\theta_{\mathrm{arc}}, \sin\theta_{\mathrm{arc}})$ attains its minimum simultaneously at $u = 0$ and $u = \theta_{\mathrm{arc}}$ ($\cos(2u - \theta_{\mathrm{arc}}) \ge \cos\theta_{\mathrm{arc}}$), so $\Phi(\mathbf{v}_+, 0) = \Phi(\mathbf{v}_+, \theta_{\mathrm{arc}}) = 0$ forces
$$0 = \langle \mathbf{v}_+, \mathbf{r}(\theta_{\mathrm{arc}}) - \mathbf{r}(0) \rangle = 2\int_{[0, \theta_{\mathrm{arc}}]} \sin(\theta_{\mathrm{arc}} - 2u)\,d\mu(u).$$
This proves Part I.

**Step 3 (Mixed-instrument `L25` $\Rightarrow$ universal mass measure $\nu$ and endpoint constants $A_0, A_\infty$).**
For isotropic scale $s > 0$, $\theta_s(x) = \arctan(x/s)$ maps $(0, \infty) \to (0, \pi/2)$ with $\theta_s'(x) = \frac{s}{s^2+x^2}$. Pull $\mu_s|_{(0, \pi/2)}$ back to the positive Radon measure $d\nu_s(x) := \frac{1}{\theta_s'(x)} d(T_s^{-1}_* \mu_s)(x)$ on $(0, \infty)$, so $\int_{m^*}^m K'(x)\,d\nu_s(x) = \Phi(K, m)$ for interior points, and write $a_s := \mu_s(\{0\})$, $b_s := \mu_s(\{\pi/2\})$.

For any two scales $s_1, s_2$ and any $m_0 \in (0, \infty)$, construct $K_1 \in \mathcal{K}_{s_1}$ and $K_2 \in \mathcal{K}_{s_2}$ by
$$K_1(m) = c\sin^2(\theta_1(m) - \theta_1(m_0)) \pm \frac{\sin(2(\theta_1(m)-\theta_1(m_0)))}{2\theta_1'(m_0)}, \quad K_2(m) = c\sin^2(\theta_2(m) - \theta_2(m_0)) \mp \frac{\sin(2(\theta_2(m)-\theta_2(m_0)))}{2\theta_2'(m_0)}$$
(shifted into $\mathrm{PSD}_2$). For large $c$, $m_0$ is the unique global minimizer of $K_1 + K_2$ on $[0, \infty]$, with $K_1'(m_0) = \pm 1, K_2'(m_0) = \mp 1$. By axioms (2)–(3), $F(m) := \Phi(K_1, m) + \Phi(K_2, m) \ge F(m_0)$ for all $m$. Evaluating $F(m_0 + \varepsilon) - F(m_0) \ge 0$ for both sign choices gives $|\nu_{s_1}((m_0, m_0+\varepsilon]) - \nu_{s_2}((m_0, m_0+\varepsilon])| \le C\varepsilon (\nu_{s_1} + \nu_{s_2})((m_0, m_0+\varepsilon])$, and similarly for atoms at $m_0$. By Besicovitch differentiation with respect to $\nu_{s_1} + \nu_{s_2}$, $\nu_{s_1} = \nu_{s_2} =: \nu$ identically on $(0, \infty)$. Repeating the same construction at $m_0 = 0$ and $m_0 = \infty$ (via $r = 1/m$) forces $a_s s = A_0$ and $b_s / s = A_\infty$ for constants $A_0, A_\infty \ge 0$.

**Step 4 (Stieltjes-transform ODE $\Rightarrow$ $A_0 = A_\infty = 0$ and $d\nu(x) = C\,dx$).**
Substitute $a_s = A_0/s$, $b_s = A_\infty s$, $\cos(2\theta_s(x)) = \frac{s^2 - x^2}{s^2 + x^2}$, and $d\mu_s = \frac{s}{s^2 + x^2}\,d\nu(x)$ into $\int_{[0, \pi/2]} \cos(2u)\,d\mu_s(u) = 0$ and divide by $s$:
$$\frac{A_0}{s^2} - A_\infty + \int_0^\infty \frac{s^2 - x^2}{(s^2 + x^2)^2}\,d\nu(x) = 0.$$
Push $\nu$ forward to $\tilde\nu$ on $(0, \infty)$ under $y = x^2$ and set $t = s^2 > 0$. Since $\int_0^\infty (1 + y)^{-1} d\tilde\nu(y) = \mu_1((0, \pi/2)) < \infty$, the Stieltjes transform $S(t) := \int_0^\infty (t + y)^{-1} d\tilde\nu(y)$ is holomorphic on $\mathbb{C} \setminus (-\infty, 0]$ and satisfies $S(t) + 2t S'(t) = -\int_0^\infty \frac{t - y}{(t+y)^2}\,d\tilde\nu(y) = \frac{A_0}{t} - A_\infty$. Multiplying by $t^{-1/2}$ gives
$$\frac{d}{dt}\!\big(2 t^{1/2} S(t)\big) = A_0 t^{-3/2} - A_\infty t^{-1/2} \implies S(t) = -\frac{A_0}{t} + \frac{C_0}{\sqrt{t}} - A_\infty$$
on every component where the identity holds, hence on all of $\mathbb{C} \setminus (-\infty, 0]$ by analytic continuation from any accumulating set of scales $s > 0$. By dominated convergence, $S(t) \to 0$ as $t \to \infty$ (forcing $A_\infty = 0$) and $t S(t) \to 0$ as $t \to 0^+$ (forcing $A_0 = 0$). Thus $S(t) = C_0/\sqrt{t} = \int_0^\infty (t + y)^{-1} \frac{C_0}{\pi\sqrt{y}}\,dy$, so Perron–Stieltjes inversion forces $d\tilde\nu(y) = \frac{C_0}{\pi\sqrt{y}}\,dy$, i.e. $d\nu(x) = C\,dx$ with $C = 2C_0/\pi > 0$, and zero endpoint atoms. By `L25` additivity, $\Phi(K, m) = C(K(m) - \min K) = C\,D(m)$ extends immediately to all finite mixed-instrument sums.

**Proof of Part III.**
(1) Under ordinal curve-level `L3`, $\nu(\lambda E) = \lambda c(\lambda)\nu(E)$ forces $d\nu(x) = C x^{\alpha-1} dx$ (Haar measure on $\mathbb{R}_{>0}$), so $\int_0^{\pi/2} \cos(2u)(\tan u)^{\alpha-1} du = \int_0^{\pi/4}\cos(2u)[(\tan u)^{\alpha-1} - (\tan u)^{1-\alpha}]du = 0$ forces $\alpha = 1$; similarly ordinal `lump_known` forces $d\nu(x) = C e^{\beta x} dx$ and finiteness/endpoint-tie forces $\beta = 0$.
(2) Setting $g(x) := f(x^2)$ and taking Fenchel conjugates of $(g(\sqrt{a}\,\cdot) \mathbin{\square} g(\sqrt{b}\,\cdot))(z) = g(\sqrt{\frac{ab}{a+b}}\,z)$ yields $g^*(a^{-1/2}) + g^*(b^{-1/2}) = g^*(\sqrt{a^{-1} + b^{-1}})$. Hence $h(s) := g^*(\sqrt{s})$ satisfies Cauchy's equation $h(s_1) + h(s_2) = h(s_1 + s_2)$ and is nondecreasing. Since $\liminf_{x\to\infty} g(x)/x > 0$, $g^*(r) < \infty$ for small $r > 0$, and $h$ cannot vanish identically (or $g \equiv \infty$), so $h(s) = A s$ ($A > 0$), giving $g^{**}(x) = C x^2$ ($C = 1/(4A)$). Strict convexity of $Cx^2$ and monotonicity of $g$ then force $g(x) = C x^2$, i.e. $f(u) = C u$. $\square$

### Corollary (Uniqueness of `ours37e` on one body)
Combining Theorem E25-1 with E24's bounded completeness theorem (`explore/e24_one_body.md`): any one-body rule whose Layer-1 ranking obeys `R-2026-11-24-5`, best-fit zero, and `L25` across mixed scales, and whose Layer-2 cut achieves exact 95% coverage on $(0, \infty)$ at every push (`R-2026-12-02-4`), is **uniquely forced to be `ours37e`** up to null sets.

---

## 3. Proposition E25-1b (Boundary Sublevel-Set Impossibility)

**Claim.** No one-body decision rule on $(0, \infty)$ can simultaneously (a) achieve exact 95% coverage at every $m \in (0, \infty)$ and every push (`R-2026-12-02-4`), (b) retain the strong-signal interior `1.96 SE` limit (cutoff $\chi_{1, 0.95}^2 = 3.8415$), and (c) always report a sublevel set $\{m : K(m) - k_{\min} \le c(\text{data})\}$ of the curve $K$.

**Proof & finite witness.** Near $m \to 0^+$ at strong push ($\tau \to \infty$), the positive-ray constraint creates a $1/2$ atom at $D = 0$, forcing the conditional 95% cutoff down from $z_{0.975}^2 = 3.8415$ to the one-sided boundary cutoff $z_{0.95}^2 = 2.7055$. On a single 3D reading $F = (1.8, 0, 0), a = (10, 0, 0), \sigma_F = \sigma_a = 1$:
- $m_{\text{low}} = 10^{-4}$ has rise $D = 3.2364$ and `ours37e` $p = 0.0374$ (**rejected**),
- $m_{\text{high}} = 0.3801$ has larger rise $D = 3.5000$ and `ours37e` $p = 0.0640$ (**kept**).

A strictly cheaper mass near $0$ is rejected while a dearer interior mass is kept. (Likewise, integrated Bayes/WAP statistics from flat push `L10` fail best-fit zero because flat curves have larger integrals than sharp curves with $D > 0$.)

---

## 4. Positive-Ray Conditional Power vs. AMS (2006) WAP

At fixed $\tau = \|U\|^2 = 4.0$ ($n = 3$), exact conditional sampling of $(V \mid \|U\| = \sqrt{\tau})$ (zero interpolation error; exact 95.0% null size for every test) compares `ours37e` ($D$), `T_ratio` ($\gamma = -0.5, +2$), `Phi_w` ($\lambda = \pm 0.8$), and the exact 3D positive-ray Andrews–Moreira–Stock (2006) WAP statistic using ${}_0F_1(3/2; x) = \sinh(2\sqrt{x})/(2\sqrt{x})$:

| Geometry / Null $\theta_0$ | Alternative $(\psi, r_{\text{alt}})$ | `D (ours37e)` | `Tr(-0.5)` | `Pw(+0.8)` | `Pw(-0.8)` | `WAP(r=3)` | `WAP(r=6)` |
|---|---|---:|---:|---:|---:|---:|---:|
| $\rho = 0$, interior $\theta_0 = 45^\circ$ | $\psi = 30^\circ, r = 6$ | `0.2967` | `0.2983` | `0.2985` | `0.2850` | `0.2999` | **`0.3049`** |
| $\rho = 0$, interior $\theta_0 = 45^\circ$ | $\psi = 0^\circ, r = 3$ | **`0.4402`** | `0.4390` | `0.4385` | `0.4404` | `0.4376` | `0.4312` |
| $\rho = 0$, boundary $\theta_0 = 0^\circ$ | $\psi = 45^\circ, r = 3$ | `0.4990` | `0.4992` | `0.4850` | `0.5262` | `0.5368` | **`0.5424`** |
| $\rho = 0$, boundary $\theta_0 = 0^\circ$ | $\psi = 90^\circ, r = 3$ | `0.6861` | `0.6675` | **`0.6961`** | `0.6266` | `0.6041` | `0.4545` |
| $\rho = +0.8$, $\theta_0 = 71.6^\circ$ | $\psi = 0.25\,\text{arc}, r = 3$ | `0.3116` | `0.3191` | — | — | `0.3154` | **`0.3212`** |
| $\rho = +0.8$, $\theta_0 = 71.6^\circ$ | $\psi = 0, r = 3$ | **`0.6470`** | `0.6290` | — | — | `0.6408` | `0.5860` |

**Takeaway:** No UMP similar test exists on the positive ray even conditionally at fixed $\tau$. At interior nulls, `ours37e` tracks the Neyman–Pearson AMS WAP envelope within `0.2–0.8 pp` across the arc; at boundary nulls ($\theta_0 = 0^\circ$), `ours37e` trades local-boundary power (`-3.8 pp` vs `WAP(r=3)` at $\psi = 45^\circ$) for distant-arc power (`+8.2 pp` at $\psi = 90^\circ$), because $D$ is a supremum over $[0, \theta_{\mathrm{arc}}]$ rather than a prior-weighted integral.

[Reproducible checks](../tests/test_e25_ranking_uniqueness.py) · [Reference implementation](e25_methods.py)
