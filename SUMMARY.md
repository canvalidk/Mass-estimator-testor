# E19: Door B2 — Shared-Fluke (Jointly Spherical) Class & the Four Frequentist Walls

Branch: `explore/e19-door-b-shared-fluke` (from `main` `62e0390`). Exploration only; nothing in `definition/`, `problems/`, `rulings.md`, or `met/` modified.

**Core target:** Test **Door B2** (jointly spherical / shared-fluke $\mathcal W_{\rm joint\text{-}sph}$ and calibrated-floor $v \ge 1$, distinct from `E18`'s per-reading $\mathcal W_{\rm sph}$) under frequentist type safety (`R-2026-11-24-3`), proving what it rescues from `E18` and which four walls remain forced.

## Four theorems + `proof.md` ledger (for Can & Claude to harvest)

1. **`E19-1` (Rescue of `F2` Uniqueness & Wall 4 Herschel–Maxwell Boundary):**
   - Unlike per-reading $\mathcal W_{\rm sph}$ (`E18-2`), in $\mathcal W_{\rm joint\text{-}sph}$ ($e \sim f(\sum_i \|e_i\|^2)$) one common scalar radial factor pulls outside $\sum_i$ and cancels in the conditional test given $(U, \|V\|)$, rescuing `F2` uniqueness (`t_joint` is uniquely UMPU on one instrument, Kariya 1981), keeping `T81`'s $\arg\min K$ (`5.5` on `(5, 6)`), and working at $M = 2$.
   - Verified exact `95%` coverage on mixed 1D+2D readings ($M=5$) under Gaussian (`0.9527`), shared multivariate Cauchy $\nu=1$ (`0.9567`, where `T45` collapses to `0.6990`), multivariate $t_3$ (`0.9480`), and uniform-on-ball (`0.9515`).
   - **Wall 4 (premise named: `L19` independence / Herschel–Maxwell):** Gaussian is the only law that is both jointly spherical and independent across readings; under independent per-reading Cauchy scales, `t_joint` drops to `0.9277` (`< 0.95`).
2. **`E19-2` (Wall 2 — Assumption-Free Scene A Lower Bound under $v \ge 1$ & Exact $\text{LR}_{v \ge 1}$):**
   - For **any** measurable boundary $|X| \le B(W)$ (monotonicity not assumed) with $\sup_{v \ge 1} P_v(|X| > B(W)) \le 0.05$, $\sup_{0 \le w \le w_0} B(w) \ge B_{\rm low}(w_0; M, 0.05)$. At Scene A (`5.5, 5.6 ± 0.1`, $M=2, w_0=\sqrt{0.5}$), **`B_low = 3.824`** ($1.95\times$ bell, at $v^* = 26.1$).
   - Exact restricted-scale $\text{LR}_{v \ge 1}$ (`c = 10.181`, sup at $v \to \infty$) gives `B_LR = 12.368` (Scene A `4.68–6.42`), **wider** than `ours34`'s `B_ours34 = 8.985` (`4.92–6.18`). By $M = 6$, `ours34` recovers exact `1.960`. **Premise named:** `T82 (6)` / `R-2026-11-24-3` vs small-$M$ Scene A width (`O14`).
3. **`E19-3` (Wall 1 — Hilltop + Weak-Signal + Disagreement-Widening Trilemma):**
   - Fixed-cut $F$-ratio kills hilltops but collapses on $M = 100$ pure noise (coverage `0.340`, fails `L2`/`T80`).
   - Single reliability weight $\eta_{\rm share}(K - K_{\min}) \le 3.841$ undercovers on $M = 20$ pure noise (`0.723`, $q_{95} = 9.639$).
   - Jointly spherical conditional `LR_line` given $(U, \|V\|)$ revives the exact hilltop ghost (`p_line = 0.9990` on `(10,-3)&(10,-3.1)` at $m=0.305$); `LR_pos` fixes `t_joint`'s rejection of `T81`'s boundary `∞` (`p_pos(∞) = 1.000` vs `t_joint(∞) = 0.0104`), yet still gives `p_pos(0.305) = 0.5045`.
   - Composite $v \ge 1$ CLR given $U$ alone kills the hilltop at $v = 1$ (`p = 0.0025`) but **revives it as $v \to \infty$** (`p_line -> 0.9825 -> 1`, `p_pos -> 0.5411`), because large $v$ puts null draws $\|V\| \gg \|U\|$ into the hilltop regime itself.
4. **`E19-4` (Wall 3 — Participation-Ratio Effective df $M_{\rm PR}$):**
   - $M_{\rm PR} = (\sum E_i)^2 / (\sum E_i^2/k_i) \le M_{\rm nz}$ deterministically (Cauchy–Schwarz) $\implies p_{\rm PR} \ge p_{t_{\rm joint}}$ pointwise $\implies$ exact $\ge 95\%$ type-safe coverage across $\mathcal W_{\rm joint\text{-}sph}$, exact `Z`, `0/0`-continuity (`2.000000` with `20 × 1e-9`), noise-dilution resistance (`2.0000` with `+40` noise), and `L25 (b)` additive state `(K, C, S1, S2)`.
   - **Breaks under `L19` mixed-strength agreeing pairs:** `(50, 10) + (5.05, 1)` gives `M_PR = 1.0204` ($t_{\rm crit} = 1.08 \times 10^{12}$), keeping $m = 1.0$ at `p_PR = 0.8413` (`t_joint = 0.0003`).
5. **`E19-6` (Zero-Hitting Fixed-Cut $\eta_{\rm share}^p$ Wall):** $\eta_{\rm share}^p (K - K_{\min}) \le 3.841$ and scale-invariant $\eta_{\rm share}^p F \le F_{1, M-1, 0.95}$ kill hilltops and hold $\le 5\%$ for $M \ge 40, p \ge 4$, **but** fail at small $M$: at $M=2$ scale-invariant rejection stays locked at `0.099` (`2×` nominal) for every $p \in \{1..6\}$ (because $F > 161.4$ already forces $\eta > 0.994$), at $M=4$ `p=6` stays at `0.139`, and $p$ breaks `F2` uniqueness.
6. **`E19-7` & `E19-8` (Unconditional Hilltop Killer $R_{\rm hill} = K/(E-K)$ & Exact Pareto Frontier):** Unconditionally under $\mathcal W_{\rm joint\text{-}sph}$, $R_{\rm hill}(\phi) = \|V\|^2 / \|U\|^2 \le_{\rm st} F_{M, M}$ is exact $F_{M, M}$ at $\Delta=0$ on the full type, independent of `t_joint`, zero-MC, and uses additive state `(K, C, E, M_nz)`. Kills `(10,-3)&(10,-3.1)` at $M=2$ (`p_hill = 2.1e-5`) and keeps boundary $m^* = \infty$ (`p = 1.0`). By unit-square area on $(p_t, p_{\rm hill}) \sim \mathrm{Unif}([0,1]^2)$, every monotone type-safe combination satisfies $(1-w)(1-h) \ge 1-\alpha$ with equality iff Šidák (Tippett zero-param `+14.1%`, Šidák `0.005` `+2.2%`, Fisher `+33.9%`; zero-param $\Lambda_{\rm line}$ blows up as $O(M^{1/4})$).
7. **`E19-9` & `E19-10` (Zero-Parameter $\chi^2$-CDF $M_{\rm eff}$, Asymptotic `1.960` Hilltop Schedule, & Strictly Type-Correct Door B2 Probe):** $M_{\rm eff} = \sum k_i F_{\chi^2_{2 k_i}}(E_i) \le M_{\rm nz}$ (scalar: $1 - e^{-E_i/2}$, zero free `c`) + $h(M_{\rm eff}) = \alpha / M_{\rm eff}^2$ (width tax `5.88%` at $M=2$ $\to$ `0.58%` at $M=6$ $\to$ `0.00%` at $M=100$, exact `L11` efficiency; verified $\ge 0.965$ coverage across $\mathcal W_{\rm joint\text{-}sph}$). Strictly type-correct probe (`explore/e19_probe.py`, 5-piece `L25 (b)` additive state `(K, S, C, E, M_eff)`, honest `M=1 -> [0, ∞]`, exact `L4` swap, `L5` lumping, `L14` common force) passes 9/9 adversarial tests.
8. **`E19-5`:** Full Door A (`E15`/`ours35`) vs Door B1 (`E18`) vs Door B2 (`E19`) `proof.md` ledger in `explore/e19-door-b-shared-fluke.md`.

## Files & verification

- Full report, proofs & `proof.md` ledger: `explore/e19-door-b-shared-fluke.md`
- Pure-stdlib library & Door B2 probe: `explore/e19_shared_fluke.py`, `explore/e19_probe.py`
- 16 executable tests: `python3 -m unittest -v tests/test_e19_door_b_shared_fluke.py tests/test_e19_probe.py`
