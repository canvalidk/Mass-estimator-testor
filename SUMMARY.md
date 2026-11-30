# E21: Purely Positive-Domain Smooth Sublevel-Set Probe (Door B2)

Branch: `explore/e21-positive-sublevel` (from `origin/main` `12d1216`). Exploration only; nothing in `definition/`, `problems/`, `rulings.md`, or `met/` modified.

**Bottom line:** Dropping `ours36`'s whole-line score (`S`, `C`), total-energy hill check (`E`, `p_hill`), Šidák split, and endpoint switch—and working exclusively with a **smooth sublevel set of $K(\phi)$ on the positive physical domain $[0, \infty]$**—fixes `T82 (19)` correlated-3D emptiness, `T82 (15)` opposed-pair `{0, ∞}`, and `T82 (20)–(21)` fixed-grid misses in one stroke, shrinks the carried `L25(b)` state to **2 pieces `(K(φ) on [0, π/2], M_eff)`**, and is strictly sharper than `ours36` on every agreeing/aligned benchmark.

## The rule (`explore/e21_positive_sublevel.py`)

Purely on $[0, \infty]$ ($K_+ = \min_{[0,\infty]} K$, $K_+^{\max} = \max_{[0,\infty]} K$, $\gamma_+ = K_+^{\max}/K_+$, $F_+(m) = (K(m) - K_+)/(K_+/(M_{\rm eff} - 1))$), keep $m$ at level $1-\alpha$ iff $M_{\rm eff} \le 1$, $K_+^{\max} = K_+$, or
$$K(m) - K_+ \le \chi^2_1(1-\alpha) \quad\text{or}\quad F_+(m) \le F_{1, M_{\rm eff}-1}(1-\alpha) + \frac{A(M_{\rm eff}, \alpha)}{\gamma_+ - 1},$$
where $A(M, \alpha)$ is the exact 1D closed-form central-Wishart integral (`problems/O13.md` / `T38`) calibrated on $F_{\rm whole} \ge F_+$ at $\mu = 0$ (no Monte Carlo, zero magic numbers).

## What broke & what it named

- **Whole-line $\gamma_{\rm line}$ broke on opposite-correlated 3D ($\rho_1 = +0.99, \rho_2 = -0.99$, $\mu = 1, 2$):** coverage dropped to `0.870` because peeking at negative mass $m = -1$ inflated $\gamma_{\rm line}$. Restricting to purely positive $\gamma_+ \le \gamma_{\rm line}$ restored coverage to **`0.987`** and removed negative masses from `State` entirely.
- **Layer-1 two-body composition (`lump_state` / `common_force_state`):** Composing `(K₁ □ K₂, df₁ + df₂)` in Layer 1 before applying Layer 2's E21 cut eliminates the ~20% Fisher projection tax (`width/exact_1dof = 1.031x` at strong signal) while holding `0.968–1.000` coverage across pure noise, weak signal, one-unmeasured, and shared-Cauchy regimes.
- **What survives:** 31/31 extreme adversarial cells on common/heterogeneous/correlated controls; E22 proved exact common-geometry coverage at every signal and radius; deterministic $M_{\rm eff} \le M$ nesting; exact `L3`, `L4`, `L16`, `L20`, `L25(b)`, `L5`/`L14`.
- **Open walls:** (1) E22's heterogeneous competing-fits counterexample (outside single/common-instrument scope); (2) `F2` uniqueness of Layer 2's $1/(\gamma_+ - 1)$ cut; (3) `T82 (10)` per-reading heavy-tail boundary.

## Files & verification

- Technical report: `explore/e21-positive-sublevel.md`
- Pure-stdlib probe: `explore/e21_positive_sublevel.py`
- Executable tests: `python3 -m unittest -v tests/test_e21_positive_sublevel.py`
