# E21: Purely Positive-Domain Smooth Sublevel-Set Probe (Door B2)

**Branch:** `explore/e21-positive-sublevel` (branched from `origin/main` `12d1216`). Exploration only; nothing in `definition/`, `problems/`, `rulings.md`, or `met/` modified.

## 1. Diagnosis: Why `ours36` Broke on Anti-Aligned and Correlated Data

`explore/e20-ours36-nonemptiness` proved exact single-body shared-fluke coverage for `ours36` (`T82 (22)`), while surfacing two distinct mathematical breaks on `ours36`:
1. **`T82 (19)` correlated-3D emptiness:** On a correlated 3D reading ($\rho = -49/50$, $F=(10,0,0)$, $a=(-10,0,0)$), $E = 101.01$ while $K(\phi) \in [100.00, 101.01]$ across the entire positive ray $[0,\infty]$. `ours36`'s `p_hill` compares $K(m)$ against total energy $E$—implicitly treating "negative mass / Newton II fails" as an alternative—and returns the empty set `[]`, violating `R-2026-11-24-4` and `R-2026-09-07-1`.
2. **`T82 (15)` opposed-pair boundary glitch:** On `(10,-3), (10,-3.1)`, `ours36`'s interior score $S(\phi)$ points into negative masses, rejecting $m = 10^6$ while keeping only `{0, ∞}` via an endpoint switch.

Both breaks repeat the exact structural mistake of earlier probes (`Deming` $\to$ `ours21` and `ours29` $\to$ `ours30`, `problems/O13.md`): relying on the whole-line derivative ($K'(\phi) = 0$) and whole-line / unconstrained energy ($E$, $Q$) instead of working directly on the **positive-domain residual curve $K(m)$ over $m \in [0,\infty]$**.

## 2. Standard Mathematics

- **Constrained profile $F$-test on a positive cone:** Chernoff (1954); Robertson, Wright & Dykstra (1988).
- **Weak-instrument non-pivotality:** Moreira (2003) CLR—the profile rise $K(m_0) - K_+$ scales as $O(1)$ ($\chi^2_1$) at strong signal and $O(\sqrt{M})$ at zero signal ($\mu = 0$).
- **Spherical symmetry & shared-fluke calibration:** Fisher (1925); Kariya (1981); Anderson (1955).
- **Exact $2 \times 2$ central Wishart eigenvalue-spread law:** Muirhead (1982); already derived in `problems/O13.md` (`T38`): for $M$ whitened degrees of freedom at $\mu = 0$,
  $$u = 1 - \left(\frac{\gamma - 1}{\gamma + 1}\right)^2 \sim \mathrm{Beta}\!\left(\frac{M-1}{2}, 1\right)$$
  independently of the uniform eigenvector angle $\theta \sim \mathrm{Unif}(0, \pi/2)$.

## 3. The E21 Construction

Drop `S`, `C`, `E`, `p_hill`, the Šidák split, and the endpoint switch completely. Carry only the **2-piece `L25(b)` additive monoid**:
$$\mathrm{State} = \big(K(\phi)\text{ on }[0, \pi/2],\; M_{\rm eff}\big), \qquad M_{\rm eff} = \sum_i k_i \, F_{\chi^2_{2k_i}}(E_i).$$

Define purely on the positive physical domain $[0, \infty]$:
$$K_+ = \min_{m \in [0,\infty]} K(m), \qquad K_+^{\max} = \max_{m \in [0,\infty]} K(m), \qquad \gamma_+ = \frac{K_+^{\max}}{K_+} \ge 1,$$
$$F_+(m) = \frac{K(m) - K_+}{K_+ / (M_{\rm eff} - 1)}.$$

Keep $m \in [0, \infty]$ at level $1 - \alpha$ iff $M_{\rm eff} \le 1$, or $K_+^{\max} = K_+$, or:
$$K(m) - K_+ \le \chi^2_1(1-\alpha) \quad\text{or}\quad F_+(m) \le F_{1, M_{\rm eff}-1}(1-\alpha) + \frac{A(M_{\rm eff}, \alpha)}{\gamma_+ - 1}.$$

### Exact closed-form calibration of $A(M, \alpha)$
Under $\mu = 0$ on a common instrument, $F_+(m_0) \le F_{\rm whole}(m_0) = (M-1)(\gamma - 1)\sin^2\theta$ for every $\phi_0 \in [0, \pi/2]$ (interior and boundaries $0, \infty$). With $t = u^{(M-1)/2} \sim \mathrm{Unif}(0, 1)$, $A(M, \alpha)$ is the unique root of the 1D closed-form integral:
$$\int_0^1 \frac{2}{\pi}\arccos\!\left(\min\!\left(1,\sqrt{\frac{F_{1,M-1}(1-\alpha) + A/(\gamma(t)-1)}{(M-1)(\gamma(t)-1)}}\right)\right) dt = \alpha.$$

- **Why $1/(\gamma_+ - 1)$ defeats the $\sqrt{M}$ wall:** At $\mu = 0$, $(M-1)(\gamma - 1)^2 \to 4\chi^2_2 = O(1)$ independent of $M$, so $A(M, 0.05)$ stays $O(1)$ (`3386` at $M=3$, `188.9` at $M=6$, `63.9` at $M=12$, `26.9` at $M=50$, `22.3` at $M=100$). At strong signal, $\gamma_+ \to \infty$, so $A/(\gamma_+ - 1) \to 0$ and the rule attains the **exact sharp strong-signal Student width** $F_{1, M-1}(1-\alpha)$ (`T82 (48)`) with zero Šidák tax.
- **Deterministic $M_{\rm eff} \le M$ nesting:** Both $F_{1,M-1}(1-\alpha)$ and $A(M, \alpha)$ strictly decrease in $M$, while $F_+(m)$ increases in $M$, so replacing $M$ with $M_{\rm eff} \le M$ deterministically enlarges the kept set on every dataset (same nesting mechanism as `T82 (22)`).

## 4. Benchmark Comparison vs. `ours36`

| Scene | E21 Positive Sublevel | `ours36` |
|---|---|---|
| Scene A (`5.5, 5.6`) | `[4.915, 6.183]` (sharper) | `[4.713, 6.387]` |
| Scene B (`5.0, 6.0`) | `[0.0, 11.725]` (sharper) | `[0.0, 13.872]` |
| Six agreeing ($M=6$) | `[5.429, 5.565]` (sharper) | `[5.420, 5.581]` |
| 1× 3D aligned (SNR=100) | `[4.558, 5.530]` (sharper) | `[4.534, 5.568]` |
| 1× 3D misaligned | `[2.240, ∞]` (clean ray) | `[0.0, 0.030] ∪ [2.198, 9.8e11]` |
| `T82 (19)` correlated 3D ($\rho=-0.98$) | **`[0.0, ∞]`** (non-empty) | `[]` (empty) |
| `T82 (15)` 1D opposed (`(10,-3),(10,-3.1)`) | **`[0.0, ∞]`** (no `{0,∞}` glitch) | `{0} ∪ {∞}` |
| Strong anti-aligned 3D ($M=36$) | **2 clean segments `[0, m_lo] ∪ [m_hi, ∞]`** | `{0} ∪ {∞}` |

## 5. Why Purely Positive $\gamma_+$ Was Essential (The Opposite-Correlated Breaker)

An earlier draft using whole-line $\gamma_{\rm line} = \max_{\text{line}} K / \min_{\text{line}} K$ survived 30 of 31 extreme adversarial cells (including $1000\times$ heterogeneous instruments, asymmetric pushes, shared Cauchy flukes, and $\rho = \pm 0.99$ single 3D readings), **but broke** on two opposite-correlated 3D readings ($\rho_1 = +0.99, \rho_2 = -0.99$, $\mu = 1, 2$), where coverage dropped to **`0.870`**.

Cause: $\gamma_{\rm line}$ peeked at negative masses ($m = -1$), where the $\rho_2 = -0.99$ reading blew up by $100\times$ and made $\gamma_{\rm line}$ falsely huge. Switching to purely positive-domain $\gamma_+ = \max_{[0,\infty]} K / \min_{[0,\infty]} K \le \gamma_{\rm line}$ fixed the breaker immediately (**`0.987`** at $\mu=1$, **`0.984`** at $\mu=2$) and eliminated any need to carry negative masses in `State`.

## 6. Two-Body Composition: Layer-1 `(K₁ □ K₂, df₁ + df₂)` + Layer-2 E21 Cut

Separating the lossless Layer-1 object `(K(m), df_res)` (`df_res = M - 1`) from the lossy Layer-2 cut eliminates the ~20% Fisher $\chi^2_4$ projection tax (`G27`):
- **Lumping (`L5`):** `lump_state(s1, s2)` computes `(K₁ □ K₂, df₁ + df₂)` (infimal convolution on $K$, residual degrees of freedom add: `(M₁ - 1) + (M₂ - 1) = M₁ + M₂ - 2`), then Layer 2 applies the identical E21 cut.
- **Common force (`L14`):** exact `L4` swap dual via `common_force_state`.
- **Simulation (800 sims/cell, common 3D instrument, $m_1=2, m_2=3$):**
  - Pure noise & weak signal `mu=(0,0), (1,1), (2,2), (3,3)`: **`0.996–1.000`** (fixes `T74`'s `0.84` weak-signal undercoverage).
  - One body unmeasured `mu=(0,20)`: **`0.984`** (clean one-sided bound).
  - Strong signal `mu=(50,50)`: **`0.968–0.980`** (and **`0.983`** under shared Cauchy fluke), with width ratio **`1.031×`** vs. exact 1-dof (asymptotically `1.000×`, eliminating the permanent +21%–25% Fisher projection tax).

## 7. Open Walls & `F2` Status

1. **Common-geometry vs. heterogeneous instruments:** On common-geometry instruments, E22 (`explore/e22-ours37-proof`) proved E21's exact coverage at every signal and shared error radius, and sharp strong-signal Student width; on ill-conditioned heterogeneous pairs, competing local minima can double the rejection rate to 10%.
2. **`F2` uniqueness of Layer 2:** Layer 1 `(K(m), M)` is unique and knob-free; Layer 2's $1/(\gamma_+ - 1)$ transition form is clean and zero-knob once chosen, and sits in the lossy reporting layer.
3. **Shared-fluke boundary (`T82 (10)`):** Same Door B2 boundary as `ours36` (jointly spherical errors, not independent per-reading heavy tails).
