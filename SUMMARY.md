# E19: Door B2 — Shared-Fluke (Jointly Spherical) Class, Unconditional Hilltop Killing, & Strictly Type-Correct Probe

Branch: `explore/e19-door-b-shared-fluke` (from `main` `62e0390`). Exploration only; nothing in `definition/`, `problems/`, `rulings.md`, or `met/` modified.

**Bottom line:** Keeping strictly to type correctness (`R-2026-11-24-3`) inside **Door B2** ($\mathcal W_{\rm joint\text{-}sph}$ / $v \ge 1$, distinct from `E18`'s per-reading $\mathcal W_{\rm sph}$) rescues `F2` uniqueness, kills anti-aligned hilltops unconditionally at $M = 2$ with zero Monte Carlo, eliminates the `0/0` jump without breaking `L19`, and yields a single closed-form 5-piece additive-state probe ([`explore/e19_probe.py`](explore/e19_probe.py)) passing **9/9** adversarial tests (**16/16** total across both suites).

## Three core breakthroughs (for Can & Claude to harvest)

1. **Unconditional shared-fluke hilltop killer & exact Pareto frontier (`E19-7`, `E19-8`, `E19-10`):**
   - Conditional tests (`E19-3`) fail to kill hilltops because conditioning breaks the shared-fluke symmetry between $U$ and $V$. **Unconditionally**, $R_{\rm hill}(\phi) = \|V(\phi)\|^2 / \|U(\phi)\|^2 = K(\phi)/(E - K(\phi))$ is exact $F_{M,M}$ at $\Delta=0$ on the full type, $\le_{\rm st} F_{M,M}$ for all $\Delta > 0$, **exact-independent** of `t_joint`, zero-MC, and uses only additive $E = \sum E_i$. Kills `(10,-3)&(10,-3.1)` at $M=2$ (`p_hill = 2.1e-5`) while one-sided boundary score keeps `T81`'s $m^* = \infty$ (`p = 1.0`).
   - By unit-square area on $(p_t, p_{\rm hill}) \sim \mathrm{Unif}([0,1]^2)$, every monotone type-safe combination satisfies $(1-w)(1-h) \ge 1-\alpha$ with equality iff Šidák. Setting $h(M_{\rm eff}) = \min(\alpha/2, \alpha/M_{\rm eff}^2)$ kills every hilltop as $M \to \infty$ while driving the strong-signal width tax to **`0.00%`** (`5.88%` at $M=2$, `0.58%` at $M=6$, `0.00%` at $M=100$; coverage $\ge 0.965$ across all 27 `(M, Δ, law)` cells).
2. **Zero-parameter `0/0`-continuous additive count (`E19-9`, `E19-10`):**
   - $M_{\rm eff} = \sum_i k_i F_{\chi^2_{2 k_i}}(E_i) \le M_{\rm nz}$ (scalar: $1 - e^{-E_i/2}$, zero magic constants) gives exact `Z`, $C^\infty$-smoothness at `0/0` (`Scene A + 20*(1e-9)` unchanged at `4.86–6.23`), passes `L19` mixed-strength `(50,10)+(5.05,1)` (unlike `M_PR` in `E19-4`), preserves `L25 (b)` additive state `(K, S, C, E, M_eff)`, and guarantees $\ge 95\%$ coverage deterministically.
3. **Honest $M = 1 \to [0, \infty]$ & full operational probe (`explore/e19_probe.py`):**
   - Removing `ours34`'s type-safety cheat at $M = 1$ resolves the "2 agreeing readings wider than 1" paradox (`M=1: [0,∞]` $\to$ `M=2 agreeing: 4.76–6.31` $\to$ `M=6: 5.46–5.53`). Exact `L4` swap equivariance (`0.00e+00` diff), `L5` lumping (`M=1 + Clean 10 -> [~10, ∞]`), and `L14` common force (`M=1 || Clean 6 -> [0, ~6]`).

## Proved walls & boundaries (`E19-1`–`E19-6`)

- **`E19-1` (Rescue of `F2` & Wall 4):** Common radial factor cancels in $\mathcal W_{\rm joint\text{-}sph}$ (Kariya UMPU on 1 instr.; exact `95%` under multiv. Cauchy & uniform-on-ball); by Herschel–Maxwell, does not cover independent per-reading Cauchy (`0.928`) or `Scene B + 40 noise`.
- **`E19-2` (Wall 2 — Scene A floor):** Assumption-free $\sup_{v \ge 1}$ lower bound $B_{\rm low} = 3.824\sigma$ at $M=2$ (`ours34` beats exact $\text{LR}_{v\ge 1}$ at every $M$, back to `1.960` by $M=6$).
- **`E19-3` & `E19-6` (Conditional & fixed-cut walls):** Conditional LR (`LR_line`, `sup_{v>=1}` CLR) and fixed-cut $\eta_{\rm share}^p F$ fail at small $M$ (`0.099` at $M=2$ for all $p$) — which motivated the unconditional breakthrough `E19-7`.
- **`E19-4`:** Scale-free `M_PR` breaks `L19` mixed-strength pairs (`1.08e12` crit) — motivated `E19-9`/`E19-10`.
- **`E19-5`:** Side-by-side Door A (`E15`/`ours35`) vs. Door B1 (`E18`) vs. Door B2 (`E19`) `proof.md` ledger.

## Files & verification

- Full report, proofs & ledger: `explore/e19-door-b-shared-fluke.md`
- Library & strictly type-correct Door B2 probe: `explore/e19_shared_fluke.py`, `explore/e19_probe.py`
- 16 executable tests (all passing): `python3 -m unittest -v tests/test_e19_door_b_shared_fluke.py tests/test_e19_probe.py`
