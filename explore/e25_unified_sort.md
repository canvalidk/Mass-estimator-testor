# E25 · Unified Sort: Why One Body Locks Uniquely and Two Bodies Cannot

Can suspected that the two open problems of `ours37e` — (1) two-body Layer-2 calibration and (2) one-body finite-signal ranking uniqueness — were really two faces of one structure. E25 confirms this directly: both problems are controlled by the **geometry of the null mean set** inside Gaussian reading space and how **Layer-1 composition (`L25`, `L5`)** interacts with it.

## 1. The Structural Picture

| Aspect | One body ($H_0(m)$) | Two bodies ($H_0(M) : m_1 + m_2 = M$) |
|---|---|---|
| **Null mean set in $\mathbb{R}^{2n}$** | **Linear subspace** $L_m$ (already Zariski-closed) | **Curved nonlinear manifold** $\mathcal{M}_M = \bigcup_{s \in (0, M)} (L_s \oplus L_{M-s})$ |
| **Linear span / minimal sufficiency** | $U(m) = P_{L_m} Y$ is complete & sufficient for pushes | Span is all of $\mathbb{R}^{2n_1 + 2n_2}$ (E24); Zariski closure adds resting-body planes & negative-mass splits |
| **Layer-1 ranking (`L25` + `R-2026-11-24-5`)** | **Uniquely forced** to $D = K - k$ across mixed scales (**Theorem E25-1**; zero regularity, no `L3`/`L5` needed) | Infimal convolution $K_1 \mathbin{\square} K_2$ uniquely fixed by Layer-1 `L5` (Fenchel–Cauchy, Theorem E25-1 Part III) |
| **Layer-2 exact 95% similarity (`R-2026-12-02-4`)** | **Achievable & unique** (`ours37e`, via E24 completeness + Theorem E25-1) | **Provably impossible** alongside `T74 (6)` & positivity (**Theorem E25-2**, even for randomized tests) |
| **Layer-2 sharpest valid cut** | Exact 95.00% (`ours37e`); boundary sublevel-set impossible (**Prop. E25-1b**); near-optimal vs AMS WAP | Screened profile-supremum $T_s^{(c_0)} = D(M) + (\Delta(s) - c_0)_+$ (**Theorem E25-3**): valid $\ge 95\%$, exact `95.00%` on both E24 limits, `+0.006%` width at $c_0=16$ (`0.000%` asymptotic for adaptive $c_0$), kills $\rho > 0$ trap |

## 2. Complete Fork Sort under `TASK.md` §3

### Forced (Outcome 1)
1. **One-body Layer-1 ranking $D(m) = K(m) - k_{\min}$:** Uniquely forced (up to a positive constant) with zero regularity assumptions by shift-invariance (`R-2026-11-24-5`), best-fit zero, and `L25` re-zeroed block additivity across mixed instrument scales ([Theorem E25-1](e25_ranking_uniqueness.md)).
2. **One-body complete rule `ours37e`:** Uniquely forced (up to null sets) once Theorem E25-1 is combined with E24's bounded completeness (`explore/e24_one_body.md`) and `R-2026-12-02-4` (exact 95% on $(0, \infty)$).
3. **One-body boundary non-sublevel-set geometry:** Forced by exact 95% on $(0, \infty)$ + strong-signal interior `1.96 SE` ([Proposition E25-1b](e25_ranking_uniqueness.md)).

### Provably Impossible / Incompatible Premises (Outcome 3)
1. **Pointwise exact 95% on two bodies (`R-2026-12-02-4` on $\mathcal{M}_M$) + positivity + `T74 (6)`:** Incompatible for every measurable test, deterministic or randomized, on every fixed nonempty Gaussian design ([Theorem E25-2](e25_two_body_obstruction.md)). Any exact-similar test on $\mathcal{M}_M$ is completely blind when either body rests and on every negative-mass split $(s, M - s)$.
   - **Premise that must bend:** Restrict exact 95% equality (`R-2026-12-02-4`) to one body (and to two bodies with one known mass, `lump_known` / `common_force_known`); on two unknown bodies, the coherent Layer-2 promise is **finite-sample validity ($\ge 95\%$ everywhere)** with **sharp `95.00%` / `1.96 SE` attainment** at identified interior splits and E24's boundary limits.
2. **One-body sublevel-set kept region + exact 95% on $(0, \infty)$ + strong-signal `1.96 SE`:** Incompatible ([Proposition E25-1b](e25_ranking_uniqueness.md)).
3. **One-body UMP similar test on the positive ray:** Non-existent even conditionally at fixed $\tau$ ([Section 4](e25_ranking_uniqueness.md)).
4. **Unscreened two-body profile supremum (`sup_unr`) + strong-signal `1.96 SE` under $\rho > 0$:** Fails because of admissible orthogonal splits $s_{\mathrm{orth}}$ with $\tau_1(s_{\mathrm{orth}}) = O(1)$ ([Theorem E25-3 Part II](e25_two_body_calibration.md)).

### Open Goal Rulings / Free Layer-2 Inputs (Outcome 2)
1. **Two-body screening schedule $c_0$ in $T_s^{(c_0)} = D(M) + (\Delta(s) - c_0)_+$:** Not uniquely forced by the premises. Three clean candidates for a future harvest/ruling:
   - **Fixed $c_0 = 16$** (simplest algebraic statistic; `+0.0059%` strong-signal width, exact `95.00%` on both E24 limits, immediately kills orthogonal splits once $\Delta(s) > 16$).
   - **Conditioned-signal logarithmic $c_0(s) = 12 + 2\ln(1 + \min(\tau_1(s), \tau_2(M - s)))$** (`0.0000%` asymptotic strong-signal width tax everywhere, still exact finite-sample valid and invariant under `L3`/`L4`/`L16`/exchange).
   - **Status quo PR #8 `fitted`** (only if Can explicitly relaxes finite-sample validity on two-body boundaries; currently fails at `94.14%`).
2. **One-body `push = 0` exact `95%` vs `R-2026-09-29-4` (`T88 (5)`):** Unchanged by E25; remains a goal ruling on `main`.
3. **Heterogeneous mixed-instrument two-body speedup:** `explore/e25_methods.py` proves Theorem E25-3 in full generality (including heterogeneous mixed instruments) and implements the fast common-geometry evaluator; wiring general heterogeneous per-reading refits into `two_body_screened_sup_p` is straightforward engineering if harvested into `met/ours37e.py`.

## 3. Files on This Branch (`explore/e25-ranking-and-two-body`)

- [`SUMMARY.md`](../SUMMARY.md) — one-screen branch summary.
- [`explore/e25_ranking_uniqueness.md`](e25_ranking_uniqueness.md) — Phase 1: Theorem E25-1, shift-invariant competitors, Prop. E25-1b, and positive-ray AMS WAP power.
- [`explore/e25_two_body_obstruction.md`](e25_two_body_obstruction.md) — Phase 2 (part 1): Theorem E25-2 exact similarity obstruction & explicit PDE witness.
- [`explore/e25_two_body_calibration.md`](e25_two_body_calibration.md) — Phase 2 (part 2): Theorem E25-3 screened profile-supremum two-body Layer-2 cuts & $\rho > 0$ trap.
- [`explore/e25_methods.py`](e25_methods.py) — pure-stdlib reference implementation (competitors, AMS WAP, PDE witness, exact quadratures, `two_body_screened_sup_lump` / `common_force`).
- [`tests/test_e25_ranking_uniqueness.py`](../tests/test_e25_ranking_uniqueness.py) & [`tests/test_e25_two_body.py`](../tests/test_e25_two_body.py) — pure-stdlib pytest verification suites (10/10 passing).
