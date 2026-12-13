# Layer 1, Layer 2, Significant Figures, and Pruning E27

**Written 2026-12-13 by Antigravity at Can's request** (from the 13 December discussion) to record the Layer 1 / Layer 2 framing, the significant-figures parallel, the distinction between lossiness and Layer-2 non-uniqueness, and a concrete guide for pruning `explore/e27-full-record-comparisons` (`8441693`, `T104`–`T115`).

> **Status & custody.** This is a framing and pruning record, **not a ruling** and **not a change to `definition/equation.md` or `definition/premises.md`**. Can's ideas and wording are attributed explicitly in §6; analysis, synthesis, and pruning recommendations are Antigravity's. Existing rulings (`R-2026-11-30-1`, `R-2026-12-02-3`–`-5`, etc.) govern.

---

## Short Version

1. **Layer 1 is the unique operational definition of mass (given the sensor's error law); Layer 2 is a lossy display query.** By [`R-2026-11-30-1`](../rulings.md#r-2026-11-30-1--the-quoted-cut-is-a-separate-lossy-reporting-layer-on-top-of-the-un-cut-object-exact-combinationcomposition-properties-belong-to-the-un-cut-object), all lossless combination and composition happen on the uncut Layer-1 evidence object (`(K(m), n)` per instrument geometry), never on quoted Layer-2 sets.
2. **Layer 2 is analogous to rounding a number to significant figures (`"5.00 kg"`).** Saying `"5.00 kg"` has always carried *two* declared display inputs: how many sig figs (confidence level `α`, e.g. `95%` vs `99%`) and which rounding convention (e.g. banker's rounding vs. round-half-up ↔ Layer-2 reporting priority such as decisive replication `T111` vs. unbiasedness `T114`). Neither display input creates two rival definitions of mass — and E27's own `T111` §4 proves two labs sharing Layer 1 with different Layer-2 quotes produce **identical pooled fits and Newtonian predictions forever**.
3. **Why E27 stalled — and how to prune it.** E27 (`T104`–`T115`) stopped applying Outcome 3 of [`TASK.md`](../TASK.md#3-the-procedure-at-a-fork) (*prune a mis-stated premise when requirements deadlock*) and instead kept testing side criteria on Layer 2. Pruning three deadlocked premises turns E27 from an open-ended tangle into a clean finish for one-body inference:
   - **Prune** bare `F2` uniqueness on Layer 2 without a declared reporting objective (`T107`, `T111`, `T114`, `T115`) → treat reporting objective as a caller display input alongside `α`, with `T111` decisive replication → `ours37e` (`T89`) as the principal branch.
   - **Prune** fixed-conflict spread (`L21`/`T30`) inside exact believed-Gaussian `S` (`T112`–`T113`) → real-world conflict widening (like Hubble tension) comes from doubting the model/systematics, which belongs to `VD-Newton`'s **haze** / assumption audit flagged by `L = min K`, not to a believed-$\Sigma$ Gaussian cut.
   - **Prune** requiring a single equivariant point inside the kept set (`T87`, `T108`).

---

## 1. The Two Layers and the Five Combination Pathways

Formally there are **two output layers** on top of declared inputs (**Stage 0 → Layer 1 → Layer 2**, per `R-2026-11-30-1`):

| Stage / Layer | Object | Role | Uniqueness status |
| --- | --- | --- | --- |
| **Stage 0 · Declared Inputs** | Raw readings $\{(\tilde{\mathbf F}_i, \tilde{\mathbf a}_i, \Sigma_i, N_i, \Delta t_i)\}$; external routes $K_{\rm ext}$; pre-declared coupled protocols ([T94](../definition/theorems/T94.md)); exact $\sigma = 0 \to$ `T1` 3-way check. | Explicit measurement & protocol inputs (never inferred from data). | Inputs (`TASK.md` branch cuts). |
| **Layer 1 · Lossless Evidence** | Uncut profile cost curve $K(m)$ + active component count $n$ (1 geometry: `(K, n)` ≡ 2×2 Gram `G` + `n`, [T91](../definition/theorems/T91.md)); per-geometry map `{(chart_g, G_g, n_g)}` for mixed instruments (`T91` §4); separate `(E_A, E_B)` + infimal convolution $K_A \mathbin{\square} K_B$ for two independent bodies ([T74](../definition/theorems/T74.md)). | **All lossless combination & composition happen here.** Never cut before combining. | **Provably unique** given the declared Gaussian/quadratic sensor error law (`L13`, `T73`, E27 `T109`; `L10`/`L19` force profiling over marginalization). |
| **Layer 2 · Lossy Reporting** | Quoted compatibility set $C_{1-\alpha}$ (interval, one-sided, split, or $(0,\infty)$, [T80](../definition/theorems/T80.md)), optional point $\hat m = \arg\min K$ ([T81](../definition/theorems/T81.md)), and leftover diagnostic $L = \min K$. | **One-way lossy human-facing display.** Never combined directly downstream (`T77`, `R-2026-11-30-1`). | **Pareto frontier** (`T107`, `T111`–`T115`) until a reporting objective is declared alongside `α`. |

### All five valid ways information combines with the equation

1. **Same body, single instrument geometry (primary scope, `R-2026-11-30-2`):** add `(K_1 + K_2, n_1 + n_2)` at Layer 1; exact `0/0` is the monoid identity `(0, 0)` (`L20`, `L25`, `T73`, `T91` §§1–3) → **exact 95%** at Layer 2 (`T89`).
2. **Same body, multiple distinct instruments (secondary scope):** pool within each geometry and carry `{(chart_g, G_g, n_g)}` at Layer 1 (`T91` §4, E27 `T105`); score using $K = \sum_g K_g$ and redraw per group at Layer 2 → **exact 95%** (`T89`).
3. **Same body + external route (density, weighing, spring):** add cost curves $K_{\rm Newton}(m) + K_{\rm ext}(m)$ at Layer 1; a resting `0/0` body adds $0$ and leaves density's `5 ± 0.5 kg` untouched ([`why_mass_cannot_be_undefined_2026-09-29.md`](motivation/why_mass_cannot_be_undefined_2026-09-29.md), `T73`).
4. **Two independent bodies (`L5` lumping / `L14` common force):** infimal convolution $K_A \mathbin{\square} K_B$ at Layer 1 ([T74](../definition/theorems/T74.md)) while keeping `(E_A, E_B)` for calibration (`T91` §5) → hits the unknown-split wall ([T92](../definition/theorems/T92.md)), so Layer 2 is **conservative ≥ 95%** (`T74` (6)–(7), [T93](../definition/theorems/T93.md)).
5. **Two physically coupled bodies (common acceleration, action–reaction, isolated collision):** linear projection with exact joint covariance $H\Sigma H^\top$ at **Stage 0** ([T94](../definition/theorems/T94.md), `met/coupled.py`), bypassing `T92` directly into one-body Layer 1 → **exact 95%** (`T89`).

---

## 2. "Lossy is Lossy" vs. Real Full-Record Walls

A recurring source of confusion is treating lossy-compression checks as if they were surprising impossibility theorems. They separate cleanly into two buckets:

### Bucket A — Just "lossy is lossy" (finding the exact lossless Layer-1 floor)
- A Layer-2 compatibility set cannot reconstruct `K(m)` for later pooling (`T77`, `R-2026-11-30-1`).
- Storing only the shifted rise `D(m) = K(m) - L` drops the floor `L` and count `n` needed for conditional calibration (`T91` §2).
- Collapsing multiple distinct instruments into one summed `(K, n)` drops the per-geometry allocation of fitted energy (`T91` §4, E27 `T105` §§1–2).
- Collapsing two independent bodies into `K_lump(M)` drops each body's separate fitted energy (`T91` §5).

None of these says lossless combination fails. They simply identify the **smallest lossless Layer-1 state** (4 numbers per instrument geometry).

### Bucket B — Genuine walls that hit even on 100% lossless full records
Even when **zero information is discarded** and the estimator receives every raw vector and covariance matrix untouched, three structural walls still hold:

1. **Two independent bodies (`T92` §4):** Even from the full lossless records of both bodies, analytic continuation in the unknown split $s$ forces any exact-95% test to reject a false total $M$ only 5% of the time whenever Body 2 sits at rest ($v = 0$), even if Body 1 is arbitrarily heavier than $M$. Nothing was lost by compression; the missing split was never present in two independent experiments.
2. **Layer-2 forward non-uniqueness (`T89` §4, `T90` §6, E27 `T107`, `T111`–`T115`):** Even going strictly *forward* from full lossless `(K, n)` on one single 3D reading at the symmetric midpoint $m = 1$, there is **no single universally best 95% cut** (unlike 1D Gaussian mean testing, where the lossy 1-bit decision `|X − μ₀| ≤ 1.96` is simultaneously unique, unbiased, shortest, and uniformly most powerful). Conditional on $U$, the residual $V$ occupies an $n$-dimensional ball and the mass domain has a boundary at $m = 0$; different 5% rejection shapes win against different push strengths (`T107`), angles (`T90` §6), repeat regimes (`T111`), and unbiasedness (`T114`).
3. **Symmetric single point inside the set (`T87` (4), E27 `T108`):** Even on one lossless anti-aligned 3D reading ($\tilde F = 10e_1, \tilde a = -10e_1$), rotation and channel-swap symmetry force any single equivariant point to $m = 1$, right inside the excluded gap of `[0, 0.014] ∪ [72.4, ∞]`.

---

## 3. The Significant-Figures Parallel (Why Mass Is Still Uniquely Defined)

Why does Layer-2 non-uniqueness feel uncomfortable at first? Because in everyday physics we want to say *"the object's mass is 5 kg."*

What `"5 kg"` has always actually meant is something like `"5.00 kg"` — a lossy display string printed from an underlying richer state up to significant figures. That parallel matches Layer 1 → Layer 2 down to the details:

| Significant-figures reporting | Mass estimator architecture |
| --- | --- |
| Keep full unrounded values through all intermediate arithmetic; round only at the end. | Keep lossless **Layer 1** (`(K, n)` per geometry) through all pooling and composition; cut to **Layer 2** only when quoting (`R-2026-11-30-1`). |
| Nobody expects `"5.0"` to reconstruct `5.0032453...` or to add cleanly without rounding drift. | Nobody expects a cut Layer-2 compatibility set to reconstruct `K(m)` (`T77`). |
| **Display input 1:** how many sig figs (`5.0` vs `5.00` vs `5.003`). | **Display input 1:** declared confidence level `1 − α` (`90%` vs `95%` vs `99%`). |
| **Display input 2:** rounding convention (*round half to even / banker's rounding* vs. *round half up* vs. *truncate*). | **Display input 2:** Layer-2 reporting priority (*unbiased* `T114` vs. *decisive-replication `ours37e`* `T111` vs. *weak-push priority* `T107`). |
| Away from ties (`5.0032`), every sensible rounding convention prints `"5.00"`. | At strong push away from boundaries ($E/\sqrt n \to \infty$), every sensible exact Layer-2 rule converges to `m̂ ± 1.96 SE`. |
| Right at a boundary tie (`5.005`), banker's rounding trades simplicity to eliminate **bias** — yet nobody claims real arithmetic lacks a unique definition. | Near `m = 0` or weak push, `T114` trades monotonicity/Comparison C to eliminate **bias** — yet two labs sharing Layer 1 feed identical physical fits and predictions forever (`T111` §4), so they do **not** have rival Newtonian mechanics (`F2`). |

### Where this goes deeper than textbook sig figs (`F1` + `T80`)
1. **No hidden exact real behind the curtain:** Under the possession argument ([`theories_and_belief.md`](motivation/theories_and_belief.md#6-the-possession-argument), `F1`), what sits behind `"5.00 ± 0.01 kg"` is *not* an unobservable infinite-digit real `5.0032453...`; it is the unique **Layer-1 evidence state `(K(m), n)`**.
2. **Honest generalization down to rest:** Sig figs secretly assume uncertainty is always a tiny bounded symmetric box `[4.995, 5.005]`. That breaks as soon as acceleration shrinks toward zero (`T80`). Layer 1 → Layer 2 is the honest generalization of sig-fig quoting that passes continuously from `5.000 ± 0.001 kg` down to one-sided rays `[L, ∞)`, split sets `[0, a] ∪ [b, ∞]`, and `(0, ∞)` at rest.
3. **One honest Layer-1 caveat (`T23`):** Layer 1's quadratic $K(m)$ is provably unique *given* the declared Gaussian sensor error law (`L13`, `T73`, E27 `T109`), while `T23` showed Gaussianity itself is stipulated rather than forced by `Z`. Under [`TASK.md`](../TASK.md), *how an instrument makes errors* belongs cleanly with the declared instrument inputs alongside $\Sigma_i$; once the sensor law is declared, Layer 1 has zero free statistical knobs.

---

## 4. Contradictory Data (`5` vs `6` / Hubble Tension) Is a Separate Issue

A second confusion in E27 came from conflating **Layer-2 reporting choices** with **contradictory data** (feeding in manufactured readings that hone in on `5 ± 0.1` and `6 ± 0.1`, like diverging Hubble/age bounds in cosmology).

- **Why cosmologists and experimentalists widen uncertainty on a 10$\sigma$ clash:** because in practice they *doubt their theory or their error model* (missing systematics, underestimated $\sigma$, or new physics).
- **Why this equation does *not* widen on `(5, 6)`:** here Newton II (`L1`), exact Gaussian tails (`L13`), and declared $\sigma$ (`L18`) are explicitly held true without doubt. Under an exact Gaussian, the difference `(y_1 − y_2)` and the average `(y_1 + y_2)/2` are mathematically independent (Kac–Bernstein, `T73` (5), `T75` (2)): even filtered strictly to extreme fluke trials where `|y_1 − y_2| ≈ 1.0`, the true mass still lands inside `5.5 ± 0.139` exactly 95% of the time.
- **What E27 (`T112`–`T113`) proved:** forcing a believed-Gaussian exact-95% interval (`S`) to also retain fixed-conflict spread (`L21`/`T30`) is **strictly inadmissible** — it keeps avoidable false masses that another exact-95% rule excludes everywhere.
- **Clean resolution:** Layer 1 already handles `(5, 6)` honestly by keeping both `K(m)` (for inference *assuming* `L1 + L13 + L18`) **and** the diagnostic leftover `L = min K = 50` beside it. Acting on a 10$\sigma$ discrepancy as evidence of unmodeled forces or miscalibrated instruments belongs outside `L18` — in `VD-Newton`'s **haze** ($\mathbf F_{\rm net} = \mathbf C_0 + \mathbf H$) and disjunctive assumption checks — not inside an exact-Gaussian believed-$\Sigma$ cut.

---

## 5. Concrete Guide for Pruning E27 (`explore/e27-full-record-comparisons`)

E27 (`8441693`, `T104`–`T115`) proved several sharp results, then stalled by continuing to invent Layer-2 trade-offs instead of pruning the deadlocked premises. When selectively harvesting E27 onto `main`, apply the cut below rather than absorbing the whole branch:

| E27 Material (`8441693`) | Recommendation | Reason |
| --- | --- | --- |
| [`T109`](https://github.com/canvalidk/Mass-estimator-testor/blob/8441693/definition/theorems/T109.md) (sensor-reveal derivation of uncut $K$) | **Harvest (Layer 1)** | Strengthens uniqueness of the uncut Layer-1 cost $K(m)$ from single-sensor reveal order and precision invariance, with no prior or loss function. |
| [`T111`](https://github.com/canvalidk/Mass-estimator-testor/blob/8441693/definition/theorems/T111.md) (decisive-replication uniqueness of `ours37e`, §4 invariance of future predictions) | **Harvest (Principal Layer-2 branch + `F2` resolution)** | Gives the cleanest single reporting objective selecting `ours37e` (`T89`) on one instrument, and §4 proves Layer-2 cut choices do not alter future pooled fits or predictions. |
| [`T107`](https://github.com/canvalidk/Mass-estimator-testor/blob/8441693/definition/theorems/T107.md), [`T108`](https://github.com/canvalidk/Mass-estimator-testor/blob/8441693/definition/theorems/T108.md), [`T112`](https://github.com/canvalidk/Mass-estimator-testor/blob/8441693/definition/theorems/T112.md), [`T114`](https://github.com/canvalidk/Mass-estimator-testor/blob/8441693/definition/theorems/T114.md), [`T115`](https://github.com/canvalidk/Mass-estimator-testor/blob/8441693/definition/theorems/T115.md) (core pruning obstructions) | **Harvest *concisely* as pruning verdicts (not open search threads)** | Together they cleanly close three dead-end premises: (1) bare Layer-2 uniqueness without a reporting input (`T107`, `T114`, `T115`); (2) fixed-conflict spread under exact Gaussian `S` (`T112`); (3) a single equivariant point inside the set (`T108`). |
| [`T105`](https://github.com/canvalidk/Mass-estimator-testor/blob/8441693/definition/theorems/T105.md) §§1–2 (mixed-instrument count witness) | **Optional / already covered in spirit by `T91` §4** | Confirms mixed-instrument lossless state requires per-geometry counts; secondary scope under `R-2026-11-30-2`. |
| [`T106`](https://github.com/canvalidk/Mass-estimator-testor/blob/8441693/definition/theorems/T106.md) (conflict-spread family $S_{\lambda,\epsilon}$), [`T113`](https://github.com/canvalidk/Mass-estimator-testor/blob/8441693/definition/theorems/T113.md) (`met/residual_order.py`), `T115` §3 rival score, `T114` §4 (`met/curvature_tail.py`), [`T110`](https://github.com/canvalidk/Mass-estimator-testor/blob/8441693/definition/theorems/T110.md) (`met/future_fits.py`), [`T104`](https://github.com/canvalidk/Mass-estimator-testor/blob/8441693/definition/theorems/T104.md) | **Prune / leave on E27 branch** | Exploratory counterexample constructions and speculative Layer-2 competitors (`met/residual_order.py`, `met/curvature_tail.py`, `met/future_fits.py`). Do **not** promote into `met/` on `main`. Once fixed-conflict spread and bare Layer-2 uniqueness are pruned, these constructions have already done their job on the branch. |

---

## 6. Can's Words (13 Dec 2026, verbatim context)

Recorded here so future sessions see the motivation for this framing in his own terms (not formal rulings unless appended to `rulings.md`):

- **On lossy operations vs. lossless walls:**
  > "ok so we keep doing lossy operations then being surprised that exact information doesn't retain? I mean that seems silly. I mean if its lossy, its lossy. That's not surprising. The thing to show would be that we can't do it a lossless way. But like its not surprising that a compatibility set doesn't convey K no?"
- **On Hubble tension / contradictory data vs. believing the theory:**
  > "ok yes the reason people reduce their confidence for hubble is specifically because they doubt their theories. whereas we specifically dont."
- **On significant figures as a declared display input:**
  > "Right I agree. Even though its a bit uncomforable. Cause we want to say that the mass of something is 5 kg. But what we mean by that has always been something like, its 5.00 and what we meant by that was 5.0032453 but 5.00 up to sig figs. So it looks like we are building up to a truly honest account of what that means. And I mean that sig fig figure seems to be an additional declared input right? there is something like that being conveyed here"
