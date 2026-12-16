# Path 2 Plan for Layer 1: Mathematical Rewrite & Lean Refactor

**Author:** Antigravity, with Can (15 December 2026)  
**Target branch:** `canvalidk/Mass-estimator-testor` @ `explore/e29-layer1-rewrite` (built atop Codex commit `703acc2`)<br>
**Pinned Lean baseline:** `canvalidk/VD-mass-estimator-lean` @ `1a98105` (52 modules in `VDMass/`, 7,376 lines; `Audit.lean`, 780 lines)  
**Intended reader:** GPT/Codex (and any human auditor) carrying out **Stage A (Mathematical Rewrite of Path 2)** and **Stage B (Lean Build & Verification)**, followed later by **Stage C (English Narrative Rewrite)**.

---

## Why this folder exists

Earlier E28 work (`explore/e28-layer1-one-body.md` and `explore/e28-clarifications.md`) produced three strong mathematical improvements (pulling `route_step` out in front, constructive 2-continuation 1-body Gram recovery, and the necessary-and-sufficient $K_n(2m)\to\infty$ exact-data limit) plus a careful pedagogical rewrite inventory — **while intentionally leaving `VD-mass-estimator-lean` untouched**.

Can's actual goal is larger and more specific:

1. **Clean up and unify `VD-mass-estimator-lean` directly under Path 2** now that the 2-body Layer 1 solution (independent bodies, shared acceleration, Newton III opposite forces, and isolated collisions) has revealed the true general architecture that was invisible when 1-body was built first.
2. **Do the mathematical rewrite of Path 2 first**, so every definition, hypothesis, proof step, and dependency boundary is verified on paper with zero overlapping or unused assumptions before changing Lean.
3. **Build and audit the streamlined Path 2 Lean repo**, preserving concrete, unfolded, raw-coordinate physical contracts in `Audit.lean` and passing full kernel replay (`leanchecker -v`) with only the three standard axioms (`propext`, `Classical.choice`, `Quot.sound`).
4. **Use the audited Path 2 Lean architecture as the exact skeleton for the later English retelling**, guaranteeing that the narrative we tell matches what is actually proved — and honestly separates what **declarative measurement requirements**, **Newton's laws**, and **declared instrument inputs** each force.

---

## Documents in this folder (read in full, in order)

| File | What it conveys in full |
| --- | --- |
| [`01_goals_and_path1_vs_path2.md`](01_goals_and_path1_vs_path2.md) | The full discussion of goals (Lean rewrite vs. narrative rewrite, assumption hygiene, audit clarity), how the 2-body solution changes the presentation of the 1-body equation into one universal Layer-1 rule, the logical analysis of **Path 1 vs. Path 2** (specifically why factoring a *declarative forcing theorem* is **not** "falling back to specializing a textbook estimation formula"), the 3-bin attribution table (Declarative / Newton / Declared Input), and Can's explicit sign-offs (`I6` finite-dimensional scope; going straight to Path 2). |
| [`02_complete_idea_inventory_I1_to_I21.md`](02_complete_idea_inventory_I1_to_I21.md) | The complete, deduplicated set of all 21 ideas (`I1`–`I21`) merged from the Lean repo audit, the 4-row Layer 1 summary, and Codex's E28 commits (`9767adc`, `703acc2`). Includes full technical specifications, exact file/line pointers, the verified proof sketch for the $k$-block `ZeroSumSupports` theorem without `0 ≤ f` (`I1`–`I3`), and explicit triage verdicts + rationale for every single ID. |
| [`03_path2_lean_blueprint_and_migration_map.md`](03_path2_lean_blueprint_and_migration_map.md) | The concrete Path 2 target architecture (**Part 1: Core Declarative Constraint-Cost Engine**, **Part 2: Newtonian Protocols on the 4-beat spine**, **Part 3: Concrete `Audit.lean` contracts**), an exhaustive **52-file migration map** accounting for every existing module in `VDMass/`, explicit scope guardrails (what *not* to over-abstract or pull into this pass), and the concrete execution checklist for Stage A (math rewrite) and Stage B (Lean build). |
| [`04_nongaussian_layer1_overview.md`](04_nongaussian_layer1_overview.md) | Companion E29 overview of **classical Layer 1 without assuming Gaussians**: the general 3-line equation for an arbitrary declared error cost $\ell_i(e)$ (with worked hard-box, Laplace, and Cauchy examples), the exact cut between Gaussian-free theorems and Gaussian-only bonuses (especially Gram compression), how all five E29 squared-error investigations close the loop on Bin 3, a scoped comparison to quantum state functions (Jump 1 vs. Jump 2), and why Stage B does not need to be delayed. |

---

## Working sequence for GPT/Codex

1. **Read all three documents in full** before drafting or coding. Do not treat this `README.md` as a substitute for the specs.
2. **Stage A · Mathematical Rewrite of Path 2 (first):**
   - Write a complete, self-contained mathematical specification of **Part 1 (Core Declarative Engine)** and **Part 2 (Newtonian Protocols: 1-body, 2-body independent, shared acceleration, Newton III opposite forces, isolated collision)** following the 4-beat spine (`I12`: Row cost $\to$ History & arc $\to$ Reuse $\to$ Compression) and incorporating all Tier-1 and Tier-2 items (`I1`, `I2`, `I3`, `I5`, `I6`, `I7`, `I8`, `I9` light, `I11`, `I12`, `I13`, `I14`, `I15`).
   - Verify every single hypothesis is load-bearing (zero unused premises like `Conditional.lean`'s `0 ≤ f, g`, zero hidden overlapping assumptions, clear 3-bin provenance on every premise).
3. **Stage B · Lean Build & Audit (second, once Stage A is solid):**
   - Refactor `VD-mass-estimator-lean` to match the Stage A blueprint exactly (see the 52-file migration map in `03_path2_lean_blueprint_and_migration_map.md`).
   - Keep `Audit.lean` concrete and unfolded; verify via `Verify.ps1` (`lake build` with warnings as errors, `Audit.lean`, per-module `leanchecker -v`, and `#print axioms`).
   - Map all existing 45 review claims (`Layer1Claims`, `TwoBodyClaims`, `CoupledBodyClaims`) plus the new claims (`I7`, `I11`, `I14`, `I15`) to their exact Lean symbols.
4. **Deferred / separate tracks (do not mix into Stage A/B):**
   - **`I4` (`T109 §1` variable-precision reveal without common fit):** valuable Phase 2 add-on module *after* the Path 2 refactor builds and passes audit.
   - **Stage C (English narrative rewrite):** rewrite `Layer1Overview.md`, `README.md`, and claim walkthroughs *after* Stage B is verified, using `I12` + `I18`–`I21` (opening with Newton's concrete problem before introducing Part 1's small declarative engine).
