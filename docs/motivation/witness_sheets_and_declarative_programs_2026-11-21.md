# Witness Sheets and Declarative Programs

## Inputs as Impurity, Per-Object Memory, Lazy Materialization, and Separating Process from Input

**Status:** record. Written to `inbox/` at Can's request on 21 November 2026 (Gemini session).
**Not sorted.** Placement is the sorter's call; the subject spans `Theory/witness_sheets/` and `Code/` (bearing directly on `VDfirst` schema 6 and draft PR 7).

**Attribution.** Can's questions, architectural intuitions, and the Option-B-implementing-Option-A posture are marked **[Can]** (with direct phrasing preserved where stated). The declarative-PL correspondences, formal invariants, `VDfirst` mappings, and boundary hazards are Gemini's, marked **[Gemini]**. Nothing here is ruled on beyond what Can explicitly endorsed in conversation.

**Repo states read:**
- `canvalidk/VD-docs@90383f7dfa8225e8b5496d7b3d795e13cbff3151`: `Theory/witness_sheets/witness_sheets.md`, `Theory/nobody_made_a_mistake/nobody_made_a_mistake_meaningful_substitutions.md`, `Theory/hypothesis_sets_from_traces/hypothesis_sets_from_traces_2026-11-05.md`, `Theory/theory_logical_structure/THEORY_LOGICAL_STRUCTURE_2026-11-05.md`, `Code/no_lookup_positional_locality/VD_NO_LOOKUP_RULE_RESIDUAL_LAYER_CLOSURE_d2.md`, `Code/argument_layer/VD_ARGUMENT_LAYER_FROM_LOCAL_RESIDUES_d1.md`, `Code/function_call_model/2026-09-01-function-call-model.md`, `Code/specs/vd_reduction_spec.md`, `inbox/how_the_list_works_contribution_recursion_2026-11-12.md`.
- `canvalidk/VDfirst`:
  - `main` (`7414a68`, schema 5 — `specs/2026-11-11-record-every-step.md`, `specs/2026-11-12-structured-arguments.md`);
  - `claude/hypothesis-set-view` (`198728c`, draft PR 7 — `specs/2026-11-12-hypothesis-set-view.md`, `hypothesis_set.py`);
  - `claude/braces-and-replace-at-expansion` (`58ac2cd`, schema 6 — `specs/2026-11-15-braces-and-replacement-at-expansion.md`, `member_list_demo.py`, `prediction_set.py`, `workbench.py`).

**Literature.** The declarative programming-language references in §8 (Haskell `IO`/call-by-need, Clean uniqueness types, Mercury `io`, algebraic effects and handlers, Cook's objects-as-codata, existential-type encodings, Separation Logic, Datalog IDB/EDB, and Concurrent Constraint Programming) are drawn from standard PL knowledge and were not primary-text checked during this session. Treat external citations as verified conceptual leads, not primary-source checks, before outward publication.

---

## 0. Summary

1. **The live `VDfirst` collision (§1).** Schema 6 (`claude/braces-and-replace-at-expansion`) closed direct value injection at bare headwords so every value now answers an expanded definition's wording via `reduce` (`meaning_preservation`). As noted in that spec's §10, this breaks draft PR 7's `hypothesis_set.py`, which separated commitments from substitutions by operation (`inject` vs. `reduce`): `"supplied inertial mass of A" -> "2 kg"`, `"the zero vector" -> "0 N"`, and `"{-23/5 N} divided by {2 kg}" -> "-23/10 m/s^2"` now all land in `meaning_preservation` under one flat `"in the recorded context"` suffix.
2. **Inputs act like mutation in declarative PLs (§2).** Even a read-only external input breaks referential transparency in the same way mutable state does. Declarative languages quarantine it via **explicit store/world-passing** (`Reader` vs. `State`/`IO`), **algebraic effects and handlers** (pure trace raises demands; external handler owns the messy peripheral store), and **IDB/EDB + monotonic constraint stores** (rules vs. facts; contradictions surface as store inconsistency rather than overwrites).
3. **Witness sheets = separable, opaque per-object memory (§3).** Declarative encodings of OOP split an object into three parts that match VD directly: **identity/pointer** (the object arguments `A`, `s1`, `s2` already in `VDfirst` schema 5), **separable opaque memory** (Cook's codata/existential encapsulation + Separation Logic's `sheet:A * sheet:s1 * sheet:s2`, so unorganized prose on paper stays completely hidden from trace structure), and **external interface/typeclass** (VD entries and meta-object entries specifying completeness and coherence).
4. **Implement Option B, pretend Option A = lazy materialization (§4).** Growing/allocating witness sheets on demand during a trace (Option B) while treating them ontologically and epistemologically as already-complete, fixed scene memory $W^*$ (Option A) is the exact pattern of **call-by-need thunk memoization** and **monotonic store refinement** ($W_0 \sqsubseteq W_1 \sqsubseteq \dots \sqsubseteq W_n \sqsubseteq W^*$). That hybrid posture is what generates the **"it is actually there"** effect, and it stays legally valid under **monotonicity (append-only, no overwrites) + order-independence**.
5. **Process vs. input discriminant (§5).** Under this model, both arithmetic and value replacement remain meaningful substitutions (`reduce`), distinguished by **whether the step dereferenced witness-sheet memory (`Read/Force(Memory[obj])`) or ran on the empty heap (`emp`, sheet-blind)**. At issue time, `hypothesis_set.py` audits the trace as Option A against the frozen final sheets $W_{\text{final}}$ — splitting every sheet-backed substitution into a re-probeable **reading substitution** on `(stimulus, W_final[obj])` plus a **scene-fidelity commitment** on `W_final[obj]`, while keeping sheet-blind re-probes as a falsifiable check against smuggling.
6. **Key hazard (§6.1).** Lazily appending newly observed *scene testimony* onto `sheet:A` preserves the Option-A reading; writing a *theory-derived result* (e.g., an E10 mass estimate) back onto `sheet:A` as raw testimony recreates E10 circularity. Derived caches must stay provenance-tagged and distinct from raw witness testimony.

---

## 1. The concrete problem in `VDfirst` (schema 6 + draft PR 7) [Gemini]

Between 11 and 16 November 2026, `VDfirst` went through four rapid architectural steps:

1. **Record every step** (`claude/record-every-step`, schema 3): every trace-changing event (`trace`, `expand`, `recall`, `flatten`, `inject`, `reduce`, `clean`) records frozen evidence, separating **Production** (`prediction_set.py`), **Organization** (`hypothesis_set.py`), and **Testing**.
2. **Structured arguments and pattern clauses** (`claude/structured-arguments`, schema 5, merged to `main`): lists (`[A:spring:s1,R:spring:s2,A:gravity:A]`), tagged values (`A:x`, `R:x`, `spring:s`), and pattern heads (`[]`, `[m|rest]`) move recursion and action/reaction dispatch onto forced entry applications.
3. **Hypothesis-set view** (`claude/hypothesis-set-view`, draft PR 7): `hypothesis_set.py` sorts an issued result's support into prediction $p$, `TheoryStep` (`only`/`forced`/`judged`), and `Member` (`supplied_input -> commitment`, `meaning_preservation -> substitution`, `left_unexpanded -> reading`, `judged -> definition_choice`).
4. **Braces and replacement at expansion** (`claude/braces-and-replace-at-expansion`, schema 6, `58ac2cd`): closes direct value injection at bare headwords. `inject` now accepts only a **fuller call** of the demanded headword (`contribution_A -> contribution_A_[...]`), and every concrete value enters by expanding a definition and replacing its wording (`expand` + optional `flatten` + `reduce`).

Schema 6's move is theoretically well-motivated: a number like `5 m/s^2` should answer the wording of a *specific* definition of `acceleration`, not a bare polysemous headword. However, it exposes a sharp classification problem documented in `specs/2026-11-15-braces-and-replacement-at-expansion.md` §10 ("Telling a value from arithmetic"):

In `member_list_demo.py` under schema 6, all three of the following are recorded as `reduce` $\to$ `meaning_preservation`:

| Step in `member_list_demo.py` | Tree shape | Command / candidate kind | Epistemic role |
|---|---|---|---|
| `"supplied inertial mass of A"` $\to$ `"2 kg"` | order-0 (nothing filled in) | `expand` + `reduce` / `meaning_preservation` | **Input substitution** (from scene / witness) |
| `"the zero vector"` $\to$ `"0 N"` | order-0 (nothing filled in) | `expand` + `reduce` / `meaning_preservation` | **Process operation** (no scene read) |
| `"{-23/5 N} divided by {2 kg}"` $\to$ `"-23/10 m/s^2"` | order-2 (children resolved) | `reduce` / `meaning_preservation` | **Process operation** (arithmetic) |

Two facts follow immediately:
- **Neither command (`inject` vs. `reduce`) nor tree shape (order-0 vs. order-$n$) separates process operations from input substitutions.** Order-0 demands include both scene values (`"supplied inertial mass of A"`) and pure mathematical constants (`"the zero vector"`), while non-zero-order demands can still require scene judgment (e.g., an expanded recognition wall asking whether a lab frame satisfies `inertial-frame`).
- **The current `"in the recorded context"` suffix hides the boundary.** In `workbench.py`, `question.context` is a single flat string attached to the trace, never referenced per step; `prediction_set.py` appends `"in the recorded context"` to every `meaning_preservation` statement indiscriminately. As a result, draft PR 7 (`hypothesis_set.py`) would file every supplied value as a `substitution`, leaving only fuller-call `inject`s as `commitment`s.

---

## 2. Inputs in declarative languages: why inputs act like mutation

**[Can]** asked how declarative programming languages implement objects and inputs, noting that *"an input is in some sense a mutation correct (not immutable)?"*

**[Gemini].** Yes — in the exact sense that governs purity and referential transparency.

A pure expression like `5 + 6` is timeless and self-contained: given the same local text, it means `11` on every run, in any order, and can be freely substituted anywhere. Reading an external input (`getChar()`, reading a sensor, replacing `"supplied inertial mass of A"` with `"2 kg"`) violates referential transparency in the exact same way mutable memory does:

- **External-state dependence (even for read-only inputs).** Two calls to `"supplied inertial mass of A"` without pinning which scene/sheet state is being read are not guaranteed to yield the same value; the external world changes across scenes, times, and instruments.
- **State transition on observation.** Consuming from an input stream advances the stream; going to a scene to measure an unrecorded property and writing it onto a witness sheet appends to peripheral state.

Pure declarative languages do not abolish inputs; they **quarantine impurity behind an explicit boundary** so the pure core stays immutable. Three standard patterns do this, and each illuminates a piece of the VD architecture:

### 2.1 Explicit Store / World-passing (`Reader`, `State`, `IO`, Uniqueness Types)
Languages such as Haskell (`IO`, `Reader`, `State`), Clean (uniqueness types), and Mercury (`io::di, io::uo` — destructive input / unique output world states) separate pure computation from world/memory access in the type signature itself:

- **Pure computation:** $a \to b$. Never receives a memory/world handle.
- **Read from frozen memory (`Reader`):** $\mathrm{Memory} \to a \to b$. Impure relative to the code alone, yet pure and repeatable once a specific memory snapshot is pinned.
- **Read-and-write (`State` / `IO`):** $\mathrm{Memory} \to a \to (b, \mathrm{Memory}')$. Explicitly threads a new memory state when an input advances a stream or writes newly observed data.

### 2.2 Algebraic Effects and Handlers
In effect systems (Plotkin & Pretnar; Koka, Eff, OCaml 5), the pure program does **not** hardcode how external memory is represented or accessed. Instead, it performs an abstract effect — raising a demand at the boundary — and suspends:

```text
perform Ask(prompt, obj_id)
```

An external **handler** catches the demand, consults whatever backing store it owns (a structured database, a messy paragraph scribbled on paper, a live lab measurement, or a mock/countermodel test harness), and resumes the trace with a response.

This matches `Theory/witness_sheets/witness_sheets.md` §2 almost verbatim: *"The trace doesn't depend on the witness sheet structure."* The trace raises wall demands (effects); the peripheral handler owns the paper. Notably, running a step under the **empty handler** (refusing all `Ask` effects) lets *only* pure process operations succeed — the exact PL counterpart of the sheet-blind re-probe in §5.

### 2.3 Intensional Rules vs. Extensional / Monotonic Store (Datalog & CCP)
Logic-programming and constraint-programming languages split the world into two planes:

- **IDB (Intensional Database):** fixed rules and definitions — VD's **dictionary**.
- **EDB (Extensional Database):** ground facts about one specific instance/world — VD's **witness sheets**.

In **Concurrent Constraint Programming** (Saraswat; Oz), memory is a **monotonic constraint store**. Facts are never destructively overwritten (`m = 2` silently replaced by `m = 3`); new assertions are *told* (appended) into the store, and conflicting facts drive the store into **inconsistency** — matching `witness_sheets.md` §6, where conflicting testimony on a sheet surfaces as **sheet incoherence** judged through the entries.

---

## 3. Objects in declarative languages: disorganized paper that OOP principles act on

**[Can]** framed witness sheets this way:

> *"witness sheets are supposed to behave quite like objects. The idea here is that every object will have its own witness sheet. But technically a witness sheet refers to the paper that info is written on. So think about it like this, a witness sheet is not OOP, but OOP principles would indicate that every object should have its own speratable witness sheet. The witness sheet is like disorganized collection of information that OOP principles would act on. It's very much like memory."*

**[Gemini].** Declarative languages implement OOP principles without mutable imperative classes by decomposing an "object" into **three decoupled layers**. That three-way decomposition reproduces the VD witness-sheet design almost piece for piece:

1. **Identity = Pointer / Reference (`A`, `s1`, `s2`).**
   In denotational store semantics, Erlang/Actor processes, and Oz cells, an object's identity is an opaque handle passed through pure code. Identity is distinct from value: two 2 kg blocks with identical instantaneous states still carry two distinct IDs (`A` $\neq$ `B`) and two separable pages of memory.
   - `VDfirst` schema 5 **already carries these pointers**: in `member_list_demo.py`, `A`, `B`, `s1`, `s2` inside `inertial-mass_A`, `stiffness_s1`, and `action-force_spring:s1` are object IDs.
2. **State = Separable, Opaque Memory (`Memory : ObjID -> RawBlob`).**
   Two PL ideas lock together here:
   - **Objects as codata / existential encapsulation** (Cook; Pierce & Turner: $\exists\mathrm{State}.\,(\mathrm{State},\,\mathrm{Interface})$). Encapsulation means the outside program **never sees the internal representation of `State`**. Whether `Memory[s1]` is a tidy table or disorganized prose scribbled on paper is invisible outside the boundary; the only interaction is asking a demand and receiving an answer.
   - **Separation Logic** (Reynolds; O'Hearn: $\mathrm{sheet}_A * \mathrm{sheet}_{s1} * \mathrm{sheet}_{s2}$). Each object owns a **separable** region of memory. Local reasoning (the Frame Rule) says a demand touching only `s1` needs only `Memory[s1]`, not the rest of the universe. References replace duplication: `sheet:A` says *"attached to `s1`, carries `s2`"* (pointers to `s1` and `s2`) rather than copying `s2`'s stiffness onto both `sheet:A` and `sheet:B`. When `A`'s trace and `B`'s trace both read `s2`, both dereference the same separable page `Memory[s2]`.
3. **Class / Behavior = External Interface / Typeclass.**
   In Haskell typeclasses and Clojure protocols, contracts live *outside* the data rather than inside a class struct: a typeclass specifies what operations a kind supports and what laws must hold across them. That is the exact job `witness_sheets.md` §§4–5 assigns to **entries and meta-object entries**: they define what demands a kind (`material-object`, `spring`) licenses, what makes a sheet *complete*, and what makes a sheet *coherent*, without dictating a schema for the paper itself.

### Summary mapping [Gemini]

| Declarative PL concept | VD / `VDfirst` counterpart |
|---|---|
| Pure function ($a \to b$, empty heap `emp`) | Process operation (`5 + 6 -> 11`, `{-23/5 N} divided by {2 kg} -> -23/10 m/s^2`, `"the zero vector" -> "0 N"`) |
| Object pointer / reference (`addr`) | Instance argument (`A`, `s1`, `s2` in `inertial-mass_A`, `stiffness_s1`) |
| Separable opaque heap cell (`Memory[addr]`) | One object's witness sheet (`sheet:A`, `sheet:s1`) — unstructured prose/memory |
| Separating conjunction ($h_1 * h_2$) | Per-object separability of witness sheets (OOP encapsulation on paper) |
| Typeclass / protocol + laws | Entries & meta-object entries (defining completeness & coherence of sheets) |
| Algebraic effect (`Ask`) + external handler | Wall demand in the trace + human reader consulting peripheral witness sheets |
| IDB (rules) vs. EDB (monotonic store) | Dated VD dictionary vs. append-only witness sheets |
| Call-by-need thunk update / monotonic refinement | Lazy materialization of witness sheets during a trace (§4) |

---

## 4. The hybrid posture: implement Option B, pretend Option A

Two clean architectural options were contrasted for how witness-sheet memory behaves during a single trace:
- **Option A (`Reader` — frozen heap):** witness sheets are fixed before the trace begins; the trace only reads from them.
- **Option B (`State` / monotonic store — growing heap):** the trace can append newly observed facts to a sheet or allocate a new sheet on demand mid-trace.

**[Can]** selected the exact synthesis between them:

> *"something in beteween option A and B. Tell me if this makes sense. We want to implement option B but pretend as if we implemented option A, epistimologically and ontologically. And that produces some of the, 'it is actually there' effect."*

**[Gemini].** In declarative PL theory, "implement Option B under the hood, pretend semantically that it is Option A" is a well-defined, rigorous mechanism: **call-by-need lazy materialization** (thunk memoization in Haskell/GHC) and **monotonic store refinement** (Concurrent Constraint Programming).

### 4.1 How the mechanics work
- **Ontological / semantic model (Option A):** There is a fixed, immutable, complete scene-memory $W^*$ (*"If every witness sheet were perfectly kept, you would never have to observe the scene again"*, `witness_sheets.md` §0). For any real scene, $W^*$ is too large (or infinite) to write down up front.
- **Operational implementation (Option B):** A trace starts with sparse, partial sheets $W_0 \sqsubseteq W^*$. Whenever a wall demands a property not yet written on `sheet:A`, or reachability / meta-object membership forces an object (`Earth`, `Neptune`) not yet in $W_0$, the system lazily allocates the sheet and/or appends newly witnessed testimony from the scene:

$$
W_0 \sqsubseteq W_1 \sqsubseteq W_2 \sqsubseteq \dots \sqsubseteq W_n \sqsubseteq W^*.
$$

### 4.2 Why this produces the "it is actually there" effect
Neither pure Option A nor pure Option B produces this effect on its own:
- Under **pure Option A**, every object and fact must be pre-written before any trace runs — impossible for real scenes, and incapable of *discovering* omitted objects.
- Under **pure Option B** (imperative OOP), calling `new Earth()` at step 14 merely allocates RAM at step 14; it carries no claim that Earth existed prior to the call.
- Under **B-implementing-A**, allocating `sheet:Earth` or demanding `inertial-mass` on `sheet:A` mid-trace is operationally an on-demand heap extension, but epistemologically and ontologically it is read as **forcing a page of $W^*$ that was already there**.

This maps cleanly onto three distinct VD cases:
1. **Allocated, unforced thunk:** `inertial-mass` of a material object with zero acceleration (`THEORY_LOGICAL_STRUCTURE_2026-11-05.md`). The entries commit that the slot exists on `sheet:A` (denying it breaks the account), without ever forcing its numeric bytes.
2. **Forced allocation that materializes:** `Earth` in the cup/Earth example (`witness_sheets.md` §5.1) or `Neptune` (`hypothesis_set_paper_d4.md`). Reachability forces a fresh sheet handle; inspecting the scene successfully materializes its page into $W_{k+1}$.
3. **Forced allocation that fails to materialize:** `Vulcan`. The trace forces a candidate sheet handle in $W^*$, observation finds nothing there, and the Option-A commitment is falsified.

### 4.3 The legality invariant — and what its failures diagnose
In call-by-need semantics, pretending mutable/growing Option B is pure immutable Option A is sound if and only if two conditions hold: **monotonicity** (append-only refinement of unforced holes; never overwrite an earlier fact) and **order-independence** (the order in which holes are forced does not change what gets materialized).

When that invariant holds, **replay equivalence** holds: once a trace finishes with accumulated sheets $W_{\text{final}}$, replaying the entire trace from step 0 as pure Option A (read-only `Reader` over frozen $W_{\text{final}}$) is observationally indistinguishable from the original run.

Equally useful, each way the Option-A illusion **breaks** diagnoses a genuine epistemic or physical failure:
- **Contradiction on append $\to$ Sheet incoherence:** if a newly appended fact conflicts with an earlier one under the entries, no consistent $W^*$ extends $W_{\text{final}}$ (`witness_sheets.md` §6).
- **Order-dependence $\to$ Measurement disturbance or circularity:** if answering wall 1 before wall 2 changes what testimony gets written compared to wall 2 before wall 1 (e.g., an observation disturbs the system, or force measurements are cooked to match acceleration), Option B is genuinely stateful and the Option-A reading fails.

---

## 5. Separating process operations from input substitutions in `VDfirst` [Gemini]

Under lazy B-implementing-A, schema 6's unified replacement model (`reduce`) and draft PR 7's hypothesis-set organizer (`hypothesis_set.py`) fit together cleanly without reverting schema 6 or re-allowing raw value `inject`s.

### 5.1 The discriminant: empty heap (`emp`) vs. sheet dereference
Both arithmetic and value replacement remain meaningful substitutions (`reduce`), and fuller-call `inject` stays intact. What separates a **process operation** from an **input substitution** is **whether the step touched the witness-sheet memory**:

| Step in `member_list_demo.py` (schema 6) | Memory access | Classification | Hypothesis-set output (at issue, over frozen $W_{\text{final}}$) |
|---|---|---|---|
| `"{-23/5 N} divided by {2 kg}" -> "-23/10 m/s^2"` | `emp` (none) | **Process operation** | `substitution` member only (pure step correctness) |
| `"the zero vector" -> "0 N"` | `emp` (none; `p` not even in body) | **Process operation** | `substitution` member only *(modulo §6.2 on conventions)* |
| `"supplied inertial mass of A" -> "2 kg"` | `Read/Force(sheet:A)` | **Input substitution** | **Reading substitution** on `(stimulus, W_final["A"])` + **scene-fidelity commitment** on `W_final["A"]` |
| `"supplied stiffness of s1" -> "20 N/m"` | `Read/Force(sheet:s1)` | **Input substitution** | **Reading substitution** on `(stimulus, W_final["s1"])` + **scene-fidelity commitment** on `W_final["s1"]` |
| `contribution_A -> contribution_A_[A:spring:s1,...]` | `Read/Force(sheet:A, ...)` | **Input substitution** (fuller call) | **Reading/classification step** + **scene-fidelity commitment** on cited sheet(s) |

### 5.2 How this maps onto `VDfirst`'s three layers
1. **Production layer (`demand.py`, `workbench.py`, `prediction_set.py`):**
   - Replace (or split) the undifferentiated `question.context` string with a peripheral registry of opaque, named witness sheets (`sheet_id -> raw_text`), unparsed by the engine. Sheets may start populated or be lazily allocated/appended during the trace.
   - Each human step (`reduce`, `inject`, and potentially `flatten`/judged choice) records `witness_sheets: tuple[str, ...]` — empty `()` for a pure/sheet-blind step, or the cited opaque sheet ID(s) when memory was dereferenced.
   - `prediction_set.py` stops stamping `"in the recorded context"` indiscriminately on every step: `witness_sheets == ()` asserts plain sheet-blind meaning preservation; nonempty `witness_sheets` explicitly cites the peripheral sheet handle(s).
2. **Organization layer (`hypothesis_set.py`, draft PR 7):**
   - Sorts by `witness_sheets` empty vs. nonempty rather than by `inject` vs. `reduce`, directly answering `specs/2026-11-15-braces-and-replacement-at-expansion.md` §10 ("Telling a value from arithmetic").
   - Audits the issued result **as Option A over frozen $W_{\text{final}}$**: even facts lazily appended mid-trace via Option B are now written down in $W_{\text{final}}$, so each sheet-backed step splits cleanly into the two failures `witness_sheets.md` §§6.3 & 7.1 identify:
     - **Reading error** (re-probeable on `(stimulus, W_final[obj])` by another disciplined reader);
     - **Scene fidelity** (testable only against the world, omitted by fiat for stipulated exam sheets).
3. **Testing / audit layer (falsifiable enforcement):**
   - Letting the user record `witness_sheets = ()` vs. `("A",)` does not trust uncheckable self-report; it makes the classification **operationally falsifiable**:
     - Marking an input (`"supplied inertial mass of A" -> "2 kg"`) as pure (`()`) fails immediately under a **sheet-blind re-probe** (empty handler / empty heap): `A` is an undereferenced pointer and disciplined readers without `sheet:A` cannot converge.
     - Marking a pure step (`"{-23/5 N} divided by {2 kg}" -> "-23/10 m/s^2"`) as sheet-backed is caught as superfluous when a sheet-blind re-probe already converges (guarding against C1 over-generation / false acquittals in `hypothesis_sets_from_traces_2026-11-05.md`).

### 5.3 Immediate diagnostic payoff on `member_list_demo.py`
Applying per-object separable memory to `member_list_demo.py` immediately flags two existing structural issues:
- **Hidden ambient pointer:** `("field-strength", "supplied local field strength")` carries no object ID. Under separable per-object sheets, `"local"` stands out as an undeclared reference to an ambient sheet (e.g., `sheet:Earth` or `sheet:lab`).
- **Shared object memory across traces:** `specs/2026-11-12-structured-arguments.md` §10 noted that spring `s2`'s parameters are supplied twice when tracing blocks `A` and `B`. With per-object sheets, both traces dereference the same separable `sheet:s2`, giving cross-trace redundancy, shared fidelity, and incoherence checking without parsing sheet structure.

---

## 6. Boundary hazards and open questions [Gemini]

### 6.1 The E10 hazard: scene-append vs. derived-cache write-back
Not every write to `sheet:A` preserves Option A. There is a bright line between:
- **Appending newly observed scene testimony** (going back to weigh `A` when the trace demands `inertial-mass_A`): preserves Option A cleanly — `sheet:A` stays pure testimony about the scene.
- **Writing a theory-derived value back onto `sheet:A`** (e.g., an inertial mass estimated through Newton II in E10, or a tension solved from coupled equations): this is **memoization of a derivation**, not raw witness testimony. Mixing it unlabeled onto `sheet:A` allows a later trace to dereference a theory-laden output as if it were independent scene testimony, recreating E10 circularity. Derived bindings reused across traces must carry derivation provenance separate from raw scene testimony.

### 6.2 Open design questions
1. **Conventions vs. witness sheets.** In `member_list_demo.py`, `"the zero vector" -> "0 N"` quietly depends on a 1D axis + unit convention, and `displacement_s1 -> "-1 m"` depends on *both* `sheet:s1` and `"upward positive"`. Conventions are not scene testimony (they cannot be "unfaithful to the scene") yet are not universal sheet-blind arithmetic either. Where should conventions live — in question normalization, or as a separate non-world parameter?
2. **Haze, tolerances, and idealizations.** Exam preambles write `"massless string"` straight onto the witness sheet (`witness_sheets.md` §3), and `member_list_demo.py` writes `haze_A` just like `inertial-mass_A`. In a lab, raw testimony says *"string mass = 0.4 g"*, whereas *"treat as massless within $\delta$"* or *"haze $\le \epsilon$"* is a modeling/tolerance commitment. Should modeling/tolerance inputs enter through witness sheets or through a distinct channel?
3. **Granularity of fidelity members in `hypothesis_set.py`.** `witness_sheets.md` §7.1 says witness sheets add *one* element (*"the witness sheets accurately describe the scene"*). For `hypothesis_set.py`, should all sheet-backed reads from `sheet:A` collapse to one fidelity member per cited sheet (`sheet:A`), or emit one per sheet-backed fact (regroupable under strong Kleene disjunction, per `hypothesis_set_paper_d4.md` §4)?
4. **Interactive workbench UX for Option B.** When a trace in the REPL or workbench hits a wall whose fact is not yet on `sheet:A` (or forces a new object like `Earth`), what exact command/event appends testimony to `sheet:A` (and allocates a new sheet) so the append is replayable and auditable without letting the trace inspect sheet internals?
5. **Positional locality and multi-sheet reads.** `witness_sheets.md` §2 notes that reading a peripheral sheet does not violate positional locality (which bars reaching elsewhere in the log or trace). For relational demands that consult multiple sheets (`("A", "s1", "s2")`), recording the explicit tuple of cited sheets keeps `(stimulus, cited_sheets)` a self-contained re-probeable handle.

---

## 7. Relation to existing records and specs

- **Extends:** `Theory/witness_sheets/witness_sheets.md` (gives declarative-PL grounding to the periphery analogy, unstructured memory, completeness/coherence via entries, reachability/membership forcing, and the reading-error vs. fidelity split). Does not supersede it.
- **Connects directly to:**
  - `VDfirst/specs/2026-11-15-braces-and-replacement-at-expansion.md` §10 ("Telling a value from arithmetic");
  - `VDfirst/specs/2026-11-12-hypothesis-set-view.md` and `hypothesis_set.py` (draft PR 7);
  - `VDfirst/specs/2026-11-12-structured-arguments.md` §10 (shared `s2` across traces);
  - `Theory/nobody_made_a_mistake/nobody_made_a_mistake_meaningful_substitutions.md` §10.1 (injections vs. meaningful substitutions);
  - `Theory/hypothesis_sets_from_traces/hypothesis_sets_from_traces_2026-11-05.md` (C1 over-generation and two halves of a trial);
  - `Theory/theory_logical_structure/THEORY_LOGICAL_STRUCTURE_2026-11-05.md` (existence without forced numeric value);
  - `Code/no_lookup_positional_locality/VD_NO_LOOKUP_RULE_RESIDUAL_LAYER_CLOSURE_d2.md` (positional locality and handle self-containment).

---

## 8. Sources (PL conceptual leads; primary texts not checked in this session)

- S. Peyton Jones & P. Wadler, "Imperative Functional Programming", *POPL 1993* (Haskell `IO` / world-passing monad).
- J. Launchbury, "A Natural Semantics for Lazy Evaluation", *POPL 1993* (heap-updating call-by-need semantics realizing immutable lazy values).
- E. Barendsen & S. Smetsers, "Uniqueness Typing for Functional Languages with Graph Rewriting Semantics", *MSCS* 1996 (Clean uniqueness types for world/state passing).
- Z. Somogyi, F. Henderson & T. Conway, "The Execution Algorithm of Mercury, an Efficient Purely Declarative Logic Programming Language", *JLP* 1996 (explicit `io::di, io::uo` states).
- G. Plotkin & M. Pretnar, "Handlers of Algebraic Effects", *ESOP 2009* (effects as demands suspended to external handlers).
- W. R. Cook, "On Understanding Data Abstraction, Revisited", *OOPSLA 2009* (objects as codata / hidden representation behind behavioral interfaces).
- B. C. Pierce & D. N. Turner, "Simple Type-Theoretic Foundations for Object-Oriented Programming", *JFP* 1994 (existential-type object encapsulation).
- J. C. Reynolds, "Separation Logic: A Logic for Shared Mutable Data Structures", *LICS 2002*; P. W. O'Hearn, J. C. Reynolds & H. Yang, "Local Reasoning about Programs that Alter Data Structures", *CSL 2001* (separable heap regions and the Frame Rule).
- V. A. Saraswat, *Concurrent Constraint Programming*, MIT Press 1993 (monotonic constraint stores: `tell`/`ask`, inconsistency without destructive overwrite).
- S. Abiteboul, R. Hull & V. Vianu, *Foundations of Databases*, Addison-Wesley 1995 (Datalog IDB vs. EDB split).
