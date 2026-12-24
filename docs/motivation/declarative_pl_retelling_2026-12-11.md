# Newtonian Mass as a Mode-Checking Failure

## The declarative-programming retelling of why mass was never defined

**Written 2026-12-11 by Antigravity at Can's request** to capture the
programming-languages and logic retelling that connects `VD-docs`
(`theories_and_belief`, `triplet_minimality_and_house_count`,
`unique_november_and_3cnf`, `witness_sheets_and_declarative_programs`) directly
to the mass-estimator problem in `Mass-estimator-testor`. This is an expository
synthesis — not a ruling and not a `VD-docs` decision record.

---

## The short version

When you try to explain this project from physics alone, readers hear *"just use
errors-in-variables regression"* and shrug. When you explain it from Valid
Dictionary (VD) rules — triplets, chimneys, walls, `E8`/`E9`/`E10` — it can
look like you are inventing weird dictionary constraints and then struggling to
justify them.

The declarative-programming retelling dissolves both problems at once:

1. **A scientific theory that leaves nothing off the books *is* a pure
   declarative program** — an immutable set of rules that computes predictions
   from declared inputs, with no hidden mutable judgment in the scientist's
   head.
2. **The VD triplet is not an arbitrary invention.** By three classic results
   from logic and computer science (Tseitin / 3-CNF, Peirce's reduction thesis,
   and David Lewis's old-vs-new term admission), 3-variable relations are the
   *minimal normal form* into which any declarative theory flattens.
3. **Once you write Newton's Second Law as a declarative program, it literally
   fails mode-checking at the mass corner.** Two directions of $\mathbf F = m\mathbf a$
   are total and deterministic; the mass direction crashes on almost 100% of
   real inputs, and cannot be patched upstream without breaking the other two.
4. **This puts the real open question in the right place.** The question is not
   *"why triplets?"* The question is whether Newton's physical laws specify
   **one unique implementation** for the mass mode (*categoricity*), or an
   **interface** satisfied by a whole family of distinct theory-programs.

```mermaid
flowchart TD
    A["Scientific theory as total generator: (question, situation) -> prediction"] --> B["Pure declarative program (immutable rules, no hidden judgment)"]
    B --> C["Minimal normal form: 3-way constraints (Tseitin 3-CNF + Peirce + Lewis)"]
    C --> D["Newton II relation: F = m a with m > 0"]
    D --> M1["Mode 1: (a, m) -> F [total / det]"]
    D --> M2["Mode 2: (F, m) -> a [total / det]"]
    D --> M3["Mode 3: (F, a) -> m [FAILS on measured vectors]"]
    M3 --> E["Upstream alignment blocked (breaks predictive Modes 1 and 2)"]
    E --> F["Mode 3 must carry an explicit total estimation body + declared inputs"]
    F --> G{"Is the Newtonian specification categorical?"}
    G --> H1["Unique body (up to declared inputs)"]
    G --> H2["Family of valid bodies (interface, not one program)"]
    G --> H3["Zero bodies (some intuitive premise is inconsistent)"]
```

---

## 1. Why a real theory turns into a pure declarative program

Start without any VD terminology at all (this is the core of
`theories_and_belief.md`).

What do you actually *believe* when you believe Newtonian mechanics? Not a single
past prediction (*"yesterday's cart stopped at 2.1 m"*), because that sentence
is about the past and says nothing about tomorrow. Belief attaches to the
**generator** — a fixed, public rule with signature

$$
(\text{question},\ \text{situation}) \longrightarrow \text{prediction}
$$

that you are willing to commit to *before* new data arrive.

Textbook physics survives in practice by running a split system:

- **Half on the books:** clean exact formulas like $m = F/a$.
- **Half off the books:** unwritten experimental judgment (*"of course don't
  divide if the vectors don't quite point the same way; don't divide `0/0` when
  the book is sitting on a table; use a balance or density instead"*).

In programming terms, **"unwritten judgment" is hidden mutable state**. The
written code does not actually determine the output; an invisible human side
channel steps in whenever the formula breaks, edits the inputs or switches
methods silently, and hands back a sensible answer. You can never formally audit
or falsify half a program.

What happens if you insist on writing **the whole generator down** — so that
every rule is immutable, every external measurement enters through an explicit
boundary, and the same rules on the same declared inputs always produce the same
output?

You have just reinvented a **pure declarative programming language** (the family
of Haskell, Datalog, Prolog/Mercury, and algebraic effect systems — mapped in
detail in `witness_sheets_and_declarative_programs_2026-11-21.md`):

| Concept in pure declarative PL | Plain-English meaning | Role in a scientific theory |
| --- | --- | --- |
| **Immutable definitions** | Once a rule is written, nothing silently overwrites it mid-run. | The theory's laws are fixed and auditable (`IDB` / dictionary). |
| **Referential transparency** | A function's output depends *only* on its explicit inputs — no hidden global variables. | No off-the-books experimentalist judgment; every assumption is passed in explicitly. |
| **Explicit I/O / effect boundary** | Pure calculations never secretly read the world; raw observations cross a typed wall. | Lab measurements / witness sheets (`EDB`) stay cleanly separated from theory derivations. |

Nothing exotic has been assumed yet. We have only asked: *what does Newtonian
mechanics look like if you actually write down the complete, auditable program
that physicists execute?*

---

## 2. Why the "VD triplet" isn't arbitrary — it's just normal form

This is where people (including you, when re-reading the VD notes cold) tend to
get nervous: *"Wait — why do laws have to be triplets? Why one old term and two
new terms? Why chimneys and walls? Isn't that some weird custom architecture we
now have to defend?"*

Three established results from logic and computer science — worked out in
`triplet_minimality_and_house_count_2026-11-01.md` and
`unique_november_and_3cnf_2026-11-21.md` — show that the triplet is **not** a
weird custom assumption. It is simply the **minimal normal form** for any
declarative system of constraints.

### 2.1 Why 3 is *enough*: Tseitin flattening / 3-CNF

In computer science, **3-CNF** (3-Conjunctive Normal Form) is a famous theorem:
any complicated logical formula, no matter how huge or tangled, can be flattened
mechanically into a list of tiny clauses touching at most **3 variables at a
time**, just by giving a name to each intermediate subexpression (the **Tseitin
transformation**, 1968).

The same thing works for equations. A sprawling law like
$E = \tfrac{1}{2}mv^2 + mgh$ flattens mechanically into 3-variable steps
($s = v^2$, $k = \tfrac{1}{2}ms$, $u = mgh$, $E = k + u$). So putting a theory
into 3-variable relations imposes **zero physical restriction** — *every*
theory can be written that way. It is a normal form, like factoring a program
into three-address assembly instructions.

### 2.2 Why 2 is *not enough*: Peirce's reduction thesis

Okay, if 3 is enough, why not flatten all the way down to **2-variable**
relations?

Take $z = x + y$ (or $F = m a$). Look at any *two* of the three variables by
themselves — say $(x, z)$, ignoring $y$. Every possible pair $(x, z)$ is
compatible with $z = x + y$, because $y = z - x$ can absorb whatever difference
is left! The same is true of $(x, y)$ and $(y, z)$. Every 2-variable projection
is completely unconstrained. **The actual law lives irreducibly in the triple.**

Two-variable relations can rename or rescale ($y = 2x$), never *combine* two
quantities into a third. (You can fake a binary encoding in constraint
programming only by inventing a hidden "tuple variable" $t = (x, y)$ wired to
all three — which secretly *is* a 3-way junction in disguise.) This is
**Peirce's reduction thesis**: 3 is the *smallest* arity expressive enough to
build arbitrary relations without smuggling hidden junctions.

### 2.3 Why "chimney + triplet + two walls" falls out automatically

Now take an append-only list of immutable definitions — you add concepts one
stage at a time, building on what already exists (David Lewis's *How to Define
Theoretical Terms*, 1970). When you place a 3-variable constraint against the
terms already defined so far, only **four** cases can occur:

| Already defined terms in the 3-way relation | What happens | Name in VD |
| --- | --- | --- |
| **0 old, 3 new** | Disconnected from everything known; unanchored abstract math. | Cannot be placed |
| **1 old, 2 new** | **Introduces two genuinely new concepts jointly** against one existing anchor (the chimney). | **A law triplet** (*1 November, 2 winters*) |
| **2 old, 1 new** | The 3rd term is already fixed by the 2 old ones — just an abbreviation / explicit formula. | **Peripheral definition** |
| **3 old, 0 new** | All three terms already have independent routes — closing a loop creates a real consistency test! | **A wall** (empirical content) |

Look at the counting in `triplet_minimality_and_house_count_2026-11-01.md` §6
for a law introducing 2 new unknowns ($F_{\text{net}}$ and $m$) anchored on 1
already-defined concept ($\mathbf a$, the chimney):

- **0 walls:** 1 equation, 2 unknowns → completely underdetermined (you can
  rescale $F \to \lambda F$, $m \to \lambda m$ freely). Nothing is pinned down.
- **1 wall:** 2 equations, 2 unknowns → exact definition of the remaining term,
  zero empirical testability.
- **2 walls:** 3 equations, 2 unknowns → **excess = +1**! Now the law can
  actually be *tested* against reality (this is the **Ramsey sentence** of the
  house).

> **One honest caveat (worth keeping sharp).** The extra rule `R-LAW-05`
> (*unique-November*: no single headword may anchor two different law triplets)
> is **not** forced by acyclicity or logic. As
> `unique_november_and_3cnf_2026-11-21.md` shows, it corresponds to **Tovey
> splitting / fan-out $\le 1$** in 3-CNF — an optional "no-hubs" normal-form
> discipline chosen for auditability, not a mathematical necessity. Nothing in
> the mass-estimator argument below depends on `R-LAW-05`.

**Takeaway of §2:** You do not have to ask anyone to believe in "VD
metaphysics." Triplets and six-entry houses are just what *any* immutable,
auditable, empirically testable declarative theory looks like once flattened into
minimal normal form.

---

## 3. Now run the mode-checker on Newton II — and watch it crash

In declarative logic programming — especially **Mercury**, a pure declarative
language designed around strict mode and determinism checking — a single
mathematical relation can be executed in multiple directions, called **modes**.

For a 3-way relation `newton2(F, a, m)` encoding $\mathbf F = m\mathbf a$ with
$m > 0$, there are three `(in, in, out)` modes: ask for $\mathbf F$, ask for
$\mathbf a$, or ask for $m$.

Mercury classifies every mode by its **determinism**:

- **`det` (deterministic / total):** for *every* well-typed input, the mode
  always succeeds and returns **exactly one** valid output.
- **`semidet` (semi-deterministic / partial):** the mode may return one answer
  or **fail** (return nothing) on well-typed inputs.
- **`nondet` / `multi`:** the mode can return zero, one, or infinitely many
  answers.

Now hand textbook Newton II to the mode-checker:

| Mode | Inputs → Output | Formula | Exact-input determinism | Real-measurement determinism |
| --- | --- | --- | --- | --- |
| **Mode 1** (predict force) | `(a: Vector, m: PosScalar) -> F: Vector` | $m\mathbf a$ | **`det`** (always succeeds, unique) | **`det`** (propagates uncertainty cleanly) |
| **Mode 2** (predict accel) | `(F: Vector, m: PosScalar) -> a: Vector` | $\frac{1}{m}\mathbf F$ | **`det`** (always succeeds because $m > 0$) | **`det`** (propagates uncertainty cleanly) |
| **Mode 3** (determine mass) | `(F: Vector, a: Vector) -> m: PosScalar` | $m \stackrel{?}{=} \mathbf F / \mathbf a$ | **NOT `det`!** Fails on every misaligned or one-zero pair; infinitely many answers at $(\mathbf 0, \mathbf 0)$. | **Crashes on ~100% of real inputs.** |

Why did Mode 1 and Mode 2 pass as `det` while Mode 3 failed?

1. **Unary vs. binary preconditions** (`what_forces_the_chain_to_the_estimator.md`
   §3). Mode 2 only needs $m > 0$ — a property of **one** argument, which the
   type `PosScalar` checks once at creation. Mode 3 needs
   $\exists m > 0 : \mathbf F = m\mathbf a$ — a **relational** property between
   *both* arguments simultaneously. No ordinary vector type for $\mathbf F$ alone
   or $\mathbf a$ alone can guarantee it.
2. **Overdetermination by $d - 1$.** In $d$ dimensions, $\mathbf F = m\mathbf a$
   is $d$ scalar equations. Solving for a vector ($d$ unknowns, $d$ equations)
   is balanced. Solving for a scalar mass ($1$ unknown, $d$ equations) has
   **$d - 1$ surplus constraints** (plus positivity $m > 0$, plus degeneracy at
   $\mathbf a = \mathbf 0$).
3. **Real measurements have probability zero of hitting the surface.** Force is
   measured via load cells / springs / force accounts; acceleration is measured
   via trajectories / accelerometers. Independent continuous measurement errors
   jiggle the two arrows slightly out of alignment almost surely (measure zero
   in 2D and 3D).

So the textbook equation **does not compile** as a three-mode declarative
program. And notice: this exact same mode-checking failure hits *every* scalar
proportionality constant in physics — Hooke's $k$, gravitational $G$, electrical
resistivity — whenever two vector corners are total and the scalar corner is
overdetermined by $d - 1$.

---

## 4. Locking the four escape hatches (in pure PL terms)

Every time a physicist sees this compiler error, they reach for one of four
standard patches. Every one of them breaks the program:

### Escape hatch 1: *"Just define Mode 3 as $|\mathbf F| / |\mathbf a|$."*
**Why it fails:** That silently throws away all $d - 1$ directional constraints
and the sign — returning $2\text{ kg}$ for perpendicular or anti-parallel
vectors. More deeply (`vector_division_inertial_mass_measurement_d1.md` §3), any
rotation-invariant, dimensionally valid function of two raw vectors has the form

$$
\widehat m = \frac{|\widetilde{\mathbf F}|}{|\widetilde{\mathbf a}|}\,g(\cos\theta),
$$

and Newton II fixes **only** $g(1) = 1$. Projection of $\mathbf F$ onto
$\mathbf a$ picks $g(c) = c$; projection of $\mathbf a$ onto $\mathbf F$ picks
$g(c) = 1/c$; magnitude ratio picks $g(c) = 1$. Choosing $g$ *is* choosing an
error model — pretending you didn't choose one just hides a bad error model
inside the formula.

### Escape hatch 2: *"Clean and align $\mathbf F$ and $\mathbf a$ in a preprocessing step before calling Mode 3."*
**Why it fails (the reconciliation dilemma, completely VD-free):** Look at
`mass_estimation_introduction_candidate_2026-09-06.md` §3 and
`why_reconciliation_cannot_be_upstream_of_E10.md`.
- Mode 1 (`(a, m) -> F`) exists so you can **predict an unknown force** from an
  object's measured motion. If "measured acceleration" already had to be aligned
  with the force upstream, you couldn't even supply Mode 1's input without
  already knowing its output!
- Symmetrically, Mode 2 (`(F, m) -> a`) exists to **predict an unknown
  acceleration** from measured forces — so "measured force" cannot depend on
  measured acceleration upstream either.
- And even when both *are* measured, pre-aligning them builds Newton II into the
  inputs before checking it, making the law confirm itself.

Therefore the two measurement channels **must** stay independent up to the
boundary of Mode 3. Reconciling them into a latent compatible pair
$(\mathbf F^*, \mathbf a^*)$ with $\mathbf F^* = m\mathbf a^*$ **must live
inside Mode 3 itself**.

### Escape hatch 3: *"Fine, make Mode 3 total on noisy pairs, but let it return `undefined` at measured `0/0` (an unaccelerated body)."*
**Why it fails (the density contradiction + possession argument):**
- Every book sitting on a table is a `0/0` trace of Newton II — yet other valid
  routes in the same program (density via volume + material + lumping; weighing)
  return `5 ± 0.5 kg` for that exact same object (`why_mass_cannot_be_undefined_2026-09-29.md`).
- In a declarative program where mass *is* what its determination rules return
  (nobody has ever possessed an exact real-valued mass without uncertainty —
  `theories_and_belief.md` §6), how should `undefined` combine with `5 ± 0.5 kg`?
  - If `undefined` is **absorbing** (like `NaN`), watching a book sit still
    erases its density mass — contradiction.
  - If `undefined` is an **identity** (changes nothing when combined), that is
    already represented by a flat/constant likelihood factor that leaves the
    prior unchanged — calling it `undefined` just forces every downstream mode
    (`K = ½mv²`, `p = mv`) to carry a brand-new `undefined` error branch for
    zero gain.
  - Anything else is arbitrary.
- So `undefined` survives **only** on explicitly stipulated exact `0/0` (where
  there is no uncertainty model). On measured inputs ($\sigma > 0$), Mode 3
  returns a total output carrying both a mass summary and what the data actually
  exclude (e.g., an unbounded compatibility set $(0,\infty)$ when nothing was
  excluded).
- *(Added 24 Dec, `R-2026-12-24-1`.)* What this establishes is that measured
  inputs get an answer. It does not make "watching the book sit still leaves the
  `5 ± 0.5 kg` unchanged" a requirement: the readings of a body at rest are noise,
  not exact zeros, and they count
  ([`body_at_rest.md`](../../definition/body_at_rest.md)).

### Escape hatch 4: *"Wait — Mode 3 needs $\Sigma_i$, the reading structure, and a prior $\pi$ that aren't in $(\widetilde{\mathbf F}, \widetilde{\mathbf a})$!"*
**Why this isn't a flaw — it's referential transparency:** In pure functional
programming, if an operation cannot be computed from argument `w` alone (like
the complex logarithm $\log(w)$, which depends on which winding branch you want),
you do **not** declare *"there is no logarithm"* or hide a global variable
inside `log`. You widen the type signature so the missing context is an
**explicit argument**: `log : (w, branch) -> z` (`TASK.md` §§1–2).

Making $(\Sigma_i, N_i, \text{structure}, \text{window}, \pi)$ explicit inputs
to Mode 3 is the exact same move: pure, total, referentially transparent, with
zero hidden assumptions off the books.

---

## 5. Where the real vulnerability *actually* sits: Specification vs. Implementation

This is the payoff of the whole retelling. Once you see the VD as a pure
declarative programming language in minimal 3-variable normal form, **the
anxiety about "justifying the VD triplet" disappears.** The triplet isn't the
weak link!

Instead, the real seam snaps into focus in standard programming-language and
logic terms: the gap between a **specification** (an interface) and a **unique
implementation** (**categoricity**).

Consider a simple software analogy:

- A **specification** says: *"Given a list of numbers, return a list containing
  the same elements in non-decreasing order."*
- That specification is **categorical** on the output — every valid
  implementation produces the exact same sorted list (though via different
  algorithms).
- Now consider a looser specification: *"Given a set of points, return a good
  representative center."* That specification is **under-determined** — mean,
  median, and geometric median all obey basic symmetries, yet return *different
  numbers*.

Now apply that exact distinction to Newtonian mass:

### What pure declarative programming *does* force (already won)
1. Any complete, executable Newtonian theory-program **must** provide one
   concrete, total, deterministic implementation body for Mode 3
   (`mass_estimator`).
2. Two programs that ship different Mode-3 bodies are **literally two different
   theory-programs** — they produce different predictions on weak/noisy inputs.
   That is `F2` (*"two choices are two alternative Newtonian mechanics"*)
   stripped of all mysticism.

### What pure declarative programming does *not* guarantee by itself (the live bet)
Saying *"each executable program must have one Mode-3 body"* does **not** prove
that Newton's physical laws force **only one** valid body!

When you write down all the physical requirements of Newtonian mechanics as a
specification for Mode 3 —

- units covariance (`L3`),
- force–acceleration swap symmetry (`L4`),
- rotation and Galilean frame independence (`L16`),
- additivity of mass under lumping (`L5`) and inverse mass under common force /
  Newton III (`L14`),
- zero-information neutrality (`L20`; since 24 Dec read as arithmetic on exactly
  zero numbers only, not a requirement on a body at rest:
  [`body_at_rest.md`](../../definition/body_at_rest.md)),
- no borrowing across arbitrary experimental regimes (`L19`),
- exact true-mass coverage at the declared $\sigma$'s (`S` / `T88`) —

there are **three** mathematically possible outcomes for that specification:

| Outcome | Logic / PL name | What it would mean for Newtonian mass |
| --- | --- | --- |
| **1. Exactly one body survives** (up to honest declared inputs) | **Categorical specification** (like Cox's probability axioms or Shannon entropy) | **The project's strongest bet wins:** Newtonian mass truly *was* uniquely determined all along, just never written down before — and you hold the first complete definition. |
| **2. Multiple distinct bodies survive** (e.g., a continuum like `T78` in 1D, or the two exact-level rules in `T88`) | **Under-determined specification (an interface)** | "Newtonian mechanics" is an *interface* satisfied by a family of genuinely distinct theory-programs that agree in the strong-signal limit and diverge in noise. Picking one requires an extra commitment beyond Newton's laws (or acknowledging a legitimate family of Newtonian estimators). |
| **3. Zero bodies survive** | **Inconsistent specification** | Some property Newtonian practice casually assumed it had is mathematically impossible alongside the others — a real impossibility theorem (the probes `ours21`–`ours37d` already surfaced several mis-stated premises this way). |

---

## 6. Why this retelling makes the project stronger

Looking at the project through this lens changes three things immediately:

1. **Nothing depends on defending weird dictionary rules.**
   The "triplet" is just Peirce minimality + Tseitin 3-CNF flattening + Lewis
   old/new admission. The "mass crisis" is just a pure declarative mode-checker
   failure on `newton2(F, a, m)`.
2. **You stop conflating the settled premise with the open theorem.**
   - *Settled:* If a scientific theory is an immutable, auditable, executable
     program with no hidden judgment off the books, then textbook Newton II does
     not type-check at the mass corner, reconciliation cannot sit upstream, and
     Mode 3 must carry a total estimation body with explicit declared inputs.
   - *Open (tested by `Mass-estimator-testor`):* Whether Newton's physical
     specification is **categorical** at Mode 3, or admits a family of
     implementations (or exposes an inconsistency among intuitive premises).
3. **Every outcome of the test is a concrete result.**
   You don't need the VD to care whether Newton's own invariances and
   composition laws uniquely pin down the errors-in-variables mass estimator
   without a chosen loss function. If they do, that's a Cox/Shannon-caliber
   uniqueness theorem. If they leave an exact, characterized family (or a sharp
   impossibility wall), that's an equally concrete theorem about what physics
   does and does not fix at the boundary of measurement.

---

## Source map

- **Theory as total generator & possession argument:**
  `docs/motivation/theories_and_belief.md` (mirror of `VD-docs:Theory/theories_and_belief/theories_and_belief.md`)
- **Declarative PL, purity, effects, Mercury modes, witness sheets:**
  `docs/motivation/witness_sheets_and_declarative_programs_2026-11-21.md`
  (mirror of `VD-docs:inbox/witness_sheets_and_declarative_programs_2026-11-21.md`)
- **Triplets as Peirce minimality + 3-CNF / Tseitin + Lewis house count:**
  `docs/motivation/triplet_minimality_and_house_count_2026-11-01.md`
  (mirror of `VD-docs:Theory/triplet_minimality_and_house_count/triplet_minimality_and_house_count_2026-11-01.md`)
  and `docs/motivation/unique_november_and_3cnf_2026-11-21.md`
  (mirror of `VD-docs:inbox/unique_november_and_3cnf_2026-11-21.md`)
- **VD-free vector obstruction & predictive reconciliation dilemma:**
  `docs/motivation/mass_estimation_introduction_candidate_2026-09-06.md`,
  `docs/motivation/vector_division_inertial_mass_measurement_d1.md`,
  `docs/motivation/why_reconciliation_cannot_be_upstream_of_E10.md`,
  `docs/motivation/what_forces_the_chain_to_the_estimator.md`
- **Density contradiction at `0/0`:**
  `docs/motivation/why_mass_cannot_be_undefined_2026-09-29.md`
- **Branch-cut / explicit-input principle (`F2`) & existence audit:**
  `TASK.md`, `docs/motivation/existence_argument_audit_2026-10-29.md`
- **Current categoricity / uniqueness frontier:**
  `GOAL.md`, `definition/bounds.md`, `definition/theorems/T78.md`, `definition/theorems/T88.md`
