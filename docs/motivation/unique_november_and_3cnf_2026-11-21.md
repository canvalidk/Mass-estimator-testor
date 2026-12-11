# Unique-November and 3-CNF

## Bounded variable occurrence, Tseitin fan-out, and what R-LAW-05 actually forces

**Status:** record. Written to `inbox/` at Can's request on 21 November 2026 (Gemini session).
**Not sorted.** Placement is the sorter's call; the subject points to `Theory/triplet_minimality_and_house_count/` alongside `triplet_minimality_and_house_count_2026-11-01.md`.

**Attribution.** Can's question ("is there a similar idea in 3-cnf form as the unique november?") and request for a record are marked **[Can]**. The 3-CNF correspondences, proofs, off-by-one analysis, and proposed framing of `R-LAW-05` are Gemini's, marked **[Gemini]**. Nothing here is ruled on.

**Repo state read.** `canvalidk/VD-docs@90383f7dfa8225e8b5496d7b3d795e13cbff3151`:
`Theory/triplet_minimality_and_house_count/triplet_minimality_and_house_count_2026-11-01.md`,
`Core/VD_LAW_HOUSE_FOUNDATION.md`, and
`Theory/Orientational/why_this_project_is_worth_your_time.md`.

**Literature.** Bibliographic details and headline theorems for Tovey (1984) and Tseitin (1968) were checked via web search summaries on 21 November 2026; primary PDFs were not read directly. The elementary proofs in §§2.1 and 4 are verified directly in this record. Treat external citations as verified leads, not primary-text checks, before outward publication.

---

## 0. Summary

1. **Bounded-occurrence 3-CNF (`(3, 2)` vs. Tovey's `3-SAT(3)`).** Under `R-LAW-01` + `R-LAW-05` (unique-November), every headword appears in at most 2 laws. In 3-CNF, every exact `(3, 2)` formula (indeed every exact `(3, 3)` formula, by Hall's marriage theorem; Tovey 1984) is trivially satisfiable, and any CNF with $\le 2$ occurrences per variable is polynomial-time decidable (§2). Genuine falsifiability enters only when shorter constraints (walls, peripheral identifications) push total occurrences above 2 and close loops — mirroring Tovey's jump to NP-completeness when 2-clauses are added at occurrence bound 3.
2. **Tovey variable splitting = equivalence-principle generator.** In SAT, enforcing a small occurrence bound on a variable $x$ needed in $k$ clauses works by splitting $x$ into fresh copies $x_1, \dots, x_k$ linked by an equivalence ring of 2-clauses (§2.2). This is the exact 3-CNF counterpart of `triplet_minimality_and_house_count_2026-11-01.md` §5's observation that capping law roles forces a shared quantity to split into distinct headwords plus an explicit identification.
3. **Tseitin fan-out $\le 1$.** In Tseitin's 3-CNF encoding of computations, introducing a fresh auxiliary per gate corresponds to `R-LAW-01` (fresh winters). Restricting each variable to feed at most one downstream gate — **fan-out $\le 1$** — separates **Boolean formulas (trees)** from **Boolean circuits (DAGs)** (§3). Unique-November is the exact fan-out $\le 1$ restriction on the law hypergraph, turning the law forest into a forest of binary trees.
4. **An off-by-one catch on the equivalence principle.** Law-degree $\le 2$ (1 winter + 1 November) still allows **one free cross-law handoff** without splitting; it only forces a split when a headword tries to *branch* (anchor two laws) or take a third law role (§4). Two-law splits such as `inertial-mass` vs. `gravitational-mass` are therefore not forced by `R-LAW-05` alone unless the quantity already anchors another law; they come from operational/wall separation.
5. **Implication for `R-LAW-05` (`DUBIOUS`).** Neither bounded occurrence nor fan-out $\le 1$ is required for consistency or acyclicity (`R-LAW-01` already gives Berge-acyclicity). In 3-CNF they function as **no-hubs normal-form disciplines**, not forced theorems. That gives `R-LAW-05` a clean, defensible reading — as a canonicalization rule forbidding silent branching hubs — rather than an unproved claim about nature (§5).

---

## 1. Structural recap: what unique-November actually imposes [Gemini]

From `triplet_minimality_and_house_count_2026-11-01.md` §5:

- Under **`R-LAW-01`** (each law is a 3-headword triplet with 1 already-defined November anchor and 2 freshly born winter words):
  - Every headword is born as a winter in **at most 1** law.
  - The law–headword incidence graph is already **Berge-acyclic** (a forest): each new law attaches to one existing headword and adds two fresh leaves, so no cycle of laws can form.
  - However, a single headword may serve as the November anchor for **arbitrarily many** laws (unbounded branching / hubs).
- Adding **`R-LAW-05` (unique-November)**:
  - Each headword may serve as the November anchor of **at most 1** law.
  - Combined with `R-LAW-01`, every headword belongs to **at most 2 laws** (at most once as a winter, at most once as a November).
  - Contracting each headword's handoff into its unique child law turns the law-dependency graph into a **forest of binary trees** (each law produces 2 winters, each of which can anchor at most 1 child law).

The question **[Can]** asked is whether 3-CNF has a corresponding structural idea. It has two closely linked ones: **bounded variable occurrence** (Tovey 1984) and **fan-out $\le 1$ in Tseitin 3-CNF** (Tseitin 1968).

---

## 2. Counterpart 1: bounded-occurrence 3-CNF (`(3, 2)` vs. Tovey's `3-SAT(3)`) [Gemini]

In SAT theory, `(k, s)-SAT` restricts every clause to $k$ distinct variables and every variable to at most $s$ clause occurrences. Write `≤3-SAT(s)` when clauses have size at most 3 (allowing 1- and 2-clauses alongside 3-clauses).

### 2.1 Why the law-only skeleton is always trivially satisfiable

Two elementary facts hold at the `R-LAW-05` degree bound ($s = 2$):

1. **Exact `(3, 2)-CNF` (and even exact `(3, 3)-CNF`) is always satisfiable.**
   Tovey (1984) proved this for exact `(3, 3)-CNF` via Hall's marriage theorem on the clause–variable bipartite incidence graph. Take any subset $S$ of clauses. Each clause in $S$ has 3 distinct variables, contributing $3|S|$ incident edges; each variable in the neighbourhood $N(S)$ has degree at most 3, so it absorbs at most 3 edges. Hence $3|N(S)| \ge 3|S|$, giving $|N(S)| \ge |S|$. By Hall's theorem there is a matching assigning every clause its own distinct variable, which can be set to satisfy that clause independently of all others. For exact `(3, 2)-CNF` the slack is even larger: $|N(S)| \ge \frac{3}{2}|S|$.
2. **Even arbitrary-width CNF with occurrence $\le 2$ is polynomial-time decidable.**
   Take any CNF formula in which every variable occurs at most twice (clauses of any size):
   - If a variable $x$ occurs once, or twice with the same polarity, it is a pure literal: assign $x$ to satisfy its clause(s) and remove them.
   - If $x$ occurs once positively ($x \lor A$) and once negatively ($\neg x \lor B$), resolve the two clauses into $(A \lor B)$ (dropping it if tautological) and eliminate $x$. The total number of clauses decreases by 1, and **no remaining variable's occurrence count increases** (any variable appearing in both $A$ and $B$ was already counted twice and now appears once in $A \lor B$).
   Iterating eliminates all variables in polynomial time (producing either the empty clause or a satisfying assignment).

This is the exact SAT mirror of `triplet_minimality_and_house_count_2026-11-01.md` §6 (the house count): **the law forest on its own cannot contradict anything**. Each law introduces two fresh winters, so without walls the system is always underdetermined (negative excess), just as exact `(3, 2)-CNF` always has private variables to absorb every clause.

### 2.2 Where falsifiability enters, and Tovey's variable-splitting trick

Complexity and genuine unsatisfiability appear in Tovey (1984) at the very next step:

- **`≤3-SAT(3)` (clauses of size 2 or 3, each variable occurring $\le 3$ times) is NP-complete.**
- **Exact `(3, 4)-SAT` (clauses of exact size 3, each variable occurring $\le 4$ times) is NP-complete.**

Tovey's reduction to `≤3-SAT(3)` uses **variable splitting**: whenever a variable $x$ appears $k \ge 3$ times across the original 3-clauses, replace its $k$ occurrences with $k$ fresh copies $x_1, \dots, x_k$ and bind them with a cyclic ring of 2-clauses:

$$(\neg x_1 \lor x_2) \land (\neg x_2 \lor x_3) \land \dots \land (\neg x_k \lor x_1).$$

Each copy $x_i$ now occurs **once** in its original 3-clause and **twice** in the 2-clause equivalence ring — 3 occurrences total.

The structural correspondence with VD is direct:

| 3-CNF / Tovey (1984) | Valid Dictionary (`R-LAW-01` + `R-LAW-05`) |
|---|---|
| Exact 3-clauses, occurrence $\le 2$ (`(3, 2)-CNF`) | Law triplets alone under unique-November (always underdetermined / satisfiable) |
| Adding 1- and 2-clauses pushes total occurrences $> 2$ and closes loops | Adding walls and peripheral identifications yields positive excess (empirical falsifiability, §6 of the Nov 1 record) |
| Splitting a high-degree variable $x$ into $x_1, \dots, x_k$ linked by 2-clause equivalences | Splitting a multi-law quantity into distinct headwords linked by explicit peripheral identifications ("equivalence-principle generator", §5 of the Nov 1 record) |

---

## 3. Counterpart 2: Tseitin 3-CNF with fan-out $\le 1$ (formulas vs. circuits) [Gemini]

The second counterpart comes from how arbitrary expressions are mechanically converted to 3-CNF via the **Tseitin transformation** (Tseitin 1968).

To flatten a Boolean circuit or formula into 3-CNF without exponential blow-up, Tseitin introduces one **fresh auxiliary variable** $g$ per binary gate $g \leftrightarrow \operatorname{op}(a, b)$ and writes local clauses of size $\le 3$ enforcing that gate's relation.

Now compare two regimes of gate-variable reuse:

- **Unbounded fan-out (Boolean circuits / DAGs):** a gate's output variable $g$ may be reused as an input to arbitrarily many downstream gates. This corresponds to `R-LAW-01` *without* unique-November: a winter is born once, then may anchor any number of later laws.
- **Fan-out $\le 1$ (Boolean formulas / trees):** every internal gate's output variable feeds **at most one** downstream gate. Every internal variable therefore occurs in **at most 2 gate-blocks** (once where it is introduced, at most once where it is consumed).

Unique-November is the exact **fan-out $\le 1$** restriction on the law graph. In circuit complexity, forbidding fan-out $> 1$ (restricting circuits to formulas, or read-once structures) does not forbid reusing a value — it forces every reuse to go through an explicit **copy / fan-out mechanism** ($x_1 = x, x_2 = x$) rather than silent wire-sharing. In VD, forbidding a headword from anchoring two laws forces branching reuse out of the law core and into explicit peripheral entries or identifications.

---

## 4. The off-by-one catch on the equivalence-principle generator [Gemini]

Comparing the three possible degree bounds exposes a subtle distinction that `triplet_minimality_and_house_count_2026-11-01.md` §5 leaves compressed:

| Law-degree regime | Law graph shape | What splits are forced? |
|---|---|---|
| Unbounded (`R-LAW-01` only) | Forest of arbitrary trees | None; one headword can anchor arbitrarily many laws. |
| Degree $\le 2$ (`R-LAW-01` + `R-LAW-05`, fan-out $\le 1$) | Forest of **binary trees** | **One free handoff** across two laws is allowed (winter in $L_1$, November in $L_2$). A split is forced only on a **3rd law role** or when two laws both try to anchor on the same headword (**branching**). |
| Degree $\le 1$ (pure Tovey splitting across every law) | Disjoint law triplets joined only by peripheral equalities | **Every** cross-law reuse must be an explicit identification entry. |

**Why this matters for Newton:**

- The chain in Newton v0.5 (`Newton II` $\to$ `Force Sum` $\to$ `Action–Reaction` $\to$ `Acting Object`, sharing `net-force`, `acting-force`, `canonical-force` in turn) relies on `R-LAW-05`'s **one free handoff**: each winter passes directly into one child law without splitting.
- Conversely, a two-law operational distinction such as `inertial-mass` (Newton II) vs. `gravitational-mass` (Gravitation) involves only **two** laws. Under `R-LAW-05` alone, if `mass` is born as a winter in Newton II and anchors no other law, Gravitation *could* anchor directly on `mass` without violating unique-November. The split between inertial and gravitational mass is forced by `R-LAW-05` **only if** `mass` already anchors another law (or tries to enter a third law role, such as momentum or kinetic energy); otherwise, the two-law split comes from operational/wall separation (independent measurement channels and the Weak Equivalence Principle as an empirical identification), not from degree $\le 2$.

Keeping these two mechanisms distinct prevents overclaiming what `R-LAW-05` alone derives: unique-November is specifically an **anti-branching / no-hubs** rule, not a ban on all cross-law sharing.

---

## 5. What this says about `R-LAW-05`'s `DUBIOUS` status [Gemini]

Both `why_this_project_is_worth_your_time.md` and `triplet_minimality_and_house_count_2026-11-01.md` (§9 item 6) flag unique-November (`R-LAW-05`) as `DUBIOUS` because no theoretical argument has shown it to be *forced*.

The 3-CNF parallel explains why no such forcing proof has appeared — and clarifies what `R-LAW-05` actually is:

1. **It is not forced by acyclicity or consistency.** Just as `R-LAW-01` already guarantees a Berge-acyclic forest of laws, 3-CNF does not require occurrence $\le 2$ or fan-out $\le 1$ to be well-formed or acyclic.
2. **It is a normal-form / auditability discipline.** In SAT and circuit theory, Tovey splitting and fan-out-1 restrictions are canonicalizations chosen to eliminate hidden hubs and force every branching reuse of a variable into an explicit equality constraint.
3. **The honest ruling question for `R-LAW-05`:** rather than asking *"why can a headword never anchor two laws in principle?"*, ask *"does VD want a no-hubs normal form (fan-out $\le 1$ on the law tree) so that branching reuse must always surface as an explicit peripheral entry, or is arbitrary tree-branching under `R-LAW-01` acceptable?"*

Under that framing, `R-LAW-05` stops looking like an unjustified metaphysical ban and becomes a clean design choice between two well-understood normal forms: **general acyclic trees** (`R-LAW-01`) vs. **fan-out-1 binary trees** (`R-LAW-01` + `R-LAW-05`).

---

## 6. Relation to existing records and open items

- **Extends:** `Theory/triplet_minimality_and_house_count/triplet_minimality_and_house_count_2026-11-01.md`, specifically §0 item 1 (3-CNF normal form), §5 (forest + equivalence-principle generator), §6 (house count / excess), and §9 items 4 & 6 (equivalence-principle check and `R-LAW-05` `DUBIOUS` status). Does not supersede or correct that record.
- **Touches:** `Theory/law_corners_and_the_orientation_trap/why_three_law_corners_2026-10-19.md` (item 12) and `Theory/Orientational/why_this_project_is_worth_your_time.md` (reservations on unique-November).
- **Open items sharpened here:**
  1. **Ruling on `R-LAW-05`:** demote from a supposedly forced structural law to an explicit **fan-out-1 normal-form convention**, keep as `DUBIOUS`, or drop in favour of `R-LAW-01`'s general forest?
  2. **Audit of known VD equivalence-principle splits** (Nov 1 record §9 item 4): for each split (`inertial-mass` / `gravitational-mass`, `acting-force` / `interaction-candidate`, etc.), check whether it was actually forced by a **3rd law role / branching anchor** (`R-LAW-05`) or already forced by **operational/wall distinctness** at 2 laws (§4).

---

## Sources

- C. A. Tovey, "A simplified NP-complete satisfiability problem", *Discrete Applied Mathematics* 8(1) (1984) 85–89, doi:10.1016/0166-218X(84)90081-7. Checked via web search summaries on 2026-11-21: bibliographic details, DOI, Hall's-theorem trivial satisfiability of exact `(3, 3)-SAT`, NP-completeness of exact `(3, 4)-SAT`, and NP-completeness with clauses of size 2 or 3 at occurrence bound 3; primary PDF not read.
- G. S. Tseitin, "On the complexity of derivation in propositional calculus" (1968), translated in *Studies in Constructive Mathematics and Mathematical Logic*, Part II (1970), and reprinted in *Automation of Reasoning* vol. 2 (1983). Checked via web search summaries on 2026-11-21: linear-size 3-CNF transformation via fresh auxiliary variables per subformula/gate; primary text not read.
