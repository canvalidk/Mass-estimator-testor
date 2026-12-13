# E27. What can the mass equation use?

Codex, 12–13 Dec 2026. Based on the harvest at `3984ec8`. The [input clarification](definition/type.md) allows the entire record, including counts by error declaration. The reference equation and rulings are unchanged.

**Latest result.** A 95% rule can retain a nearby false mass more often than the truth. This happens even for the rule selected by decisive replication. The weaker comparison C alone conflicts with unbiased testing away from the midpoint when coverage is exact. [O20](problems/O20.md) remains open.

- [T112](definition/theorems/T112.md) shows why retaining spread on every fixed conflict permits avoidable false inclusions in a broad class of exact rules.
- [T113](definition/theorems/T113.md) improves the saturated T106 discount at 95% while preserving mass order, comparison C and spread. The strict gain need not be large.
- [T114](definition/theorems/T114.md) proves the bias result and gives a one-row unbiased alternative that gives up C and endpoint stability.
- [T115](definition/theorems/T115.md) shows that requiring agreement whenever all future fits prefer one record still allows different quotes.

**What the measurements force**

- [T109](definition/theorems/T109.md) derives the uncut cost if each sensor bears its own error on reveal and both orders reconstruct the same true pair. A second proof uses varying precision.
- [T110](definition/theorems/T110.md) builds a comparison from six ordinary readings of two bodies and an unknown auxiliary. No exact mass or total is needed.
- [T111](definition/theorems/T111.md) uniquely selects T89 among exact one-body rules if retained true claims must cost least to reconcile with decisive replication. One weak repeat can prefer the reverse.

**Earlier results**

- [T104](definition/theorems/T104.md) and [T105](definition/theorems/T105.md) derive the evidence order under extra requirements and show why counts by error declaration can matter even with identical cost curves.
- [T106](definition/theorems/T106.md) gives exact one-body rules that preserve the mass order, strong-signal precision and spread on fixed conflict.
- [T107](definition/theorems/T107.md) rules out uniformly best exclusion at two strengths. [T108](definition/theorems/T108.md) finds a conflict between exactness, stable inclusion and a symmetric point.

[Score exchange](met/residual_order.py) · [Slope and curvature](met/curvature_tail.py) · [Six-reading construction](met/future_fits.py) · [Earlier calculator](met/full_record_power.py)


On 13 Dec, 451 targeted checks passed across the main and supplementary slow runs. The existing expected failure concerns containment of the conventional point.
