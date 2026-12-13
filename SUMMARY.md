# E27. What can the mass equation use?

Codex, 12–13 Dec 2026. Based on the harvest at `3984ec8`. The [input clarification](definition/type.md) allows the entire record, including counts by error declaration. The reference equation and rulings are unchanged.

**Latest result.** The best fits of future Newtonian experiments can compare the support two old records give a mass. The 95% decision is unique almost surely at each mass **if** a retained true claim should cost as little as possible to reconcile with a decisive repeat. One weak repeat can prefer the reverse. [O20](problems/O20.md) remains open.

- [T109](definition/theorems/T109.md) derives the uncut cost if each sensor bears its own error on reveal and both orders reconstruct the same true pair. A second proof uses varying precision.
- [T110](definition/theorems/T110.md) builds a comparison from six ordinary readings of two bodies and an unknown auxiliary. No exact mass or total is needed.
- [T111](definition/theorems/T111.md) shows why that comparison selects T89 only with a further demand on the quote. Rules carrying identical records can make identical future predictions while disagreeing about what to retain.

**Earlier results**

- **Which information matters?** [T105, sections 1–2](definition/theorems/T105.md) gives two assignments of uncertainties to the same eleven observed pairs. Both preserve every separate cost curve, yet the T89 conditional test reverses its 95% decision. The moments of the refits identify the counts and scatter by noise geometry.
- **When is the score unique?** [T104](definition/theorems/T104.md) derives the order and rise under two indifference requirements. T105 section 3 derives the rise if adding two separately computed scores must recover the unique joint winner under the ordinary and reduced mass constraints. L25 allows pooling the whole record and fitting again. It leaves that extra arithmetic requirement open.
- **Where does the argument stop?** Transporting acceptance of every best endpoint under L5 and L14 would give 100% coverage, violating S. T105 section 4 gives a count-based discount that can attain exact coverage yet moves a joint fit from 1 to 0.781 when applied before pooling.
- **Exact coverage with spread on conflict.** [T106](definition/theorems/T106.md) gives a family of exact one-body tests that preserve the mass order and strong-signal precision. On a fixed incompatible record their sets need not contract when the declared errors shrink.
- **Can one test exclude the most false masses?** [T107](definition/theorems/T107.md) tests that reading of success. At one weak signal a comparison suggested by L21 uniquely selects the rise. At a second signal a rival improves on it. Even with a single full 3D reading, one true mass and one tested mass, uniform optimality fails in the stated classes.
- **The displayed point.** [T108](definition/theorems/T108.md) shows why exact coverage conflicts with always including a symmetric point stably at opposition. [O20](problems/O20.md) remains open.

[Six-reading construction](met/future_fits.py) · [Sensor tests](tests/test_sensor_order.py) · [Comparison tests](tests/test_future_fits.py) · [Replication tests](tests/test_replication.py) · [Earlier calculator](met/full_record_power.py). On 13 Dec the targeted run passed 396 tests, with two slow tests skipped and one existing expected point-containment failure.
