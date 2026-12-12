# E27. What can the mass equation use?

Codex, 12 Dec 2026. Based on the harvest at `3984ec8`. The [input clarification](definition/type.md) allows the entire record, including counts by error declaration. The estimator and rulings are unchanged.

- **Which information matters?** [T105, sections 1–2](definition/theorems/T105.md) gives two assignments of uncertainties to the same eleven observed pairs. Both preserve every separate cost curve, yet the T89 conditional test reverses its 95% decision. The moments of the refits identify the counts and scatter by noise geometry.
- **When is the score unique?** [T104](definition/theorems/T104.md) derives the order and rise under two indifference requirements. T105 section 3 derives the rise if adding two separately computed scores must recover the unique joint winner under the ordinary and reduced mass constraints. L25 allows pooling the whole record and fitting again. It leaves that extra arithmetic requirement open.
- **Where does the argument stop?** Transporting acceptance of every best endpoint under L5 and L14 would give 100% coverage, violating S. T105 section 4 gives a count-based discount that can attain exact coverage yet moves a joint fit from 1 to 0.781 when applied before pooling. [O20](problems/O20.md) remains open.

The [known-standard tests](tests/test_known_standard_uniqueness.py) and [full-record tests](tests/test_full_record_comparisons.py) check the constructions. The broader targeted run passed 233 tests with two existing expected failures.
