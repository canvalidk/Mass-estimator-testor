# The equation: ours37e

**Status (14 Dec 2026).** Not the definition. This page states the equation the work is at (R-2026-12-14-1): ours37e,
written on 2 Dec and checked on 12 Dec (`../problems/O18.md`; T89). It has two layers (R-2026-11-30-1). Layer 1 is the
evidence: a cost for every candidate mass, and a count. Layer 2 is the quoted set, cut from Layer 1 at a level declared
before the readings are seen. For one body the ideal rule keeps the true mass in exactly the stated share of series at
every push, rest included (T89), which is what success is (R-2026-12-02-3, R-2026-12-02-4, R-2026-12-02-5). What it
leaves open is at the end of this page. ours33, which this page stated from 17 Nov to 14 Dec, is history: its statement
is this file at commit `ba637c0`. Edit in place when the equation changes; git holds the history.

## Inputs

A reading i declares its data $\mathbf y_i=(\tilde{\mathbf F}_i;\tilde{\mathbf a}_i)\in\mathbb R^{2d}$,
an error covariance $\Sigma_i$ (positive definite, any correlation), a candidate subspace $N_i$ ($d\times k_i$,
orthonormal columns; $I_d$ when nothing is known about the push's direction), and a window over which both channels are
averaged (`type.md`). Declared once for the result, before the readings are seen: the level $1-\alpha$, with
$0<\alpha\le\tfrac12$. There is no starting law and no number for how well a σ is known.

A scale $s$ sets the chart $m=s\tan\phi$ ($s=\sigma_F/\sigma_a$ for one noise ratio). The curve and the set do not
depend on it. It is the value returned as the point when every mass ties (the all-zero input).

## Layer 1: the evidence

**The frame (T36).** A reading lives in the stacked space of its force and acceleration
components; the only declared metric on it is $\Sigma_i^{-1}$ (the axes carry N and m s⁻², so space
supplies none). A mass $m$ is the $k_i$-dimensional subspace $\{(mN_i\alpha,N_i\alpha)\}$, the column
space of $C(\phi)$ below. The cost of a mass is the squared distance, in the noise metric, from the reading to that
subspace: the least correction that makes the reading compatible with $m$.

For every candidate on the closed physical arc, $m=s\tan\phi$, $\phi\in[0,\pi/2]$ (zero and infinite mass are its
two ends):

$$
H_i(\phi)=\mathbf b^\top G^{-1}\mathbf b,\qquad
C(\phi)=\begin{pmatrix}s\sin\phi\,N_i\\ \cos\phi\,N_i\end{pmatrix},\quad
G=C^\top\Sigma_i^{-1}C,\quad \mathbf b=C^\top\Sigma_i^{-1}\mathbf y_i,\qquad
K_i(\phi)=E_i-H_i(\phi),
$$

with $E_i$ the whitened energy of the data inside the span of all candidates. For unrestricted directions and
independent isotropic errors with variances $v_F,v_a$ per component this is
$K_i(m)=\lVert\tilde{\mathbf F}_i-m\tilde{\mathbf a}_i\rVert^2/(v_F+m^2v_a)$.

**The curve, the count, the leftover.**

$$
K(m)=\sum_iK_i(m),\qquad n=\sum_{i:\,\mathbf y_i\ne0}k_i,\qquad L=\min_mK(m).
$$

- The costs add at the same mass (T73). The order and the grouping of the readings change nothing (L25).
- An exact-zero reading has $K_i\equiv0$ and is left out of the count: it changes nothing (L20). A tiny reading that
  is not zero counts (T83 (2)). Readings of a body at rest are of the second kind: they are noise, they count, and
  nothing asks that they change nothing ([`body_at_rest.md`](body_at_rest.md), R-2026-12-24-1).
- $L$ is the leftover: the correction the readings need whichever mass is true. It is reported beside the result. It
  tests nothing, because the law failing is not an alternative (R-2026-11-24-5).
- What later readings on the same instrument geometry need from earlier ones is the curve and the count; three sums
  and the count hold them (T91). Readings on different geometries are kept apart until the cut (T91 §4).
- Two independently measured bodies: the cost of a total $M$ is the least of $A(x)+B(y)$ over the splits with
  $x+y=M$, and likewise for the reciprocal sum under a common force (T74).

All combining is done here. A quoted set is never combined (R-2026-11-30-1).

## Layer 2: the quoted set

At a candidate $m$, whiten the readings and stack them as $Z$. Let $P_m$ project onto the candidate's subspace, and

$$
U=P_mZ,\qquad V=(I-P_m)Z,\qquad K(m)=\lVert V\rVert^2,\qquad D_m(Z)=K(m)-\min_{m'}K(m').
$$

$U$ is the part of the readings that can hold the unknown pushes. $V$ is pure noise if $m$ is the true mass: a
standard Gaussian in $n$ dimensions, independent of $U$. $D_m$ is the rise: how much better the best mass fits these
readings than $m$ does. Hold $U$ fixed, draw a fresh $V^*$, redo the whole fit, and ask how often the rise is at least
the one observed:

$$
p(m)=\Pr\big(D_m(U+V^*)\ge D_m(Z)\,\big|\,U\big),\qquad\text{keep } m \iff p(m)>\alpha .
$$

- Every mass at which the curve is least has rise zero and $p=1$. The kept set is never empty.
- An error common to every mass cancels in the rise. No factor on the result is computed from how much the readings
  disagree (R-2026-12-14-1).
- **The level.** For every fixed design with $n>0$, every true mass on the arc and every fixed list of pushes, zero
  push included, the ideal rule keeps the true mass with probability exactly $1-\alpha$ (T89 §3). No distribution of
  pushes is assumed.
- **No push.** Every mass then gives the same law of the data, and each mass is left out of one series in twenty
  (T88 (5)). On an input that is exactly all-zero ($n=0$) every mass is kept.
- **Strong push.** On one instrument geometry, with $E$ the squared push in noise units and $E/\sqrt n\to\infty$,
  the whole set is within a whitened angle of order $r=\sqrt{n+E}/E$ of the truth, and at an interior truth its edges
  at the 95% level tend to $\pm1.96\,r$ about the best mass (T89 §5).
- **The shape.** An interval, a ray, two pieces or every mass (T80). One reading with $\tilde{\mathbf F}=10\,e_1$,
  $\tilde{\mathbf a}=-10\,e_1$ and unit noise keeps $[0,\,0.014]\cup[72.4,\,\infty]$.

In the statistics literature this is a conditional likelihood-ratio test under weak identification; T89 gives the
reference and says which statements are the project's own calculation.

## Point

The mass at which the curve is least, on the closed arc (T81). Every such mass is in the kept set. Where several
masses tie, the point returned is a convention and is marked as one. On the opposed reading above the curve is least
at zero and at infinite mass. The swap and rotations (L4, L16) allow a single point only at $s$, which the code
returns, marked; that point is not in the set (T87 (4); `../problems/O18.md`). Which point is owed there is open.

## Output

The kept set as a list of intervals on $[0,\infty]$; the point, its convention mark and the masses at which the curve
is least; the leftover $L$; the count $n$; the level; and the evidence itself, for combining.

## Exact inputs

$\sigma=0$ does not enter this function. It goes to the exact branch (T1): compute
$m_1=\mathbf F\cdot\mathbf a/\lvert\mathbf a\rvert^2$ and $m_2=\lvert\mathbf F\rvert^2/(\mathbf F\cdot\mathbf a)$;
one mass iff $m_1=m_2\in(0,\infty)$; no mass if they disagree or agree outside $(0,\infty)$;
every mass at exact 0/0, the only place "undefined" survives.

## What stands, and what is open

- **Stands, for one body under the Gaussian model with every σ believed (L13, L18):** the level, with equality, at
  every push (T89). Measured on the code: 54 of 54 cells within the sampling band, 40,000 series each
  (`../presets/ours37e_success.yaml`; `../problems/O18.md`, 12 Dec).
- **Open, which false masses are excluded.** The level fixes how much is rejected at each fitted part $U$. It does
  not fix which leftovers. Ordering by $J=D\,(1+K/(1+\lVert U\rVert^2+K))$ and calibrating its own tail also meets the
  level and keeps every best mass, and it disagrees with the rise on a set of positive probability (T89 §4). T90 names
  the extra demands that would select the rise; none of them is a ruling. Uniqueness is the stake (F2), so this is the
  item the page is furthest from (`../problems/O20.md`, 12 Dec).
- **Open, the point at a tie** (above; T87 (4)).
- **Open, two bodies when only the total is asked.** Calibrating at the fitted split keeps the true total in less
  than the stated share (94.14% in one limit). Equality at every split and useful exclusion cannot both hold beside a
  measured body at rest (T92). The largest tail over the splits keeps at least the stated share (T93). A declared
  coupled experiment (common acceleration, opposite forces, an isolated collision) reduces to one body, where T89
  applies (T94).
- **Open, about the goal** (`bounds.md`, Questions): whether the level is also asked at each size of fluke; what
  gives way at no push. Measured 18 Dec (T116): in the series of each size of leftover this rule is not at its level at
  a weak push, and the same comparison among redraws with the readings' own leftover is. Ruled the same evening (R-2026-12-18-1): the share is asked at each size of leftover. T116's rule is being extended
  (briefs B29 to B32) and takes this page when it is named; until then this equation stands.
- **The code against the ideal rule.** A common instrument geometry is integrated by quadrature; mixed geometries by
  seeded redraws; edges are found numerically and flagged when a float cannot resolve them (`../problems/O18.md`).
- **Not done:** `proof.md`'s table is still read against ours33. The Gaussian model is stipulated (L13).

## In the tester

`met/ours37e.py`: `ours37e(readings, level=0.95)` on a list of
`Reading(force, acceleration, cov, subspace=None, window=None)`. Returns `intervals`, `point`, `point_is_convention`,
`minimizers`, `k_min` (the leftover), `n`, `level`, `shape`, `unresolved_float_edges`, `p_at` and `evidence`.
`p_value(readings, mass)` gives one candidate's tail and `prepare_p_value(readings)` a function for a sweep. Its tests
are `tests/test_ours37e*.py` and `tests/test_e24_*.py`; its studies, `presets/ours37e_success.yaml`,
`presets/ours37e_coverage.yaml` and `presets/ours37e_benchmark.yaml`. The earlier probes stay callable in `met/`, as
history.

## History

- ours21 (21 Sept): flat in the two magnitudes; weighting $df\,d\alpha\,d\Omega$.
- ours24 (24 Sept): flat in the push vector (the $r^{d-2}$ change).
- ours25b (25 Sept): stacked-length readout for many readings.
- ours26 (26 Sept): per-axis noise. ours27 (27 Sept): full covariance per reading.
- ours28 (28 Sept): a per-reading size law; withdrawn 30 Sept.
- ours29 (30 Sept): misfit weight and Bartlett power.
- 10 Oct: the window joins the type; the exact branch restated in pairing form.
- 2026-10-24: this file created.
- 2026-10-28: the point is the law's median (provisional); the cloud readout kept for comparison.
- ours30 (29 Oct, R-2026-10-29-1): the misfit weight reads the misfit at the best positive mass, numerator k − ½.
  Stated here until 17 Nov. Its statement is this file at commit `688cd8f`.
- ours31 (30 Oct): the exact cut factor per reading, $\nu_{\rm eff}$ declared, no η. ours32 (1 Nov): η put back, as a
  power. Both in `../problems/O18.md`.
- ours33 (4 Nov): the declared noise's density of the residual (T48) and η as a warp of the report (T47). Stated
  here from 17 Nov (R-2026-11-17-2) to 14 Dec. Its statement is this file at commit `ba637c0`.
- ours34 (22 Nov): the curve with no starting law, the point where it is least, a set beside it. ours35 (24 Nov),
  ours36 (29 Nov), ours37a to ours37d (30 Nov to 2 Dec): cuts of that curve. All in `../problems/O18.md`.
- ours37e (2 Dec; checked 12 Dec, T89): the rise compared with its own redraws at the fitted part.
- **2026-12-14: this page states ours37e** (R-2026-12-14-1).
