# A zero-neutral state that recovers the ordinary repeat width

Consider repeated scalar pairs on one common rotating instrument. Keep the physical mass-cost curve and the entire additive function of whitened row energies \(e_i\ge0\)
\[
               L(t)=\sum_i[1-\exp(-t e_i)],\quad t>0.
\]
Every term comes from the existing readings. The old energy count is \(L(1/2)\); the total energy \(E=\sum_i e_i\) is available from the common Gram or \(L'(0+)\). Adding any batch adds its function pointwise. Exactly zero rows leave every value unchanged. For a finite series the function can be represented by the list of positive energies and their multiplicities.

For the quote take \(x=L(1+E)\), so \(0\le x\le M\), the number of scalar slots. Here \(1+E\) is an explicit provisional choice in whitened noise units. Any positive finite continuous nondecreasing function of \(E\) that diverges as \(E\to\infty\) also works in the limit below. Pooling \(x\) itself by addition would give a different operation. It is evaluated only after the energy functions have been pooled.

## Coverage with unknown physical dimension

Write \(C_j\) for the [proved physical cost cutoff](e22_persistent_push.md) using the full-Gram spread and the calibrated lower-branch correction at supplied physical dimension \(j\ge2\), with its fixed floor and clipping to the physical maximum \(\ell\). Set \(C_1=\ell\), and let \(U_n=\sup_{j\ge n} C_j\) for \(n\ge1\), all evaluated on the same supplied curve. This defines a mathematical report; no finite numerical approximation of the infinite supremum is assumed here. Flat curves retain the whole ray.

For \(0\le x\le1\) retain the whole ray. Otherwise linearly interpolate \(U_{\lfloor x\rfloor}\) and \(U_{\lceil x\rceil}\) at \(x\), using \(U_x\) at an integer. Keep the masses whose physical costs are at or below this cutoff. The result always contains the actual \(M\)-dimensional comparison since \(\lceil x\rceil\le M\). It thus covers the fixed true mass at every signal and shared error radius, including radius zero, at the supported levels \(0<\alpha\le0.1\). The same curve and energy function after exact zero padding give the identical report. No number of declared slots enters the formula.

## The effective dimension on ordinary repeats

Let the true signal in the two whitened channels of row \(i\) be the fixed vector \(v_i\) along the common true line and let the errors in different rows be independent standard Gaussian pairs. Assume a fixed interior mass and \(\sum_i\|v_i\|^2/M\to s\in(0,\infty)\). The observed \(e_i=\|v_i+Z_i\|^2\) have \(E/M\to 2+s\) in probability. Indeed \(E\) has mean \(2M+\sum_i\|v_i\|^2\) and variance \(4M+4\sum_i\|v_i\|^2\). For every fixed \(t>0\),
\[
 \mathbb E\,\exp(-t e_i)
 =\frac{1}{1+2t}\exp\!\left[-\frac{t\|v_i\|^2}{1+2t}\right]
 \le (1+2t)^{-1}.
\]
On \(1+E\ge t\), \(0\le1-x/M\le M^{-1}\sum_i\exp(-t e_i)\). For any \(\epsilon>0\), Markov's inequality bounds the probability of \(1-x/M>\epsilon\) by \(\Pr(1+E<t)+1/[\epsilon(1+2t)]\). First let \(M\to\infty\), then \(t\to\infty\). Hence \(x/M\to1\), even for highly uneven signal allocations. This is a repeat-experiment limit, separate from the deterministic bound \(x\le M\) used for finite-sample coverage.

It remains to check that taking the supremum and interpolating preserve the sharp width. The full-Gram spread \(X\to s\). On any compact neighborhood of \(s\) contained in \((0,\infty)\), \(X_c(j)\) and \(a_{j-1}\) are \(O(j^{-1/2})\). The correction there therefore equals the rationalized lower root for all sufficiently large \(j\), and
\[
               j b_{j-1}(X)=q(1+1/X)+o(1)
\]
uniformly on this neighborhood, where \(q=\chi^2_{1,1-\alpha}\) and the subscript on \(b\) denotes residual degrees of freedom. This follows directly from the displayed root in the [fixed-dimension proof](e22_persistent_push.md). For \(n/M\to1\), the term \(j=n\) gives the lower bound on \(M\sup_{j\ge n} b_{j-1}(X)\); the uniform upper bound for every \(j\ge n\), times \(M/n\), gives the same limit \(q(1+1/s)\). The fixed floor passes through the supremum by monotonicity, as does clipping. On ordinary unit-noise repeats \(k/M\to1\), \(\ell-k\) is of order \(M\), and the angular width supplied by \(q(1+1/s)\) exceeds the Gaussian floor. Both endpoints of the interpolation thus have the exact asymptotic repeat width. Their convex combination has it as well.

The extra energy information is material. For scalar energies \((u,v)\), put \(a=\exp(-u/2), b=\exp(-v/2)\). On a common ray with only two positive rows the trace and \(L(1/2)\) happen to determine \(a,b\). Three rows already show that this can fail. On one common ray choose the triples of \(a_i=\exp(-e_i/2)\)
\[
 (1/4,1/4,3/4),\qquad(1/2,(3+\sqrt3)/8,(3-\sqrt3)/8).
\]
Each sums to \(5/4\) and has product \(3/64\). Both give the same Gram and the same old count, but sums of squares differ (\(11/16\) and \(5/8\)), so \(L(1)\) differs. Consequently the new state cannot be computed from \((K,L(1/2))\) after the rows have been discarded. The construction establishes sufficiency of retaining more information about the energies. Its choice of energy function, interpolation and finite-spread corrections has no uniqueness claim.
