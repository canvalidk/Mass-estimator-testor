# Continuous physical extrema and sublevels on a common instrument

For repeated scalar readings with proportional channel covariances, an entire mass curve fits in three additive rational coefficients and a declared denominator. Its minimum, maximum and every component of a quoted sublevel can be enclosed by solving quadratics. This includes exact agreement, isolated endpoints, and two disconnected intervals. The construction assumes a common physical mass throughout the pooled series.

## Inputs and pooling

In physical force and acceleration coordinates let the covariance of row \(i\) be \(s_i\Sigma\), where \(s_i>0\) and \(\Sigma=\left(\begin{smallmatrix}v_F&r\\r&v_a\end{smallmatrix}\right)\) is positive definite. For \(m\ge0\) the cost is
\[
 K(m)=\frac{N(m)}{D(m)}
     =\frac{\sum_i(F_i-m a_i)^2/s_i}{v_F-2r m+v_a m^2}.
\]
This follows by minimizing the squared Mahalanobis correction subject to the force-minus-mass-times-acceleration residual constraint. At infinity divide numerator and denominator by \(m^2\) and take the limit. The graph direction of mass \(m\) is the direction of \((m,1)\) after whitening. The invertible whitening map sends the positive ray bijectively to a connected projective arc and preserves the order up to reversal. This argument permits an arc approaching an entire projective circle. It need not be a quadrant in whitened coordinates.

Dividing \(N,D\) by \(D(0)\) gives a unique stored denominator for each proportional shape. With that common denominator, pooling two batches adds their numerator coefficients. A zero row contributes three zeros. A vector block with several pairs having the same channel rotation can also supply the aggregate numerator whenever it has this rational curve. Computing the effective count remains a separate step. For instance, a vector reading's energy is summed over its retained components before applying the count rule to the whole block.

## Physical extrema

Write \(N=a+bm+cm^2,\ D=d+em+fm^2\). The sign of the derivative is the sign of
\[
 (ce-bf)m^2+2(cd-af)m+bd-ae .
\]
A nonconstant pencil has two distinct stationary directions on the full projective line. Indeed, the quotient is a Rayleigh quotient for symmetric matrices with a positive definite denominator. Whitening reduces it to a two-dimensional symmetric eigenproblem. Distinct eigenvalues give one minimizing and one maximizing line. Repeated eigenvalues make the quotient constant. For a quadratic derivative numerator with positive leading coefficient its lower root is a local maximum, its upper root a local minimum. With negative leading coefficient these roles switch. A linear derivative has an interior local minimum at its root only when its slope is positive and the root is positive; a negative slope yields an interior maximum at a positive root. Endpoints are always available.

If an interior minimizing direction exists, its cost is the lower root of
\[
 (4df-e^2)\lambda^2+[2be-4(af+cd)]\lambda+4ac-b^2=0.
\]
This is four times the determinant of the numerator matrix minus \(\lambda\) times the denominator matrix. Otherwise the physical minimum is the cheaper endpoint, with both recorded on a tie. Likewise an interior maximum uses the upper eigenvalue; otherwise take the larger endpoint cost. For a constant quotient every mass minimizes. This procedure can select both interior eigenvalues for a sufficiently long arc. A rank-one numerator can make the exact minimum zero even when data values and their squared costs differ by many powers of ten.

## Outward interval extraction

At a finite rational absolute cutoff \(C\), membership at a finite mass is exactly \(N(m)-C D(m)\le0\). Solve this polynomial inequality and intersect its answer with the positive ray. Infinity is also included exactly when \(c-Cf\le0\). In the equality case a linear finite-mass polynomial may be strictly positive for all positive \(m\) while infinity alone passes. A double root counts as a point even if no open neighborhood of it passes.

All rational arithmetic uses the input values as supplied. A binary float stands for its exact binary rational value. For an irrational square root of a discriminant, select a rational dyadic spacing from its bit length and enclose its square root using integer square root with a lower floor and an upper increment. A perfect rational square gives an exact pair of equal bounds. The two distinct roots of \(A m^2+B m+C_0=0\) are evaluated as \(q/A\) and \(C_0/q\), where \(q=(-B-\operatorname{sign}_+(B)\sqrt{\Delta})/2\) and \(\operatorname{sign}_+(0)=1\). This avoids loss of relative resolution even when one root is tiny. The exact signs and ordering of these expressions identify the physical stationary points without tolerance comparisons. A negative radicand and a repeated root have separate exact branches.

The solver rounds each retained component outward. If enclosures from two sides cover an entire gap, the outer report merges them. For a certified cutoff calculation, use the upper end of the minimum bracket and the lower end of the maximum bracket in any expression increasing in the minimum and decreasing in the maximum. If their separation cannot be proved positive at the chosen precision, the upper bound on the physical maximum always gives the whole ray. The code returns rational finite endpoints, so changing the output format to binary floats or printed decimal limits requires another outward rounding step.

The test cases cover an off-grid interval narrower than \(5\times10^{-70}\) around mass \(1.23\times10^{-14}\), a tie between zero and infinity, a flat curve, and a correlated design for which both stationary directions fall inside the physical arc. [Reference implementation](e22_common_arc.py) · [Tests](../tests/test_e22_common_arc.py)
