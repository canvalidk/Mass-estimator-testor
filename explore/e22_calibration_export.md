# Certifying the 95% common-instrument calibration

At effective count \(c=3\), E21 exports \(q_F=18.512820512820483\) and \(A=3331.933103955158\). Its own central unrestricted calibration equation requires a rejection probability of \(0.05\). With exactly the two binary floating-point outputs as inputs, the true probability lies between **0.05027305 and 0.05035323**. Even increasing the two thresholds to \(18.514\) and \(3333\) leaves probability greater than **0.05022605**. These are deterministic bounds. The test applies 1,024 angle cells for the first calculation and 512 for the second. The discrepancy occurs at an integer count and does not require count rounding. The original export determines the shoulder by treating a 128-midpoint quadrature result as exact. [Original export](e21_positive_sublevel.py) · [Checks](../tests/test_e22_calibration_export.py)

The witness above concerns the central equation used to select the coefficients. The final physical report also restricts the mass arc, uses the measured count, and includes the chi-square floor. Those steps must be accounted for separately to infer undercoverage of a physical report.

## Returning certified coefficient bounds

Write \(d=c-1\), \(u=q_F/d\) and \(a=A/d\). At a given \(d\), the executable returns rationals \(u_{\rm lo}\le u\le u_{\rm hi}\) and \(a_{\rm hi}\ge a\). It verifies every endpoint with directed bounds. The floating-point routines only propose trial values. The resulting upper bounds may be wider than the exact calibration, with the difference affected by the number of cells. The implementation handles \(9/8\le c\le1025\) at 95% confidence. An out-of-range count or inability to certify the bracket requests a conservative fallback from the caller. [Reference implementation](e22_calibration_export.py)

### Student coefficient

For the same count \(c=3\), the exact Student odds are \(361/39=9.256410\ldots\). Independent angle quadrature gives \(a\approx1692.13273\). With 256 cells the verified upper pair rounds upward to \((9.29257,1721.064)\), and with 4,096 cells to \((9.25868,1693.940)\). The underlying E21 output instead has \(A/d=1665.96655\ldots\). The finite-resolution repair deliberately leaves a measurable allowance above the continuous coefficients.

Set \(p=d/2\). The Student odds \(u\) solve \(I_{1/(1+u)}(p,1/2)=1/20\), where \(I\) is the regularized incomplete beta. To certify either side of the decreasing tail, write the unnormalized partial beta integral as
\[
 J(p,q,t)=\frac{t^p}{p}\int_0^1(1-t s^{1/p})^{q-1}\,ds .
\]
Always evaluate it on \(t\le1/2\). Normalize by \(J(p,q,1/2)+J(q,p,1/2)\) and use the complementary partial beta at \(1-t\) if \(t>1/2\). The remaining integrand is monotone on the unit interval for all positive shapes. Endpoint rectangles give one-sided bounds, including \(d<1\), where the original beta density diverges at both ends. Outward division of the numerator and denominator certifies each Student bracket endpoint.

### Shoulder coefficient

Let \(Z=\sin^2\theta\), with \(\theta\) uniform on \([0,\pi/2]\), and \(G\) the independent central spread from E21. For positive \(u\) and a trial \(a\ge0\), rejection means \(G^2Z-uG>a\). The reciprocal spread at that boundary is
\[
 r=\frac{2Z}{u+\sqrt{u^2+4aZ}} .
\]
Substituting the central spread survival law, the tail is the angular average of
\[
             [1-(1+2r)^{-2}]^{d/2}.
\]
This integrand increases in \(Z\), so left and right endpoint averages bracket the tail. For a dyadic grid the code encloses each \(Z\) by repeated cosine half-angles, symmetry, and \(\sin^2\theta=(1-\cos 2\theta)/2\). At a fixed endpoint, use a lower square root for an upper \(r\) and an upper square root for a lower \(r\).

To certify \(a_{\rm hi}\), test a proposed \(a\) at the **lower** endpoint \(u_{\rm lo}\). If the upper Darboux sum is at most \(1/20\), then the true tail at \(u\) is also at most \(1/20\), since increasing \(u\) decreases \(G^2Z-uG\). Thus \(a\) exceeds or equals the exact shoulder coefficient at the exact Student odds. Making both returned cost coefficients upper bounds gives pointwise inclusion of the mathematical rule whenever the physical cost inputs are also bounded in the required directions.

### Arithmetic and the Gaussian floor

Algebra uses rational numbers. For \(x^r\) with rational exponent, the code encloses \(r\log(x)\), reverses the required logarithm bound when \(r<0\), and takes the directed exponential. Decimal square root, exponential and logarithm round to nearest at the selected precision. Moving to the adjacent Decimal on the required side encloses the real result. Each input conversion uses outward division of exact Decimal integers. Rounding bounded ordinates outward to a common denominator of \(10^{27}\) allows summation with integers. No claim relies on the accuracy of SciPy's initial proposals.

The rational \(q=3.841459\) is an upper bound for the 95% chi-square floor with one degree of freedom. Indeed its CDF is
\[
 \sqrt{2q/\pi}\sum_{j=0}^\infty
       \frac{(-q/2)^j}{j!(2j+1)} .
\]
The decreasing alternating series has a lower bound at term 15, counting from zero. Squaring this positive lower sum and multiplying by \(2q/\pi_{\rm hi}\) gives more than \((19/20)^2\) in rational arithmetic. The test obtains \(\pi_{\rm hi}\) from the alternating arctangent series in Machin's formula. This fixed floor upper bound contributes less than \(2\times10^{-7}\) excess squared cost.
