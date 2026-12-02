# One body: equality at the stated level

For a nonempty, fixed design with the declared Gaussian errors, the ideal ours37e set contains the true mass in **exactly 95%** of series. The result is finite-sample, covers every fixed push including zero, and allows arbitrary positive-definite covariance and a different declared subspace at every reading. It also holds at the two endpoints of the closed mass ray. At an interior mass every confidence level between zero and one works. At an endpoint levels from 50% upward work universally. Lower confidence levels can exceed their target.

This is an equality refinement of the full-type validity argument in T75(1) and of T88(2) for a common noise shape. The statistic is twice the Gaussian profile log likelihood ratio. Conditional calibration with known Gaussian covariance is classical. The radial and endpoint arguments below give the extra step for the project's positive-mass arc. [T75](../definition/theorems/T75.md) · [T88](../definition/theorems/T88.md) · [Moreira (2003)](https://doi.org/10.1111/1468-0262.00438)

## Experiment and decision

Each independent reading has a force and acceleration vector, known positive-definite joint covariance, and a fixed allowed push subspace of dimension \(k_i\ge1\). Its physical means share the true mass and may otherwise vary freely across readings. Use units with \(m=\tan\theta\), \(0\le\theta\le\pi/2\). In a coordinate basis of the subspace its possible means are \((\sin\theta\,b_i,\cos\theta\,b_i)\) embedded in the two channels. This parametrization also defines both endpoint laws. Restrict the whitened observation to the span of the two embedded channel subspaces. The omitted component has zero mean at every candidate, so its cost cancels in the likelihood ratio.

The resulting stack \(Z\) lives in \(2n\) Euclidean dimensions with identity covariance, \(n=\sum_i k_i\). Let \(L_\theta\) be the \(n\)-dimensional whitened mean space and \(P_\theta\) its orthogonal projector. Write
\[
 K(\theta)=\|(I-P_\theta)Z\|^2,\qquad
 D_\theta=K(\theta)-\min_\psi K(\psi).
\]
The minimum exists by continuity on the compact arc. At the tested candidate put \(U=P_\theta Z\) and \(V=(I-P_\theta)Z\). Define the ideal decision through \(p_\theta=P(D_\theta^*\ge D_\theta\mid U)\), where the replicate holds \(U\) fixed and redraws the entire orthogonal residual under that candidate. Keep the mass if \(p_\theta>\alpha\). A minimizer always has \(D=0\) and \(p=1\), so the mathematical set is nonempty on every dataset.

## Which mass do the readings support according to Newton?

Take Newton's second law as given. At each finite candidate mass the true force and acceleration on every reading must satisfy $F_i=m a_i$. A complete Newtonian explanation specifies the common mass and all the true pushes. We want to know how much better these same readings could be explained by changing the mass while continuing to obey that law.

**Premise for ranking the evidence.** For any relative likelihood threshold $0<r\le1$, a mass qualifies exactly when at least one admissible push history at that mass explains the readings at least $r$ times as well as the best complete Newtonian explanation. The fraction $r$ has the same meaning for every dataset. This is a choice about how to report evidence for a mass when the pushes are unknown. It lets the pushes vary freely and requires no probability distribution over them.

**Derivation.** For observed whitened data $z$, a complete explanation at angle $\theta$ has a mean $\mu\in L_\theta$ and Gaussian likelihood proportional to $\exp(-\|z-\mu\|^2/2)$. The proportionality factor is common to all explanations of these readings. The best push history at that mass attains $\mu=P_\theta z$, so its squared residual is $K(\theta)$. The best explanation across the whole Newtonian family attains $k=\min_\psi K(\psi)$. The premise therefore gives

$$
\theta\text{ qualifies at }r
\quad\Longleftrightarrow\quad
\frac{\max_{\mu\in L_\theta}\mathcal L_z(\mu)}
     {\max_{\psi}\max_{\nu\in L_\psi}\mathcal L_z(\nu)}
=\exp\!\left[-\frac{K(\theta)-k}{2}\right]\ \ge r .
$$

Knowing which fractions a mass meets determines its relative support and hence its ordering, up to a strictly monotone change of scale. On one dataset, subtracting $k$ leaves the order of the masses unchanged. Its importance appears when testing the *same* mass across datasets. A cost of 20 against a best cost of 19 is stronger relative support than a cost of 4 against a best cost of 0. Changing the mass buys only one unit of fit in the first experiment and four in the second.

**From ranking to the 95% decision.** The fractions above define the ordering. For the confidence set we reject the least-supported observations at each fixed candidate and along-line observation $U$. The proof below shows why exact coverage at every push forces the conditional rejection probability to be 5%, and why the resulting cutoff is unique up to probability-zero differences. Thus the stated premise selects the rise $D_\theta$ and exact coverage selects its conditional cutoff. The coverage theorem itself holds independently of the rationale for choosing $D_\theta$. Other orderings can attain that same coverage under the same Newtonian Gaussian model. [Explicit competing ordering](e24_concentration.md)

## What conditioning removes

When the candidate is true, \(U\sim N(\mu,I_n)\) in \(L_\theta\) for some fixed push mean \(\mu\), and \(V\sim N(0,I_n)\) in its orthogonal complement. Their cross-covariance vanishes and the joint law is Gaussian, so they are independent. This determines the conditional reference experiment exactly at every push. To obtain equality at 95% we need the conditional law of \(D_\theta\) to have no tie at the rejection cutoff.

## Positive rises have no atoms

Fix \(U=u\), and condition further on the direction \(v\) of \(V\). Its length \(r\) has the continuous chi distribution on \(n\) degrees of freedom. For \(n=1\), the direction is one of two signs and the length remains continuous. At this fixed direction,
\[
 D(r)=\max_\psi \big(\|P_\psi(u+rv)\|^2-\|u\|^2\big).
\]
Each competing fit contributes a convex quadratic in \(r\). At \(r=0\) every one is nonpositive, and the tested fit contributes zero for all \(r\). Thus \(D\) is convex, \(D(0)=0\), and \(D\ge0\). For \(0<r<s\), convexity gives \(D(r)\le(r/s)D(s)\). Consequently a positive target value can occur at most once along the ray. Its probability is zero. Averaging over directions proves the assertion for every \(u\). An atom at zero is the only remaining possibility.

## A second way to evaluate the mixed-instrument tail

For a positive observed rise \(d\) the same ray argument integrates out the length of the simulated residual explicitly. At fixed unit direction \(v\) define \(a_\psi=\|P_\psi v\|^2\), \(b_\psi=\langle P_\psi u,P_\psi v\rangle\) and \(h_\psi=d+\|(I-P_\psi)u\|^2>0\). The competitor reaches gain \(d\) when \(a_\psi r^2+2b_\psi r\ge h_\psi\). Its first crossing is
\[
 r_\psi=\frac{-b_\psi+\sqrt{b_\psi^2+a_\psi h_\psi}}{a_\psi}\quad(a_\psi>0).
\]
When \(a_\psi=0\) this competitor never crosses. Put \(r_*(v)=\inf_\psi r_\psi\), using infinity for an empty set of crossings. Then the exact tail for every fixed design is
\[
 p(d\mid u)=E_{v\ {\rm uniform\ on}\ S^{n-1}}
 \left[\Pr\{\chi_n^2\ge r_*(v)^2\}\right].
\]
For one residual component the average has just two directions. For more components, replacing a simulated radial hit by its conditional probability given direction weakly reduces variance by the law of total variance. Evaluating the root infimum globally remains necessary for a certified number. This identity provides an independent route to auditing a mixed-instrument tail.

## How much probability can be at zero?

In fixed whitened coordinates stack the mean maps as a matrix \(B_\theta\) with range \(L_\theta\). The columns of \([B_\theta,B'_\theta]\) are linearly independent: before whitening the two coefficient pairs \((\sin\theta,\cos\theta)\) and \((\cos\theta,-\sin\theta)\) span the two channel directions, and whitening is invertible. Differentiate \(P_\theta B_\theta=B_\theta\) to obtain
\[
 P'_\theta B_\theta=(I-P_\theta)B'_\theta .
\]
The right side has full column rank. Thus \(P'_\theta u\) is a nonzero residual vector for every nonzero \(u\in L_\theta\). Differentiating \(P^2=P\) shows \(P'\) has only off-diagonal blocks between the fitted and residual spaces. At the candidate the derivative of fitted energy is therefore
\[
 \left.\frac{d}{d\psi}\|P_\psi(u+V)\|^2\right|_{\psi=\theta}
       =2\,\langle V,P'_\theta u\rangle .
\]
Given \(u\ne0\) this is a nondegenerate centred normal. At an interior candidate either sign gives an admissible direction of improvement. Hence \(D>0\) almost surely. At an endpoint the inward sign gives improvement and has probability \(1/2\). Other draws can also improve at a distant fit. Consequently \(q(u)=P(D>0\mid U=u)\ge1/2\). For completeness, if \(u=0\) then \(D>0\) for every nonzero residual: any other distinct candidate space together with \(L_\theta\) spans the entire \(2n\)-space, so the residual has a nonzero projection at that other candidate.

On \(D>0\) the conditional law is continuous. Its inclusive upper tail, evaluated at a draw from this positive part, is uniform on \((0,q(u))\). At \(D=0\) the inclusive p-value is 1. Thus for \(0<\alpha<1\),
\[
 P(p_\theta\le\alpha\mid U=u)=\min(\alpha,q(u)).
\]
This proves the opening result by averaging over \(U\). In particular, the proof conditions on the along-line observation. It gives no equality after arbitrary additional conditioning, such as fixing the total realized error length.

## A sharp endpoint example

Take one scalar reading with independent unit-variance errors, and test mass zero. Set \(t=a\), the observed along-line coordinate. By reflection take \(t>0\). The other observation \(S=F\) is standard normal under the null given \(t\). For \(S\ge0\) the pair has an exact positive-ray fit and \(D=S^2\). For \(S<0\) the better endpoint gives \(D=\max(0,S^2-t^2)\). For \(x>0\) this gives
\[
 P(D\ge x\mid t)=\overline\Phi(\sqrt{x})+\overline\Phi(\sqrt{x+t^2}),
 \qquad P(D=0\mid t)=\Phi(|t|)-\tfrac12.
\]
These formulas extend to negative \(t\) by reflection and to \(t=0\) directly. Swapping channels gives the infinite-mass example. The positive part has probability tending to \(1/2\) as \(|t|\) grows. For every \(\alpha>1/2\) some \(t\)'s of positive probability have \(q(t)<\alpha\), giving unconditional overcoverage. The 50% boundary of the universal claim is sharp.

## What equality forces

Suppose any decision rule achieves exact unconditional size \(\alpha\) at this candidate for **every** unrestricted latent push vector. Write \(h(u)=P(\mathrm{reject}\mid U=u)-\alpha\). The residual law is already free of the pushes. Consequently the convolution of bounded \(h\) with the standard normal density vanishes at every \(\mu\in L_\theta\). Equivalently, the signed measure with density \(h(u)e^{-\|u\|^2/2}\) has zero Laplace transform on all real vectors. The Gaussian factor makes this transform entire in each coordinate. Successive one-variable analytic continuation gives zero Fourier transform, hence the measure is zero. Thus \(h=0\) almost everywhere. This is bounded completeness of the full normal location family.

So every rule meeting the stated target uniformly in the pushes must have the correct size conditional on \(U\). If it must also reject upper level sets of the profile LR rise at each \(U\), the conditional upper-tail decision is unique up to null sets at 95%. Completeness alone allows other orderings. Adding an a priori restriction on possible pushes would require checking completeness for that new family.

## Zero readings and numerical scope

With true push zero and at least one noisy reading, the same proof applies. Every fixed mass is covered 95% of the time. An exactly zero observed row has probability zero under every nonsingular Gaussian declaration. The branch's convention of dropping that row, even though it would contribute components to a conditional redraw, preserves unconditional coverage. On a list consisting only of exact zero rows its reported set is the whole closed ray. A structurally empty experiment has \(D=0\), and the convention there gives coverage one.

The equality theorem uses the true global minimum and the exact conditional tail. Deterministic quadrature and angular interval searches approximate these operations. For mixed instruments the branch uses finite simulation and numerical refits. Even an ideal Monte Carlo version has its own precise qualification. With \(B\) fresh independent redraws and identical exact evaluations on all \(B+1\) observations, let \(k=\lfloor\alpha(B+1)\rfloor\) and \(J\sim\mathrm{Binomial}(B+1,q(u))\). Positive statistics have distinct ranks \(1,\dots,J\) counting from the largest. Every zero has inclusive upper rank \(B+1\). Exchangeability therefore gives rejection probability \(E[\min(k,J)]/(B+1)\). The interior gives \(k/(B+1)\). At endpoints positive zero-mass can make the finite-draw rule conservative even on this rank grid. A fixed simulation seed and numerical minimization also fall outside this exchangeability statement. [Regression checks](../tests/test_e24_one_body.py)
