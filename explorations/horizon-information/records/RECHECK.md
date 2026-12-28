# D155 · Independent check of Gravity 33, version 3

28 December 2026. I compared the [manuscript](../../../papers/gravity/gravity-33/manuscript.tex) and [PDF](../../../papers/gravity/gravity-33/endless-web-no-quiet-state.pdf) with version 2 at 4f7fb58, the earlier referee reports and the [revision note](G33.md). I checked the changed arguments. I did not repeat the priority search, rerun the large simulations or independently reconstruct every unchanged proof. This is an AI check. No specialist has reviewed it.

**Verdict.** The revisions address the objections in the note. I found no counterexample to a revised theorem. I clarified Table 1 and the rounding in Theorem 4, rebuilt the PDF and checked both pages. These wording changes have no separate referee.

## Compactness and the scope of the flat result

The two alternating laws in the note disprove a simultaneous upper limit over the original sequence. Along one convergent subsequence, approximate each closed threshold from above by continuous functions of the mark. The Poisson count in the unit cube bounds the tail uniformly. This gives the required Palm inequality for every threshold along that same subsequence. Theorem 2 preserves the probabilities under boosts. In Theorem 3 the relevant probability is the convergent cube density. Both uses survive.

Table 1 now specifies a non-zero rule under the assumptions of §2. In dimension at least three the fraction below a fixed bound tends to zero. This says nothing about a chosen point. Independent coin marks can leave a positive fraction quiet when the rule uses extra randomness.

## Slab averages and the finite-box infimum

Inserted endpoints can block a link outright. Otherwise the Poisson void probability for the union applies. The exponential of minus the average volume dominates both cases. At fixed time fraction $u$ the leading degree is proportional to $u^2+(1-u)^2$. Squaring before averaging gives the retracing coefficient $12\pi^2(7/15)=55.26978\ldots$. The other loops give $36\pi^3/5$, for a total of $278.51498\ldots$. The upper coefficient with the published strength is $\kappa\sqrt{2\pi\sqrt6/3}/2=0.07358370\ldots$. Rounding to $1.133$ before multiplying by $\kappa$ would give $0.07361637\ldots$. Theorem 4 now points to the unrounded calculation.

Theorem 5 centres the fields and uses one state per box. For real weights, $P_\delta$ is real symmetric and $X_+-(X_+)^T=X$. Conjugating by $P_\delta^{-1/2}$ therefore restores the commutator. Continuity of the square root and polar decomposition give the trace infimum even at singular weights. The table now says **infimum**. Take a small box of centres and a profile with a flat top. Two linked points can lie in that flat part for every centre, with no other sampled points. Only their sum is measured. Its trace bound is zero, but zero variance would make the positive covariance annihilate this real vector, forcing the commutator to annihilate it too. The two-point link matrix is invertible.

The shifted loop bound is uniform because the integral of the inverse squared spatial distance over a ball of radius $d$ about the singularity is $4\pi d$. Thus the displaced singularities contribute arbitrarily little as $d$ shrinks. The finite colouring argument works at fixed duration and fixed compact profile. It gives neither a uniform onset in width nor a bound on one specified measurement. Adding positive diagonal noise preserves the commutator and can flatten all point variances in a finite box.

## Appendices

**A.** The six-step return density reweights the two-step marginal after closure. Independent copies of the Poisson process on each sliver's overlap with all the others give the stated coupling, even with triple overlaps. Separated null directions constrain two independent coordinates to widths of order $R^{-1}$. The total of the limiting smoothed kernel stays fixed as its shape changes.

**B.** Splitting the interval integral at $(1+e^d)/2$ gives the stated volume, with leading term $\pi(Z-1)^2/6$. The earlier-to-later sign and $\kappa\sqrt{3/2}=1/(4\pi)$ agree with the conformal commutator. The radial Jacobian cancels the kernel height. For distinct fixed limiting directions the intersection has two widths of order $\rho^{-1/2}$ and two at most of order $\rho^{-1/4}$, giving $O(\rho^{-3/2})$ volume on compact time ranges. The smoothed term needs time ordering alone.

The remote past estimate is terse. Here is a check including the slower exponential in the joint bound. Set $R=|\eta_y|$, $r=|\mathbf y|$, and fix the support of the test function. For $R$ large, the integral over that support of the future kernel $\sqrt\rho\,e^{-\rho V/2}$ vanishes for $r>R+C$. It is bounded for $|R-r|\le C$ by integrating along the spatial direction of $\mathbf y$, where the derivative of $Z$ stays away from zero. Further inside, $Z$ grows at least proportionally to $R-r$, and $\sqrt\rho\,Z^{-\rho}\le C/Z$ for large $Z$ and $\rho\ge1$. This gives a uniformly bounded squared integral in $r$. For ordinary rescaled smooth bumps, the smeared cone has width $O(1+sR)$ and height at most $C/(1+sR)$ after integrating against the test. Integrating over the compact source gives the constant bound, while integrating the cone delta against the bump at $y$ gives $C/(sR)$. Thus both squared integrals against $R^{-4}r^2\,dr\,dR$ beyond $M$ are $O(1/M)$. Cauchy's inequality covers their product.

The common choice of $a$ uses compact closure of the supported test balls in the sup norm. Positivity handles mixed tests for the correction, and the Poisson variance estimate handles the supplied vacuum. The limit concerns each fixed test pair. It does not select the Bunch–Davies vacuum or predict a finite observer's detection probability.
