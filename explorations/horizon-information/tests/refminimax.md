# D108 · independent adversarial check

**Verdict.** I found no counterexample to the stated marked, spherical minimax rates, the testing constants or the missing-mark example. The sharp squared-error comparison as written is for the integrated expansion and its volume-normalised counterpart. The sign result also covers the expansion itself. This does not give a calibrated finite-density upper bound for a particular experiment, or an optimum under inferred marks. No specialist review.

## Two targets and two experiments

* For a sharp risk claim about the local spherical expansion at known density, add one step. Estimate area by replacing the derivative weights by the Lagrange basis values at zero, applying them to $(jh)^2U_{H_1}(jh)$ and dividing by $\sqrt3/10$. Bias is $O(h^s)$ and variance $O(h^2/k)$. Clip below at the prescribed positive area lower bound. The ratio with the integrated estimator has the required rate since the true integrated expansion is uniformly bounded. At unknown density the corresponding dimensionless ratio targets $\theta_- V^{1/4}$, with area normalised by $V^{1/2}$. Otherwise simply state the integrated target in the rate comparison.
* In the last experiment explicitly enlarge the model to allow the marked null surface to vary with the slab fixed. That obstruction does not apply if the location of the surface is furnished in the coordinate data. The original $|x|<3T$ suffices even here, since all eligible caps stay within $|x|<2T+2a$. Take $T$ small enough to keep $r>0$. The disagreement volume is exactly $16\pi R^2 T(a-2qa^3/3+q^2a^5/5)$. The laws on the no-reveal event coincide, giving the stated error, including equality when the coordinate observer knows the two candidate locations but not which one was marked.
* Reserve $V$ for total volume in the unknown-density statement. A distinct cap symbol avoids confusion. The matched marginals are $u$ and $t$ separately in each cell, not $u$ and $v$, and the two projected point processes need not agree jointly.

## Lower alternatives

The support lies inside the radial window because $|x|=|t-2u|<3a$. The conformal power multiplies the four-volume by $1\pm D$, area by its square root. At the cut $\partial_u|_v D=2m$ and $\partial_v|_u D=0$. The conformal connection term along each generator vanishes. The Misner–Sharp and trapped signs check. I recover the Einstein entries by taking the trace of the displayed Ricci tensor, giving scalar curvature $2/R^2$. The density and dominant-energy gaps are uniform after shrinking the collar and the $C^2$ change. Uniform bounds in adapted charts suffice. The normal exponential on bounded small normal velocities is uniformly close in first derivative to translation in the radial variables by the bounded connection and its first derivatives. Different angles remain distinct on radial geodesics. There is no need to infer a uniform $C^s$ bound after changing to geodesic coordinates.

The exponent in the squared Poisson affinity costs at most $16\rho m^2a^4 M A_0 I_\phi I_\psi$, using $dt\,dx=2\,dt\,du$ in absolute value. For fixed count, the squared-root distance for one point is divided by the common volume, so the affinity loses half this quantity before taking its $2n$ power. The harmonic-mean Bayes bound has the stated factor, since Cauchy–Schwarz pairs the square root of $2p_+p_-/(p_++p_-)$ with that of $(p_++p_-)/2$. The sign bound, inversion and $s$ exponents check. The unrestricted result concerns a supremum, not an attained indistinguishable pair at positive bandwidth.

## Upper expansion and a second calculation of its first derivative

Causal rectangles stay in the chart. The relative optical length comparison works even for arbitrarily short timelike segments because the cone fields coincide. On the scaled domain the polynomial comparison metrics extend to a slightly larger rectangle, where they converge in every fixed derivative uniformly over the bounded jet set. This gives a common inverse exponential branch. On an affine maximising causal segment the logarithmic time-velocity derivative bound controls the maximum velocity by a constant times the total time difference. Hence no other maximising branch can enter as depth tends to zero. The diagonal is handled by zero initial velocity. The cosine is analytic in the squared interval. Only the comparison polynomial needs arbitrarily many derivatives in this argument. The two angular disks multiply exactly by spherical symmetry and transitivity. The exponential Taylor remainder is uniform after choosing the collar so that the scaled full volume and its approximating polynomial are both bounded below. This reasoning even works for $s=2$ for individually smooth metrics with a common second-derivative budget, using the fixed-metric G31 identification of the first derivative.

I also checked the first derivative by exact polynomial integration independent of the normal-chart calculation. Set $P(0)=r(0)=1$, and write $p(y)=P_t y_t+P_x y_x$, $l(y)=r_t y_t+r_x y_x$. Take the scaled anchor $y=(-1,2b-1)$, $0<b<1$. A null-coordinate increment $(u,v)$ gives $z=(u+v,v-u)$. After dividing by $\pi/3$, the leading step measure is $24uv\,du\,dv$. The relative first-order step correction is
$$
D(y,z)=2p(y)+3p(z)/2+l(z).
$$
This follows by averaging the first optical perturbation $p-2l$ along the straight segment and adding $(p+2l)(y+z)$ for the endpoint. The anchor correction is $A=(p+2l)(y)$. Write $f,\psi$ for the integrals of $1,D$ with the step measure on $u,v\ge0,u+v\le1,u>b$, and $\phi$ for the integral of $D$ without $u>b$. For $H_n$ integrate $[(A-(n+3/4)\phi)f^n+n\psi f^{n-1}]$ against $2(3/4)_n\,db/n!$. For $M_2$ use $A-(2+3/4)\phi+D(y,z)+D(y+z,z')$ against both step measures on the four-increment simplex, integrating $b$ from $u$ to $u+u'$ with factor $2(3/4)_2$. Monomials of powers $i_j$ on the simplex integrate to $\prod i_j!/(4+\sum i_j)!$. Exact rational evaluation yields the three stripped rows in columns $(P_t,P_x,r_t,r_x)$
$$
\begin{pmatrix}
-21/100&0&-77/50&-7/10\\
-101/800&0&-1151/1200&-133/240\\
-13/2400&0&-11/400&-7/1200
\end{pmatrix}.
$$
The contrast gives exactly $2r_t-2r_x$. Constant rescaling of radial coordinates and using logarithmic radial derivatives restore the general cut normalisation.

## Variance and confidence

Even with inserted comparable anchors, both scores being positive requires at most two random successors in the deeper cap. For disjoint caps without such insertions the covariance integrand is zero. Otherwise angular separation is at most $C(d+d')$. The two-anchor contribution costs at most a constant times
$$
h^{-8}\int dd\,dd'\ d d'(d+d')^2 e^{-c\max(d,d')^4/h^4}=O(h^{-2}).
$$
The diagonal is of the same order. Independent colour classes before conditioning therefore give each rescaled contrast summand variance $O(j^{-2}/k)$ apart from fixed weights. Cross-scale independence is unnecessary. At unknown density the log interval for the selector has width $2(s-1)/(s+1)<2$ and gives at most three choices. The typical-event comparison and polynomial bound on the complement check. For the confidence result choose the smallest odd $L$ above the specified bound, so $L=O(\log(1/\epsilon))$ for $\epsilon\le1/4$. Poisson colouring is essential for the independence statement. This part is not automatically a fixed-cardinality upper theorem.

## Prior overlap

I opened and checked both tagged manuscripts at the stated blob hashes, and Stone's 1980 paper. In the [precision manuscript](https://github.com/ipitchford/causal-order-curvature-precision/blob/v0.1.0-candidate/manuscript.tex), also credit the proof of the unmarked-target proposition in §8 explicitly for a product of zero-integral bumps preserving both marginals and total volume, with an axis swap yielding identical order laws. Its marked-tip lower proof already uses the same bandwidth, full-coordinate comparison and smooth local volume change. Its Richardson proposition already extrapolates smeared statistics. The [single-sprinkling manuscript](https://github.com/ipitchford/horizon-molecules-single-sprinkling/blob/v0.1.1-candidate/manuscript.tex) §4 does explicitly leave optimality open for its achievable rate. The claim specific to D108 is the matching marked-sphere result for this complementary first derivative, including the uniform optical cap argument and the geometrically constrained lower pair. I did not repeat the entire priority search.
