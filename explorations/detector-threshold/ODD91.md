# What the leading segment average misses

D91 · 27 December 2026 · Working proof for the G21 cubes · [Search](PRIOR91.md)

Take the six-layer inverse, pulses, logarithmic band and fixed real smooth transverse gains of [BULK](BULK.md). The intensity is $\rho(1+bG/X)$ for fixed $b$ and smooth real $G$. In lab window units require $G$ supported in time strictly inside $(1/2,R-1/2)$ and
$$
 G(R-t,R-x,\zeta)=-G(t,x,\zeta),\qquad \zeta=(y,z).
$$
Only the identity on the hull matters. Put
$$
 P_\zeta(a)=(-1/2+(R+1)a,1/2+(R-1)a,\zeta),\qquad
 J(\zeta)=\int_0^1 (a-1/2)G(P_\zeta(a))\,da .
$$
Every unweighted segment average vanishes by reversal. Let $S_b(f)$ be the reading with ordinary source and receiver gain $f$, and $\sigma_0^2$ the actual homogeneous variance with both gains one. Write $d\nu=p^4\,d^2\zeta/\int p^4$.

**Result (the part that changes sign).** With $C_b(f,h)=\operatorname{Cov}(S_b(f),S_b(h))$,
$$
 \lim_{T\to\infty}\frac{X}{\sigma_0^2}\big[C_b(f,h)-C_{-b}(f,h)\big]
 = bR\int \nabla(fh)\cdot\nabla J\,d\nu .                         \tag{1}
$$
Gradients are transverse in window units. For gain one the whole scalar distribution agrees exactly for the two signs at every admissible finite density. Equation (1) compares population covariances. It does not determine the even correction to a single variance, an error rate for the Gaussian approximation or the success probability of a one-sample classifier.

For example let $\psi$ be smooth, symmetric about $R/2$, of integral one and compactly supported in the gap. Take $G=\psi'(t)Q(\zeta)$, $Q=4(z^2-y^2)$. Then $J=-Q/(R+1)^2$. For the ordinary reading and the signed gain $Q$ the right hand side is
$$
 -\frac{64bR}{(R+1)^2}\int (y^2+z^2)\,d\nu ,
$$
strictly negative for positive $b$. Swapping the axes shows $C_{-b}(1,Q)=-C_b(1,Q)$ exactly, so this gives the individual covariance as well, with a factor of one half. Longitudinal moments of transverse gradients occur in other propagation models, as detailed in [PRIOR91](PRIOR91.md).

## 1. Reverse first

Write $V_b(u,v)$ for the variance with transverse factors $u$ at source and $v$ at receiver. Under the lab reflection $\mathcal I(t,x,\zeta)=(R-t,R-x,\zeta)$ all orders reverse, and every open interval keeps its count. Thus the strictly triangular edge matrix is transposed up to relabelling, and so is the inverse of identity minus that matrix. The two pulses correspond exactly. The sample with parameter $b$ becomes a sample with parameter $-b$. This proves equality of the laws with gains interchanged, hence the scalar assertion, and
$$
 V_b(1,f)-V_{-b}(1,f)=
 \frac12\left[(V_b(1,f)-V_b(f,1))-(V_{-b}(1,f)-V_{-b}(f,1))\right]. \tag{2}
$$
We prove (1) for $h=f$ using (2), then polarise. Both subtractions matter. They remove the unchanged paths and supply a small difference at the endpoints before any approximate profile is used.

## 2. Retain the complete end operations

Use [RESPONSE §§2–3](RESPONSE.md), in particular $s=b/X$, $D=2\sqrt R$, $\gamma=D\lambda_*$ and the reduced variance scale $V_0$ there. The first reduction in (4) there, before the comparison with the surrogate, has relative root mean square error smaller than $X^{-N}$ for every fixed $N$. Its absolute bound is a polynomial in $X$ times $L^{-1}+e^{\lambda_L DX}L^{-2}$. Divide by [LOCATION (1)](LOCATION.md), using $X\asymp\log L$, $\lambda_L-\lambda_*=O(X^{-2})$, $\gamma X\gtrsim\log L$ and $I(a_i,X)=L^{-o(1)}$. The same proof allows the gain at either end by reversal, and smooth $G$ by BULK. The leading variances are bounded in units of $\sigma_0^2$, so Cauchy–Schwarz gives the same negligible error for normalised variance. The $o(1)$ comparison of the two random integrals would be insufficient here.

In RESPONSE (5) take $k=0$, the first two marks $z,x=z+y$ and last two $p'=q-y',q$ in boosted smearing units. Put $B_X=(\log X)^3$. Restrict $x^0$ and $DT-p'^0$ to at most $LB_X$. This loses less than any inverse power of $X$ on the relative scale. Halve the damping at the discarded end. The kernel has common exponential damping from time zero to the inner mark, or backwards from $DT$. One gains $\exp(-cB_X)$ on the tail. The half-damped norms of [COLUMNS §4](COLUMNS.md) lose at most $\exp(O(\log^2 X))$ compared with the original face mass. The unrestricted order sum costs only a polynomial in $X$ as in RESPONSE §3.

Each causal contribution up to $x$ now uses only vertices within $O(LB_X)$ of the extreme longitudinal corner, because boosted time from that corner is a positive linear combination of both inward face distances and elapsed time bounds causal travel. Likewise backwards at the receiver. Both ends are therefore homogeneous, including the end count terms and all mark densities outside the central product. The projected target $(u,v)=(p'-x)_\parallel/L$ obeys $u=DX+O(B_X),\ v=O(B_X)$. Write $\zeta=z_\perp/T$.

Let $A_f,B_f$ be the exact homogeneous end kernels with gain $f$, and $A,B$ those with gain one. On the restricted ends
$$
 N(A_f-f(\zeta)A)+N(B_f-f(q_\perp/T)B)
 \le C (B_X/X)\,LT\sqrt{M_L},                                  \tag{3}
$$
with $N$ as in LOCATION at each end. Extend gains smoothly with bounded derivatives. Partition the transverse mark plane into squares of side $LB_X$. For a mark in one square, only input in its fixed enlargement can contribute by causality. Subtract the value of $f$ at the centre, on both input and output. Each difference costs $C B_X/X$. The homogeneous endpoint map from tilted input to its two-mark kernel has $L^2$ operator norm $O(L)$ by $\|P\|=O(L^2)$, the $L^{-2}$ field factor, the visit column bound and the unweighted one-count bound of COLUMNS. Restricting the input to the enlarged square is allowed in this estimate. Sum the squares with bounded overlap and use the input norm $O(T\sqrt{M_L})$. Each exact or simply multiplied end separately has $N+T N_\perp=O(LT\sqrt{M_L})$. No small supremum estimate in (3) is needed.

## 3. A weighted version of the projected bound

Write $j$ for the number of central steps. As in RESPONSE §3 keep $c_2X\le j\le C_2X$ with at most $j/2$ changes. The discarded terms are exponentially small. For a placement of $r$ changes there are $d=j-r$ ordinary steps. By [COLUMNS (4)](COLUMNS.md), in the actual square the step density is
$$
 a+sG(\text{start})g+E,\qquad a=L^{-2}\mathcal R^2,\quad g=g_0 .
$$
Here $G$ uses lab window coordinates, $g$ is signed, spatially radial and has mass tending to $1/2$. Radiality follows from the constant-density derivative. The displacement majorants for $g$ and $E$, also with an exponential time weight in $L$ units, have masses $O(1)$ and $O(X^{-2})$. Take suprema in starting positions inside the bounds as in COLUMNS. One can choose the smooth extension of $G$ on all lab space to respect reversal by antisymmetrising, retaining compact support, the gap and bounded derivatives.

Measure increments in $L$ units. Let $M$ be the maximum norm of the centred partial sums of the ordinary list, subtracting drift $(\mu_L,0,0,0)$ per ordinary step, and $K=r+$ the sum of norms of changed increments. In the order-summed bound RESPONSE (8), with endpoints integrated as there, insertion of
$$
                 (M+K+B_X)^k,\quad 0\le k\le4,
$$
costs at most an extra $C_k(1+r)^k X^{k/2}$, enlarging the fixed exponential constant in $C^r/r!$ if necessary. An $E$ in place of a linear change gains $1/X$. These estimates apply also to a product of different end kernels using Cauchy–Schwarz, with either end in $N$ and the other in $N_\perp$.

Indeed at a fixed shifted target in the time and axial projection the density of the ordinary sum weighted by $M^{2k}$ is at most $C_k d^{k-1}$. Split into two nearly equal lists. Bound $M$ by the sum of their maxima relative to their own starts. Each list has maximal moment $O_k(d^k)$ by the martingale maximal inequality and bounded step moments (expand even powers of centred sums). The other has projected density at most $C/d$. For $k=0$ use this last bound directly. Cauchy–Schwarz against the unweighted density [CENTRE (6)](CENTRE.md) now gives $C_k d^{k/2-1}$ times the same time-deviation exponential with half the exponent. Its order sum is $O_k(X^{k/2-1/2})$ uniformly under the shift. The factors $(1+K)^k$ use the changed-step exponential moments. Sum placements by $\binom{j}{r}\le(C_2X)^r/r!$ and include their masses. This proves the assertion with the same $L^{-2}$ conversion of projected density as before. Taking the supremum at one end allows integration over the other transverse variable. The estimate is uniform for all placements, even if the starts in their actual integrand depend on the whole preceding path.

For cancellations below one may integrate in the following order. Fix the longitudinal endpoint coordinates, the two end displacements and the source transverse coordinate. Pool the ordinary increments and the changed increments in separate lists, preserving order within each. Impose the projected target by convolution. The receiver transverse coordinate is fixed by the **sum** of the two lists and the end displacements. Hence all end factors are independent of the placement. After removing the position-dependent multipliers all placements with the same lists have the same displacement measure. No conditioning on a null-probability event is needed.

## 4. Two cancellations before taking a limit

Put $Z=M+K+B_X$, $a_i=(i-1)/j$, and $F_i=G(P_\zeta(a_i))$. Uniformly for every placement, the starting point of step $i$ differs from $P_\zeta(a_i)$ by $O(Z/X)$ in lab units. In fact $|d\mu_L-DX|\le C Z$ by the terminal constraint, at most $r$ drifts are omitted and the boost is fixed. The two transverse endpoints differ by at most $C Z/X$. Crucially
$$
 \sum_{i=1}^j F_i=O(1),\qquad \sum_{i=1}^j\nabla_\zeta F_i=O(1)    \tag{4}
$$
by uniform Riemann bounds and vanishing segment integrals. For $r\ge1$, summing $\prod_{i\in I}F_i$ over $r$-subsets $I$ gives at most $C^r(1+r)^2 j^{r-1}/r!$ in absolute value. Compare with $(\sum F_i)^r/r!$, excluding repeated indices by a union bound.

First replace the gains as in (3) in (2). The unchanged term cancels between signs. Terms containing an $E$ already gain $1/X$. In every all-linear term replace each $G$ by $F_i$ for this error estimate. The difference costs at most $C^r r Z/X$ by telescoping and §3. For the replaced product the placement bound from (4) gains $1/j$, since the end error itself is independent of placement. Thus the cost in units of $V_0$ of committing (3) is at most
$$
 C(B_X/X)(X^{-1/2}+X^{-1})=o(X^{-1}).
$$
In each mixed product use $N$ for the one erroneous end and $N_\perp$ for the other, telescoping one end at a time.

The entire endpoint difference is now $A^2 B^2$ times
$$
 D_f=f(q_\perp/T)^2-f(\zeta)^2=O(Z/X).
$$
Thus all terms containing an $E$ cost $O(X^{-3/2})$ in relative units. The remaining terms in the half-difference in (2) have **odd** $r$, with coefficient $(b/X)^r$. The constant product of the $F_i$ contributes $O(X^{-3/2})$ by (4) and the placement independence of $D_f$.

Expand the product of the $G$ factors to first order at the points $P_\zeta(a_i)$. The remainder costs at most $C^r(1+r)^2 Z^2/X^2$, by Taylor along the simultaneous interpolation and bounded derivatives. After multiplication by $D_f$ this is negligible by §3. In the linear term use
$$
 D_f=\nabla(f^2)(\zeta)\cdot Y_j/X+O(B_X/X+Z^2/X^2)
$$
where $Y_i$ is the transverse partial sum of all central increments in $L$ units through step $i$. The error times the linear term is $o(1/X)$ after integration. The same bound permits dropping the initial end displacement $y_\perp/T$ from each linear transverse deviation. These estimates sum absolutely over $r$ since every fixed polynomial times $C^r/r!$ is summable.

## 5. The surviving transverse term

At this point the integrand has two small factors and is $O(1/X)$ in the relative estimate. Only now apply [PROFILE (1)](PROFILE.md) and LOCATION to replace $A,B$ by the constant multiples of the tilted pulses times $\chi_L$ in their end displacements. The error is $o(1/X)$ by the weighted estimate and Cauchy–Schwarz. Keep the end restriction until after this replacement. In the receiver pulse replace $p(q_\perp/T)^2$ by $p(\zeta)^2$ at cost $O(Z/X)$ extra by bounded derivatives. For this difference one can integrate directly using the compact support of $p(\zeta)$ and the two squared longitudinal pulses. All weights now depend on the central transverse increments only through the explicit linear factors. The displacement product is invariant under flipping either transverse coordinate of any one step. Consequently the linear deviations of lab time and axial position give zero when paired with $Y_j$. The remaining factor, before the common displacement integration and $(b/X)^r$, is
$$
 \frac1{X^2}\sum_{|I|=r}\sum_{i\in I}
 \big[\nabla(f^2)(\zeta)\cdot Y_j\big]
 \big[\nabla F_i\cdot Y_{i-1}\big]\prod_{\ell\in I\setminus\{i\}} F_\ell .       \tag{5}
$$

For a given placement, the projected integral of $Y_{j,\alpha}Y_{i-1,\beta}$ vanishes unless $\alpha=\beta$. Only equal step indices survive. Write $D_a$ for the projected convolution of the pooled lists with one ordinary step weighted by the square of a transverse component, and $D_g$ for the analogous weighting of one changed step. By permutation within lists and spatial symmetry the answer for matching components is
$$
 (i-1-r_i) D_a + r_i D_g,\qquad r_i=\#\{\ell\in I:\ell<i\}.
$$
Neither density depends on the placement. Each has the same order-summed estimate as the unweighted convolution since the single weighted step can be reserved as an extra insertion, with bounded moments and at least $d-1$ ordinary steps left. Hence $r_i(D_g-D_a)$ costs only $O(X^{-2})$ in (5) after normalisation and summation. For fixed $r>1$ the remaining placement sum with weight $a_i$ has vector factor
$$
 \sum_{|I|=r}\sum_{i\in I} a_i\nabla F_i
                    \prod_{\ell\in I\setminus\{i\}} F_\ell
 =
 \frac{(\sum_i a_i\nabla F_i)(\sum_i F_i)^{r-1}}{(r-1)!}
 + O_r(j^{r-1})=O_r(j^{r-1}).
$$
Repeated indices account for the error. This loses one power of $j$ from the naive bound and leaves $o(1/X)$. The absolute bounds in §§3–4 justify taking fixed-$r$ limits before summing.

For $r=1$, $j^{-1}\sum_i a_i\nabla F_i\to\nabla J$ uniformly by (4). The scalar multiplier of the projected density $D_a$ in (5), including the insertion coefficient, is $b j^2/X^3$ times this averaged gradient paired with $\nabla(f^2)$. In the central range $j/X\to\gamma$. In [CENTRE (5)](CENTRE.md) reserve the signed step and one weighted ordinary step. Truncate their lengths at a fixed large constant in $L$ units. Bounded shifts of the projected target preserve the same leading density by the sequential limit there. The tails are uniformly small by the weighted exponential moments and the order-summed bound. The orders outside $|d-u/\mu_L|\le H\sqrt X$ are negligible as $H\to\infty$ by CENTRE (6) after the truncation. Thus relative to the homogeneous leading term the two reserved steps give simply
$$
 \left(\int g\right)\left(\int (w_\alpha/L)^2 a(w)\,d^4w\right)
 \ \longrightarrow\ \tfrac12\nu_{\rm step},\qquad
 \nu_{\rm step}=\frac1{2\lambda_*^2}.
$$
The latter is the spatial component variance in CENTRE, with uniform integrability from the exponential time bound. The two longitudinal pulse masses and the squared end displacement masses give the same factors as in RESPONSE §4. The restriction at $LB_X$ can be removed in these normalising masses by the half-damping tail bound for the tilted pulse and the exponential tail of $\chi_L$. The transverse weight is $p^4$.

Dividing by the homogeneous variance therefore yields the coefficient
$b\gamma^2\nu_{\rm step}/2=bD^2/4=bR$ in (1). Only a relative $o(1)$ estimate on the homogeneous variance is needed at this last step. Polarisation completes the proof.

## Limits and checks

A separate derivation using actual interpolated lab time recovered the same sign and factor for separable antisymmetric profiles. The argument above allows axial dependence too. It uses the existing G21 estimates for the fixed inverse. No external specialist has verified them. An even time profile of zero integral need not obey the reversal identity used here. The size of the even response, the first term if the right hand side also vanishes and the replication cost for estimating a small covariance remain separate questions.

## Identification from several gains

If $b\ne0$ is known, all the ordinary-to-weighted contrasts in (1) determine $J$ up to a constant on the open transverse square. Indeed if two moment functions give the same contrasts, take $f=1$ and $h$ equal to the difference of the two moment functions. The integral of its squared gradient is zero and the weight is positive in the interior. Conversely a constant is invisible. This is identifiability from the family of population limits. It does not give a stable inversion procedure with finitely many measurements.

[check_odd91.py](check_odd91.py) tests transposition with rational arithmetic on 40 dyadic configurations and symmetric rational test pulses. With the actual smooth transverse weight, direct quadrature and integration by parts give the same coefficient $-0.1901389157\,b$ in (1) for $R=4$, $f=1,h=Q$ and the unit-integral example above.
