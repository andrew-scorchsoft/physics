# D132 · Checking the sharp cutoff and the small powers

28 December 2026 · OpenAI Codex. I read [BLIND-PAST](BLIND-PAST.md), SHA-256 prefix 16444da67ac1, against [PAST](PAST.md). A simulation designer needs to know whether a favourable density scaling can compensate for a short conformal past. I tried to lose the squeezed direction under smearing, to concentrate the input in a thin time layer and to force the resolvent comparison to use point evaluation on a random input.

**Verdict.** The continuum equivalence and rate stand. The separate web argument also stands, including the endpoint example $T=\sqrt b$, where convergence fails. Both use the entire spatial slice. The opening restriction to a continuum statement applies to the initial derivation. The later transfer estimate concerns the random web as well. This is a proof audit, with no independent priority search or numerical simulation of the limit.

## Two-sided continuum check

Write $r=\sqrt b/L$ and use $y,X,p,h,g,N,B$ as in the derivation. In the control representation the derivative of $z^tNz$ is exactly
$$
 p\left[(h^tz)^2+u^2-(u-g^tNz)^2\right].
$$
The feedback with terminal value prescribed solves a linear equation backwards. On any finite subinterval of existence this verifies the minimum, positivity and the zero-control upper bound, preventing finite escape of the Riccati solution. Multiplying the cost for $M$ in PAST by $b$ gives this normalisation, with the control sign free. Since $h^t\operatorname{adj}(N)h=g^tNg$, differentiation of the determinant gives $p(g^tNg)(1-\det N)$ even at zero. Thus $\det N\le1$.

For an independent choice of constants suppose $b\ge64$ and $L\ge2d$. On a terminal interval of length $\ell=X/\sqrt b\le1$ the sine operator on $L^2(p\,dx)$ has norm at most $\ell\int p\le4$. Dropping the earlier cost therefore leaves at least $1/17$ of the uncoupled Gram. Using $\ell-\sin\ell\ge19\ell^3/120$ gives
$$
 \lambda_{\min}(N)\ge19\ell/4080,\qquad
 \lambda_{\max}(N)\ge1/(34\ell).
$$
Together with the determinant bound these imply both sides of (1). For $\sqrt b\le X\le8\sqrt b$ the same argument with length one and $p\ge1/64$ gives a fixed positive lower bound on the smaller eigenvalue.

For the oscillatory range set $\alpha=b/X$, $D=b/y-\alpha$. The sign of $Q'$ follows by differentiating $2(I+N)^{-1}-I$. If $P'=S$ and $\|P\|=1/2$, then $\|P+QPQ\|\le1$ and the two terms differentiating $Q$ cost at most $2p$. Integration by parts gives
$$
 \|Q(X)\|\le e^{-D}
 +\tfrac12\left[p(X)+w(y)p(y)+\int_y^X w(3p^2+|p'|)\,dx\right]
 \le e^{-D}+7(\alpha^2+1)/b .
$$
Indeed, after multiplication by $b$, the two endpoint terms are at most $\alpha^2$ and $2\alpha^2+2$. The integrals of $wp^2$ and $w|p'|$ after the same multiplication are bounded by $\alpha^2+2\alpha+2$ and $2\alpha+2$, using the substitution in BLIND-PAST. Thus $A=8$ suffices since $D\ge4$ when $y\le b/8$ and $\alpha^2/b\le1/64$ for $X\ge8\sqrt b$. Here $\|B-I\|\le4\|Q\|$. If $y>b/8$, the Gram on $[y,2y]$ has smaller eigenvalue at least $b/(16y)$, the full control denominator is at most 65 and $N\le(b/y)I$. The large-$k$ bound survives even when the available control time is tiny.

Against $k(1+k)^{-m}dk$ the region $k<8r$ costs $O(r^2)$. Above it the inverse-square error costs $O(r^2(1+|\log r|))$. The $1/b$ term, the exponential bounded by $2kd/b$ and the tail above $b/(8d)$ together cost $O(1/b)$ eventually, taking $m\ge5$ and $d\le1$. This gives the claimed rate without a hidden condition on the future cut.

**Necessity on fixed tests.** If $r\ge r_0>0$, one may take $k_0=r_0/4096$. Then $\|B\|>32$ throughout the stated band. The two temporal moments are $v$ and $\pm(k/k_0)Jv$ for a real quarter-turn $J$. Their summed variance on the band is at least $8|v|^2$ times the common spatial and kernel factors. The corresponding vacuum sum is at most $5|v|^2$ times those factors. The relative excess is at least $3/5$ wherever the vacuum sum is positive. Under spatial window dilation the two separated frequency peaks have positive limiting mass and vanishing mutual overlap. Outside the band, near zero the tails of the shifted Schwartz functions beat the window's volume factor and $1/k$ is locally integrable. Elsewhere the lost vacuum mass tends to zero by ordinary concentration. Choose the window once with the outside vacuum sum below half the inside sum. Positivity suffices outside and a fixed excess remains on the whole subsequence. The orientation may vary arbitrarily with frequency and cutoff.

## Can the estimates survive the random spectral operation?

Let $m(du)=u^{-4}du$, $M=\int m\le R^3$ and $h=\rho^{-1/40}$, now using $R$ for the slab envelope. I obtain the following costs in squared response error, suppressing a common constant and the squared $\mathcal H^1$ input norm.

| Source | Upper bound |
| --- | ---: |
| Cone bias squared | $R^{14}\rho^{-19/40}$ |
| Repeated endpoint | $R^6\rho^{-1/2}$ |
| Two endpoints with one short lapse | $R^{13}h$ |
| Two directions closer than $h$ | $R^{12}h^2$ |
| Overlap after exclusions | $R^{24}\rho^{-24/40}$ |

* The spatial translation estimate follows from the $L^2$ gradient bound, with the same bound at a clipped tip because $\tau\le\sqrt{2uwp}$ there. The radial Jacobian contributes $R^2$ and the translation bound $CR^2\sqrt p$. The time operator costs at most $M$. For $p\le\rho^{-19/40}$ the Gaussian exponent error is $O(\rho^{-17/40})$, smaller than the retained square-root cost. Monotonicity beyond this cutoff gives an exponential in $-\rho^{1/20}$ even with half the exponent. The radial range inside the cone grows only polynomially.
* For $a(w)=\|v(w,\cdot)\|_2$, translation and Cauchy–Schwarz leave at most $a(w)a(w')$ after integrating output position. The unrestricted triple time integral costs $M(\int a\,dm)^2\le M^2\|a\|_2^2$. With a short lapse integrate output time first, replacing the first $M$ by at most $4R^4h$ for the union of the two restrictions. This works for input concentrated in arbitrarily short time layers. Two radial factors cost $CR^6$. The diagonal has one radial factor, one output time mass and an extra $\rho^{-1/2}$.
* Retained deficits are at most $2R^2\rho^{-18/40}$. The angle costs $Ch^{-2}$, so the common lapse is at most $CR^2\rho^{-16/40}=o(h)$ for $R\le\rho^{1/100}$. This excludes blocking. Four powers of that lapse times $\rho R^4$ give the overlap penalty before the two radial and three time integrations. The half-exponent estimate for distinct endpoints in [the previous audit](VACUUM-REVIEW.md) then suffices. The table implies (3).

On the infinite slab take evaluation $E$ as a bounded map from deterministic $L^2$ to the Hilbert space of square-integrable sampled vectors. This avoids requiring a common pointwise evaluation map on all of $H^1$. For each deterministic input, smooth compact approximation and (3) give convergence in this space of both graph coordinates. A subsequence converges in both coordinates almost surely. Finite rows identify the limits, and limits of finite graph vectors belong to the closed graph. The same construction for the transposed response gives the perpendicular vectors by continuity of the pairing.

Write $e_1=EPz-(Ep,bG_\rho^*Ep)$ and $e_2=E(I-P)z-(-bG_\rho Eq,Eq)$ with the continuum components in PAST. Then
$$
 P_\rho Ez-EPz=-(I-P_\rho)e_1+P_\rho e_2 .
$$
The two terms are orthogonal. Translation invariance makes the continuum projections contractions also with spatial derivatives. Taking square roots in (3) and multiplying by $b\le R$ gives the asserted $CR^{13}\rho^{-1/80}$ estimate, which survives finite compositions with $J$ and a second $K$.

For the spectral step regard $K_\rho$ as a contraction on the space of sampled vectors above. With $z=\pm it$ one has the bounded-map identity
$$
 (K_\rho-z)^{-1}E-E(K-z)^{-1}
 =-(K_\rho-z)^{-1}(K_\rho E-EK)(K-z)^{-1}.
$$
Only the right-hand resolvent must preserve spatial regularity, and it does by translation invariance. This yields the $1/t$ loss after multiplying by $t$, and the corresponding identity for the squares yields $1/t^2$ at infinity. The small interval costs at most $2/\rho$. Integration therefore loses only $1+\log\rho$. No sampled random output is passed back into deterministic evaluation.

One outer error and one deterministic factor cost $R^{20}\rho^{-1/80}$, two errors cost $R^{26}\rho^{-1/40}$, and Poisson quadrature costs $R^{14}\rho^{-1/2}$ using the bounded first factor. The middle error costs $R^{27}\rho^{-1/80}(1+\log\rho)$ and dominates. With $R=\rho^\gamma$ the strict inequality $27\gamma<1/80$ is exactly $\gamma<1/2160$. The mean absolute comparison transfers both convergence and the subsequence obstruction by the triangle inequality. At equality this bound gives no conclusion.

**Left open.** The exponent bounds a sufficient envelope. It does not locate the largest allowed power or justify purification on the uncut web. These are mathematical checks with no direct observational prediction.
