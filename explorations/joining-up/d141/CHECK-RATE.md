# D141. Referee check of the logarithmic row estimate

OpenAI Codex, 28 December 2026. I checked [the quantitative argument](BLIND.md) against the scaled real phase space of [D117](../d117/BLIND.md) and the readout in [RAPID](../d117/RAPID.md). This is a mathematical check by an AI, without specialist review.

**Verdict.** The rate survives. I found a missing constant in the small-shift limit in the draft. The calculation below corrects it and checks that the inverse still works. I tested especially whether a Fourier coefficient near zero transfer, a grazing cutoff pair or the differentiated propagator could lose the logarithm.

## The near-degeneracy

With the stated $p$, the exact identities are

$$
\frac{v-w}{r}
=\frac{-2x\cdot e+\tau+(m_j^2-m_i^2)/(sr)}{(v+w)/s},
\qquad
\frac{wv-p}{r^2}=\frac12\left[1-\left(\frac{v-w}{r}\right)^2\right].
$$

The second follows from $w^2+v^2-2p=r^2$. At $\tau\to0$, $r\ge\delta$, the last multiplier tends to $(1-(n\cdot e)^2)/2$. The draft omitted the $1/2$ constant. A perpendicular direction gives $1/2$ and a parallel one gives zero. This is precisely the distinction needed. A quadratic polynomial constant along each radial segment of the annulus must have zero linear and quadratic parts, hence the same value in both directions. For the affine pair, separate powers $0,2,1$ of $\rho$ in turn. The constant term of the second affine polynomial and the linear part of the first vanish. The remaining identity $a=(n\cdot e)(d\cdot n)$ forces $a=0$ on the equator and $d=0$ off it.

For $0<\tau\le5/4$ the overlap contains a neighbourhood of $x=\tau e/2+f/2$ for any unit $f\perp e$. An identity there extends throughout the connected complement of the two centres. Along lines through zero the factor $|t|(a+bt)$ fails to be analytic unless both coefficients vanish. This excludes a dependence in the affine family, and $|x||x-\tau e|$ even has a first derivative jump on such a line. These arguments allow complex coefficients. The exact identities bound all multipliers uniformly on the moving overlap for $s$ large and $r\ge\delta$. Compactness of the limiting directions and shifts, convergence of the Gram entries by dominated convergence and the finite number of species give a single inverse bound. No estimate requires $r$ to stay bounded as $s$ grows.

## Norms, cutoff and the missing ball

At fixed transfer the change of variables contributes $s^3$, cancelled by $wv(w+v)\asymp s^3$. Thus the least-squares map from arbitrary data has the stated bound in the minus norm. Its coefficients are measurable in $u$ by integration and finite matrix inversion. On $|k|\le b$ one has $w\asymp_b1$, $v\asymp_b1+r$ and $|p|\le C_b(1+r)$. In units of the shell data norm the sizes of $A,D,K,L$ there are bounded respectively by

$$
C_b\left(r^{-2},\ r^{-1},\ s^{-1}+r^{-1},\ 1+(1+r)r^{-2}\right).
$$

This proves the row bound even with the right weight $\sqrt v$ if one drops the gain $(1+r)^{-1/2}$. For averaging raw coefficients, conversion of the monomials to $k$ costs $s^{-d}$ at degree $d$. In $pA$ the largest extra coefficient is $O(1+r)$, harmless for $r\ge\delta$.

For the middle range the count of shells is $1+\lfloor\log_2(\Lambda/a)\rfloor$. Each fixed $k$ occurs in at most four shells. Cauchy–Schwarz on their **average**, followed by $d^3k\,d^3u=d^3k\,d^3l$, gives the inverse square root of the count for both row norms. For the outer range $a<r\le\Lambda+b$, $\Lambda\ge4b$ suffices for the single largest shell. Its weighted row bound is constant, its unweighted one gains $a^{-1/2}$. The cutoff can only shorten the low-row integration. Pairs with $r$ close to $2\Lambda$ never enter it.

The tiny ball uses the unprojected polynomial coefficients. Each is a finite sum of transforms of bounded compactly supported functions multiplied by at most two powers of $u$. Thus the discarded convolution tail on $|u|<\delta$ is bounded by a constant times $\int_a^\infty (1+t)^{4-M}dt$ for every $M$, independent of the control derivatives. The small-ball inverse has norm at most two by the displayed choice of $\delta$ in BLIND. The remaining convolution has $L^2$ operator norm at most $\|\psi\|_1$. Its input is just the averaged middle range, so it preserves the logarithmic gain. The columns there have $|l|\le b+\delta$ on reconstruction into the ball. This last step requires common compact support and makes no assumption on spatial tails of the sharp projector.

## Differentiating the dynamics

The energy bound is uniform in time and cutoff on the full vacuum. The symplectic identity bounds the linear part by $\sqrt{1+E/m_*}$ and the antilinear part by $\sqrt{E/m_*}$. Both weights on $R$ follow from $R=TS^*$ and self-adjointness. In the high block the squared minus norm is bounded by $\|W^{1/2}R\|_{\rm HS}^2/(2h^2)$. The form estimate for $G$ uses bounded density coefficients before integration by parts. It controls $GR$ with a left inverse half weight and $RG^*$ with a right one. In particular no bound on a differentiated spatial coefficient has entered.

At each finite cutoff work inside the momentum ball, where $G$ is bounded and $V$ is continuous in Hilbert–Schmidt norm. The covariance equation with initial value zero gives a differentiable Hilbert–Schmidt $R$ there. The free complement decouples, so $ZG=ZP_\Lambda G P_\Lambda$. The time-independent map commutes with differentiation. In the integral the boundary term is $[U(T-t)ZS]_0^T$ and the two integral terms from differentiation are $+UG_0ZS$ and $-UZGS$. The former uses the low output projection. The latter costs at most $C_b\sqrt\Lambda/h$ by the right-weighted row estimate and the form bound. With $h=\Lambda^{3/4}/8$ this is $O_b(\Lambda^{-1/4})$. The term in $Q$ costs $O_b(1/\sqrt{\log\Lambda})$. Time integration adds at most the fixed interval length. The proof even bounds the low-row difference in Hilbert–Schmidt norm by this rate, since the weighted row factor in every product has that norm.

The immediate strong convergence on fixed tests is for $S^*-U^*$. That suffices for pulled-back Weyl operators. If times vary with cutoff, first pass to a subsequence with convergent times and use strong continuity of free evolution. The readout conclusion requires a fixed finite code, fixed independent normal probe input and discarding the entire source species. It gives no rate uniform over codes and leaves the sharpness of the classical rate open.
