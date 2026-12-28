# D132 · An independent cutoff test

OpenAI Codex. I derived the following from [G33 v3](../../papers/gravity/gravity-33/manuscript.tex), D132 and [the old mode calculation](../no-shared-vacuum/referee-3/continuum.py) before reading the other solutions. The [search](VACUUM-PRIOR.md) covers the background. This is a continuum statement only. It tells a numerical calculation how far into the past the slab has to extend as the auxiliary scale grows.

**Test for failure.** The observable is a covariance on fixed compact smooth tests. A bad mode alone does not disprove convergence, since the squeezed direction could rotate through the Fourier integral. Try to force two compact tests to see both directions of a whole band.

**PROVED below, pending independent review.** Fix unit de Sitter radius, the entire flat spatial slice at each time, conformal time between $-L$ and $-d$, and let $b=\rho/(2a)\to\infty$, $L\to\infty$, $d\to0$. For the continuum retarded prescription the purified covariances converge to the conformal vacuum on all smooth compact tests **if and only if**
$$
r=\sqrt b/L\longrightarrow0.
$$
There is no further rate condition on $d$. When $r$ is small the error for a fixed pair of tests is at most $C_{f,g}[r^2(1+|\log r|)+1/b]$. These bounds concern a moving sequence of finite time intervals. They do not exchange purification with the random limit.

## A mode and its two bounds

Write $y=kd$, $X=kL$, $k=|\mathbf k|>0$, $h=(\cos x,\sin x)^t$, $g=(-\sin x,\cos x)^t$, $p=b/x^2$. Normalise the old Riccati matrix by $N=bM$ so that
$$
N'=p(hh^t-Ngg^tN),\qquad N(y)=0,\qquad
B=\sqrt{\det N(X)}\,N(X)^{-1}.
$$
Here $B$ is the symmetric covariance matrix relative to the usual factor $1/(2k)$. The ordinary vacuum gives $I$. Indeed the two real mode functions are $|\eta|h(k|\eta|)$, their measure in the Gram integral is $k\,dx/x^2$, and the retarded integral for the rescaled field is $\pm\int_x^X\sin(t-x)u(t)\,dt/t^2$. The scalar factor $k$ drops out on normalising the inverse Gram matrix. In rank two the whitened skew matrix has absolute value equal to its single singular value times $I$ on its range. Undoing the whitening therefore gives exactly the normalised inverse Gram above.

For a direct check, $v^tN(X)v$ is the minimum of
$$
\int_y^X p[(h^tz)^2+u^2]\,dx,
\qquad z'=pgu,\qquad z(X)=v.
$$
Differentiate $z^tNz$ and complete the square in $u$. The optimum takes $u=g^tNz$. This also proves positivity and the upper bound $N(X)\le\int_y^X phh^t$ by setting $u=0$, keeping the local Riccati solution finite. The state elimination gives the inverse Gram prescription since $h(x)^tg(t)=\sin(x-t)$ and minimising $\|Hv-Ku\|^2+\|u\|^2$ gives $H^*(I+KK^*)^{-1}H$. The determinant satisfies
$$
(\det N)'=p(g^tNg)(1-\det N),
$$
so $\det N\le1$.

**Short end interval.** Restrict the cost to any terminal interval $J=[X-\ell,X]$ within the slab. There
$$
N(X)\ge\frac{\int_J phh^t}{1+[\min(1,\ell)\int_Jp]^2}.
$$
The restriction discards a nonnegative cost. On $L^2(J,p\,dx)$ the triangular sine integral has norm bounded by $\min(1,\ell)\int_Jp$ by Cauchy–Schwarz. This argument works on the full interval too. On $J$ the two eigenvalues of $\int_Jhh^t$ are $(\ell\pm|\sin\ell|)/2$.

If $X\le\sqrt b$, take $\ell=X/\sqrt b\le1$. For large $b$ and $d/L\le1/2$ this fits, and $p$ is between $1/\ell^2$ and $4/\ell^2$. Consequently $\lambda_{min}(N)\ge c\ell$ and $\lambda_{max}(N)\ge c/\ell$. Since $\det N\le1$,
$$
c\,r/k\le\|B\|=\lambda_{max}(N)/\sqrt{\det N}
=\sqrt{\det N}/\lambda_{min}(N)\le C\,r/k. \tag{1}
$$

**Oscillating modes.** The Cayley transform $Q=(I-N)(I+N)^{-1}$ has norm at most one and obeys
$$
Q'=-pQ-\tfrac12p(S+QSQ),\qquad S=hh^t-gg^t.
$$
Integrate with factor $w(x)=\exp[-b(1/x-1/X)]$. A primitive $P$ of $S$ has norm $1/2$ (the entries oscillate at frequency two). Integrate $wp(S+QSQ)$ by parts using $P+QPQ$, $w'=pw$ and $\|Q'\|\le2p$. The bound for the resulting terms is a constant times
$$
p(X)+w(y)p(y)+\int_y^X w(p^2+|p'|)\,dx
\le C\left(\frac b{X^2}+\frac1b\right).
$$
Indeed with $t=b(1/x-1/X)$, $p=(b/X+t)^2/b$, $|p'|/p=2(b/X+t)/b$ and $wp\,dx=-e^{-t}dt$. Thus
$$
\|Q(X)\|\le e^{-b(1/y-1/X)}+C[(r/k)^2+1/b]. \tag{2}
$$

For $X\ge A\sqrt b$, $y\le b/A$ and a sufficiently large fixed $A$, the right side is below $1/2$ for large $b$. Here $\|B-I\|\le C\|Q\|$ by the eigenvalue formula. For $\sqrt b\le X\le A\sqrt b$, use the short interval bound with $\ell=1$ to get $\|B\|\le C_A$. Finally if $y>b/A$, the full integral has weight $\int_y^Xp\le A$ and $X\ge2y$. On $[y,2y]$ its Gram matrix has both eigenvalues at least $c b/y$, by the unweighted formula above, while the full upper bound is $b/y$. Hence $\|B\|\le C_A$ here too.

## From modes to compact tests

For each test the two-component vector is the integral of $h(k s)\widehat f(-s,\mathbf k)s^{-3}\,ds$, $s=|\eta|$, over the support. Its norm is bounded by $C_m(1+k)^{-m}$ for every $m$. The imaginary parts agree. The symmetric difference is bounded by the radial integral of $C_m k(1+k)^{-m}\|B-I\|$. Below $Ar$ equations (1) and the bounded transition region cost $O(r^2)$. Above $Ar$ the algebraic terms of (2) cost $O(r^2(1+|\log r|)+1/b)$. The exponential costs $O(d/b)$ since $e^{-b/(2kd)}\le2kd/b$, and the tail $k>b/(Ad)$ costs $O((d/b)^2)$ or less. This proves sufficiency and the stated rate.

Conversely, suppose $r\ge r_0>0$ on a subsequence. Choose $k_0>0$ so small that (1) forces $\|B\|>32$ throughout the band $k_0/2<k<2k_0$. Take two time profiles $s^3 q(s)$ and $s^3 q'(s)/k_0$ for a fixed real smooth compact bump in $s>0$ with nonzero Fourier transform at $k_0$. The second vector is a quarter-turn of the first times $k/k_0$ up to sign, by integration by parts. Thus on the band their combined quadratic form is at least $\operatorname{tr}(B)/4$ times the squared norm of the first vector, while the vacuum gives at most five times that norm. Use the same spatial window for both, $R^{-3/2}\psi(\mathbf x/R)\cos(k_0 x_1)$ with $\psi$ a nonzero real smooth compact bump. As $R$ increases its Fourier power concentrates at $\pm k_0\mathbf e_1$. The vacuum contribution outside the band tends to zero by rapid decay of $\widehat\psi$ and local integrability of $1/k$. The in-band vacuum sum has a positive limit. Fix one sufficiently large $R$ once and for all. Positivity outside the band then leaves a fixed positive excess on the subsequence for the sum of the two tests. This proves necessity without supposing a fixed orientation of the squeezed direction.

## Comparison after the blind derivation

I then read [PAST](PAST.md) (SHA-256 prefix 0eed3d84d508) and [VACUUM-REVIEW](VACUUM-REVIEW.md) (3cb93bfcfbaf). My $L,d,B$ are their $T,\epsilon,S$. Their Cayley calculation agrees, including the sign after reversing the independent variable. Their terminal Gram proof checks out. The inverse solves the same Riccati equation with $h,g$ exchanged. Under determinant-one diagonal congruence the swapped control vector is the quarter-turn of the observation vector even at the limiting angle. When their $s<1$ the half-interval argument is needed as stated, since the speed ratio on a full unit interval need not stay bounded. My short-interval argument uses the determinant equation to avoid inverse evolution altogether.

The bad-cutoff annulus argument in PAST is valid for its vanishing $T/\sqrt b$. The two profiles above settle the remaining borderline case of bounded positive $T/\sqrt b$, and subsequences. The argument also gives a rate on the good side. These additions have not been independently checked here.

I checked the response and projection argument for a moving slab. The difference of joint and independent link probabilities really does admit the half-exponent bound, including endpoint blocking. The factor $2-|n+n'|$ costs two powers of the angular cutoff. The Bernstein and geometric series errors are compatible because $C_1-C_0>K$ in the notation of PAST. The graph proof uses deterministic evaluations only, so no operator norm bound for the web is implicit. The extra positive form in VACUUM-REVIEW is necessary to justify mixedness by that argument. Subtracting it leaves a positive two-point function with the original antisymmetric part, and a switching coordinate gives nonzero classical variance. The conclusion concerns the quasifree state formed from the averaged covariance.

## A shorter transfer estimate for possible power laws

**Separate follow-up, written after the comparison. This argument has not had independent review.** The slab is spatially infinite, which allows translation estimates in place of geometric expansions. I give the details because a power law is more useful for testing than a double logarithm. The constants below are deliberately coarse.

Put $R\ge2$, $1/R\le\epsilon<T\le R$, $1\le b\le R$ and write $\mathcal H^1=L^2([\epsilon,T],u^{-4}du;H^1(\mathbb R^3))$. In the notation of PAST, I obtain a bound uniform over deterministic $v$.
$$
 \mathbb E\|G_\rho^{(*)}Ev-EG^{(*)}v\|_\rho^2
 \le C R^{24}\rho^{-1/40}\|v\|_{\mathcal H^1}^2. \tag{3}
$$
Here and below take $R\le\rho^{1/100}$. Constants $C$ may change from line to line.

* First take smooth compact $v$. At a fixed output time $u$ integrate the conditional estimates of PAST over **all output positions** $z$ before integrating over $u$. Translation is an isometry in $L^2_z$. Thus the $L^2_z$ norm of the bias integrand replacing $r v(w,z+rn)$ by $\tau v(w,z+\tau n)$ is at most $(1+\tau)\sqrt{2uwp}\,\|v(w,\cdot)\|_{H^1}$, including the clipped tip. Here $w$ is input time and $p$ the radial variable of PAST. The other bias errors use just $\tau\|v(w,\cdot)\|_2$. Integrate by Minkowski and Cauchy–Schwarz in time. The total time measure is at most $R^3$, all factors $u,w,\tau$ are bounded by $R$, and the Gaussian errors are unchanged. The Jacobian factor $uw$ costs $R^2$, the displayed translation bound costs $CR^2\sqrt p$ apart from the input norm, and the two time integrations cost $R^3$ in operator norm. The retained $\sqrt p$ costs $\rho^{-19/80}$. Thus squared bias costs at most $C R^{14}\rho^{-19/40}$ times the squared input norm, absorbing exponentially small tails.
* In the variance, integrate the absolute product of translated values over $z$ at the cost $\|v(w,\cdot)\|_2\|v(w',\cdot)\|_2$, and the diagonal at cost $\|v(w,\cdot)\|_2^2$. The probability bounds are independent of $z$. A short input-output time separation of length $\rho^{-1/40}$ gives that same factor **by integrating the output time first** with its weight bounded by $R^4$. All other time integrals use Cauchy–Schwarz. The angular and overlap estimates are unchanged, including the discarded radial tails. Indeed $p\le R^4$ inside the cone, and a Gaussian tail beyond the cone when continuing the comparison is integrable. On the retained set the lapse of a possible blocker is at most $C R^2\rho^{-16/40}$, smaller than $\rho^{-1/40}$ for the stated range of $R$. Its fourth power times $R^4\rho$ bounds the overlap correction up to an absolute constant. For clarity, the two radial mass estimates cost $CR^6$ together, because $uwr\le R^3$. The remaining time integrals cost $R^6$ normally, or $2R^7\rho^{-1/40}$ with one short lapse. The overlap penalty costs $CR^{12}\rho^{-24/40}$ before these ordinary radial and time factors. The diagonal costs $CR^6\rho^{-1/2}$ in total. This gives (3).
* Extension by density is legitimate. $G$ and $G^*$ are bounded on $\mathcal H^1$ by Schur and translation invariance, with norm at most $CR^6$ (cone mass $CR^3$ times the total time measure). Evaluation is an isometry from deterministic $L^2$ into mean square. For an approximating sequence take a subsequence converging almost surely in the sampled norm, along with its sampled responses. Local finiteness of each row identifies the limit coordinate by coordinate. For $Ev$ without finite support one must also justify **membership in the closed graph**. The approximants have finite web support almost surely, so the same subsequence proves graph membership for $(Ev,bG_\rho^*Ev)$. Perpendicular pairs follow by the same limit.

For a deterministic pair $z\in\mathcal H^1\oplus\mathcal H^1$, the exact decomposition in PAST has $\|p\|_{\mathcal H^1},\|q\|_{\mathcal H^1}\le\|z\|_{\mathcal H^1\oplus\mathcal H^1}$, since $p,q$ are components of orthogonal projections commuting with spatial translations. Evaluate it and apply (3) to these two components. Writing $K=PJP$, this gives
$$
 \|K_\rho Ez-EKz\|_{L^2(\Omega;\ell^2_\rho)}
 \le CR^{13}\rho^{-1/80}\|z\|_{\mathcal H^1\oplus\mathcal H^1}.
$$
In detail the error for one projection is bounded by the sum of the errors in its graph and perpendicular components, since the exact web projections fix the former web vector and annihilate the latter. Compose twice with the contraction $J$ between them. The same bound holds for $K^2$ by telescoping. All deterministic contractions here remain contractions with spatial derivatives.

Use $|K|=(2/\pi)\int_0^\infty K^2(K^2+t^2)^{-1}dt$ and the same formula on the web. For $0<t<\rho^{-1}$ use the two contractions directly. For $\rho^{-1}\le t\le1$, the integrand is the half-sum of $K(K\pm it)^{-1}$. Subtract its web counterpart on evaluated vectors, writing each term as $I\mp it(K\pm it)^{-1}$. The resolvent identity places the preceding error between two resolvents of norm at most $1/t$, giving $CR^{13}\rho^{-1/80}/t$ times the input norm. For $t>1$ use $I-t^2(K^2+t^2)^{-1}$ and the bound for $K^2$, giving $CR^{13}\rho^{-1/80}/t^2$. The identities only use evaluation on deterministic vectors, hence hold in mean square. Integrating gives the same estimate for the positive part with an extra factor $1+\log\rho$.

Finally $Ff,Fg$ have $\mathcal H^1$ norms bounded by $C_{f,g}R^7$ and $Ff$ has sup norm at most $C_f R^7$ by the cone mass estimate. Use (3) on both outer vectors and Cauchy–Schwarz in expectation. The Poisson error for the deterministic pairing of $Ff$ with $K_+Fg$ is bounded by $\rho^{-1/2}\|Ff\|_\infty\|K_+Fg\|_2$. Each sampled outer vector differs from its evaluated counterpart by at most $C_{f,g}R^{13}\rho^{-1/80}$ in root mean square. Two such errors cost at most $C_{f,g}R^{26}\rho^{-1/40}$. The positive-part error between deterministic inputs costs the powers $7+13+7=27$. Dropping the outer $1/b\le1$, the mean absolute covariance error is at most
$$
 C_{f,g}R^{27}\rho^{-1/80}(1+\log\rho).
$$
This would transfer the sharp continuum criterion to **all sufficiently small fixed powers** $R=\rho^\gamma$ with $0<\gamma<1/2160$. For instance $b=T=1/\epsilon=\rho^\gamma$ then converges, whereas $b=\rho^\gamma$, $T=1/\epsilon=\rho^{\gamma/2}$ fails. This tiny exponent is a sufficient bound only. It has no practical significance for achievable densities.

**Left open.** Can the estimate reach every power $b=\rho^\alpha$ with $0<\alpha<1/4$, and can the time cuts be removed at fixed density before taking the limit? No claim about the uncut web, a unique physical state, experimental evidence or priority follows here.
