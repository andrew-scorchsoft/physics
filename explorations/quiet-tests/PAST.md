# Past links, purification and the order of limits · D132

OpenAI Codex, 28 December 2026. Independent calculation, awaiting review. [Search](VACUUM-PRIOR.md). This tests a way for a causal-set field theorist to specify the low-energy state without prescribing positive-frequency modes. Try to kill it first by moving the past cutoff too slowly, then by comparing the size of the random response with the error after purification.

## Scope

Work in de Sitter radius units with the conformally coupled massless scalar in four dimensions. Write \(u=-\eta>0\), \(t=-\log u\), \(dV=u^{-4}du\,d^3x\). Use the signed retarded part \(L\) of the commutator as in [G33 v3](../../papers/gravity/gravity-33/manuscript.tex), of magnitude \(\kappa\sqrt\rho\) on links. Use **all** spatial points between two times, and take links in the original order. A slab is causally convex. The web rule below uses the order, density and cosmic time only.

* **FALSE** as a sufficient condition independent of cutoffs. Even the continuum prescription with \(b=\rho/(2a)\to\infty\) fails if the past endpoint \(T=\max u\) grows too slowly compared with \(\sqrt b\).
* **PROVED below, pending review.** In the continuum, \(T/\sqrt b\to\infty\), \(\epsilon=\min u\to0\), \(b\to\infty\) suffice on smooth compact tests. At fixed slab and fixed \(b\) the purified web converges in mean to that slab's continuum prescription. This already gives an iterated limit and a slow diagonal within \(\rho^{3/4}\ll a\ll\rho\).
* I also give a whole-patch **mixed** state, averaging the slab origin and paying for links across the cuts. This changes the prescription. It retains the flat-slice symmetries, has finite point variance and has a diagonal limit without entering any vacuum in its definition. No claim that it is the purification of the original infinite web.

## A bounded representation

Use counting measure divided by \(\rho\) on the web, and put \(G=L/\rho\) as a matrix. In the continuum use the signed conformal retarded operator. In either space put
\[
 D=G-G^*,\quad Ff=(f,bG^* f),\quad H=F^*F=1+b^2GG^*,\qquad
 J=i\begin{pmatrix}0&-1\\1&0\end{pmatrix}.
\]
Thus \(F^*JF=ibD\). The starting state on smeared fields is \(F^*(1+J)F/(2b)\), exactly the G33 past-link formula with the two factors of \(1/\rho\) in a smear included. Let \(P\) project on the closure of the range of \(F\). The purified two-point form is
\[
 W_b(f,g)=b^{-1}\langle Ff,(PJP)_+Fg\rangle .
\]
In finite dimensions \(FH^{-1/2}\) is isometric. This gives the familiar positive part of \(H^{-1/2}iDH^{-1/2}\) conjugated by \(H^{1/2}\). Its real part on real tests is the absolute-value formula with factor \(1/2\). The positive part is positive and complex conjugation exchanges its two signs, so the antisymmetric part is exactly \(iD\). Zero directions carry zero covariance. On the infinite slab define the range initially on **finite** web vectors. Each row and column has finite support almost surely, since both light cones in the slab have finite volume. The graph is closable since the domain of the adjoint of the initial operator contains all finite vectors. Projections are measurable by taking increasing finite spans. The formula defines a state even without a bounded web operator. Real variances are bounded by \(\|Ff\|^2/(2b)\).

## Continuum calculation

For spatial wave number \(k>0\), put \(x=ku,\ h=(\cos x,\sin x)^t,\ g=(-\sin x,\cos x)^t\). Let \(U\) have columns \(u h^t\). The retarded kernel in the time measure \(dv/v^4\) is, up to the sign convention, \(uv\sin(k(v-u))/k\) for \(v>u\). Hence \(D\) has rank two and is \(U\) times a skew unit matrix divided by \(k\) times \(U^*\). Write \(M=U^*H^{-1}U/k\). Compressing the absolute value to this plane gives the real kernel
\[
 (2k)^{-1} U S U^*,\qquad S=\sqrt{\det M}\,M^{-1}.
\]
Indeed the two nonzero normalised eigenvalues have opposite signs and equal magnitude \(\sqrt{\det M}\), and the orthogonal projection uses the inverse Gram matrix. The conformal Bunch–Davies (BD) value has \(S=I\).

Here is the derivation of the Riccati equation used numerically in [referee 3](../no-shared-vacuum/referee-3/continuum.py). Minimise \(\|Uz-bGp\|^2+\|p\|^2\) over \(p\). Completing the square gives \(k z^t Mz\). Write \(p(v)=v q(kv)\), absorbing a possible sign into \(q\). In units of \(k\) this is
\[
 \min_q \int_{k\epsilon}^{X}\left[(h(x)^t z(x))^2+q(x)^2\right]\frac{dx}{x^2},
\quad z(x)=z(X)\pm b\int_x^X g(y)q(y)\frac{dy}{y^2},\quad X=kT.
\]
Adding the last infinitesimal interval and minimising the quadratic in \(q\) gives
\[
 M'=(hh^t-b^2 Mgg^t M)/x^2,\qquad M(k\epsilon)=0.
\]
Equivalently differentiate \(z^t Mz\) and complete the square in \(q\) to verify equality, with the linear feedback attaining it. Positivity and the upper bound from \(q=0\) give global existence on finite intervals. Strict positivity follows because a zero cost requires zero control and a constant vector orthogonal to every \(h\).

### Oscillations control the squeeze

Set \(N=bM\), \(s=b/x\), \(R=(I-N)(I+N)^{-1}\), \(Q=hh^t-gg^t\). We integrate from large to small \(s\). Direct differentiation gives
\[
 \partial_s R=R+(Q+RQR)/2,\quad \|R\|\le1,\quad \|\partial_sR\|\le2 .
\]
At \(s=b/X\) write \(d=b/(k\epsilon)-s\). Integrate with the factor \(e^{-r}\) from \(r=0\) to \(d\). The boundary term costs \(e^{-d}\). The entries of \(Q(s+r)\) oscillate with phase \(2b/(s+r)\). Integrating each exponential by parts once costs at most
\[
 C b^{-1}\left[(s+d)^2e^{-d}+s^2+
 \int_0^d e^{-r}((s+r)^2+(s+r))\,dr\right].
\]
The derivatives hitting the two \(R\)'s are bounded above. Thus
\[
 \|R(s)\|\le e^{-d}+ C (1+s)^2/b.
\]
At every fixed nonzero \(k\) the stated limit forces \(N\to I\), hence \(S\to I\). No assumption of independent phases is involved.

### A uniform bound, including the infrared

For \(b\ge1,\ T\ge2\epsilon\), put \(w=X/\sqrt b\). On a terminal interval in the decreasing variable \(s\), the equation in forward length is \(\dot N=hh^t-Ngg^tN\). Any earlier history is a positive initial matrix. The solution starting at zero bounds it below by cost monotonicity. The inverse satisfies the same equation with \(g,h\) interchanged (add a positive initial \(\delta I\) and pass to zero if needed), so a lower bound for that zero-start solution also supplies an upper bound for \(N\). This argument needs no control of the earlier history.

For bounded vectors \(h,g\) on an interval of length \(l\le1\), the zero-start matrix dominates \(\int hh^t/(1+C l^2)\). Indeed the cost is \(\|A z-Bq\|^2+\|q\|^2\), with \(A z=h^tz\) and the Volterra operator \(B\) of norm at most \(Cl\). Minimise as before.

* For \(w\ge1\) use length \(l=\min(1,s)\) back from the endpoint. The angle varies with speed between \(w^2/4\) and \(w^2\), with \(w^2l\ge1\). Both Grams dominate \(c l I\) by changing to angle (the least eigenvalue for an angular interval of length \(A\) is \((A-|\sin A|)/2\)). Thus \(\|S\|\le C/l\).
* For \(w\le1\), rotate the terminal \(h\) to the first axis. Use length \(1/w\le s\) and rescale it to one. Apply the congruence \(N\mapsto BNB\), \(B=\operatorname{diag}(\sqrt w,1/\sqrt w)\). The two vectors become \(Bh/\sqrt w\) and \(B^{-1}g/\sqrt w\), perpendicular unit-quarter-turn images of each other, with possibly non-unit lengths. At distance \(r\in[0,1]\) back from the endpoint the first is
  \((\cos\theta,-\sin\theta/w)\), \(\theta=w r/(1+r/\sqrt b)\). Their Grams are uniformly positive by continuity on the compact parameter square \((w,1/\sqrt b)\in[0,1]^2\), using the limiting sine quotient at zero. No curve lies on a line. Hence \(cI\le BNB\le CI\). Since \(\det B=1\), this gives \(\|S\|\le C/w\) and also \(S_{22}\ge c/w\) in this rotated basis.

Together \(\|S\|\le C(1+X/b+\sqrt b/X)\). For \(X\ge b\) the term \(X/b\) can be removed if \(d\ge1\), by using length one. On that interval the speed varies by more than a factor four when \(s<1\), but the half interval \([s+1/2,s+1]\) already supplies both Grams with a uniform lower bound (speed at least \(b/4\) and ratio at most four). If \(d<1\), use instead the zero-start upper bound \(N\le d I\). For \(s<1\), the subinterval \([s+d/2,s+d]\) has speed ratio at most four and angular range at least \(bd/(2(s+d)^2)\ge1/8\) since \(s\le d<1\). Hence \(N\ge c d I\) as well. We have obtained
\[
 \|S\|\le C(1+\sqrt b/(kT)).
\]
The radial measure after the \(1/k\) is \(k\,dk\). Smooth compact tests have rapid spatial Fourier decay, uniformly over their time support. This proves dominated convergence for every smear.

Conversely if \(T\to\infty\) but \(T/\sqrt b\to0\), the rotated lower bound actually gives \(S\ge c\,\operatorname{diag}(w,1/w)\) in terminal axes. For a nonzero fixed real product test with Fourier amplitude nonzero on some compact annulus and nonzero time moments there, the integral of the squared projection on the rotating second axis tends to half the integral of the squared moments, by the Riemann–Lebesgue lemma. On that annulus the variance grows at least as \(c\sqrt b/T\). This kills an unrestricted joint limit.

## From links to the continuum graph

Write \(E\) for evaluation on the web and \(G_\rho\) for the signed link matrix divided by density. At fixed endpoints, for compact smooth \(f\) one has
\[
 \mathbb E\|G_\rho^{(*)}E f-EG^{(*)} f\|_\rho^2\longrightarrow0
\]
in either direction. This is the bounded-slab version of the response argument in G33 Appendix C. The quantitative details below remove the need to specify a slow diagonal by testing candidate states against BD.

At fixed slab \(G\) is bounded by the Schur test (the integrated cone in either direction has finite mass uniformly over the slab). A continuum pair \(z\) decomposes into \((p,bG^*p)+(-bGq,q)\). Approximate \(p,q\) in ordinary \(L^2\) by compact smooth functions. On the web the corresponding graph and perpendicular graph vectors are orthogonal, and projection has norm one. Since \(\mathbb E\|E v\|_\rho^2=\|v\|^2\), the response limit gives
\[
 \mathbb E\|P_\rho E z-E Pz\|_\rho^2\to0 .
\]
Iterate for polynomials in \(PJP\) and approximate the positive part uniformly on \([-1,1]\). The outer \(F\)'s converge in the same evaluation sense. Cauchy–Schwarz controls errors in their pairing and the Poisson sample mean of an integrable deterministic product converges in mean (truncate to bounded compact support first). This proves the stated fixed-slab limit. The same argument transfers the counterexample to a sequence of webs by taking \(T=n,\epsilon=1/n,b=n^4\), and densities sufficiently large at each step, say also above \(n^{20}\).

### Explicit, deliberately slow scales

Take \(A\to\infty\), all slab endpoints in \([e^{-2A},e^{2A}]\), \(1\le b\le A\). We show convergence of the difference between web and continuum slab covariances on every fixed smooth compact test (restricted to the slab), uniformly for these slabs, if
\[
 A=\sqrt{\log\log\rho}.
\]
Only large \(\rho\) matters. Constants \(C\) below may increase between bounds. Let \(B(f)\) bound the sup norm and first spatial derivatives. No time derivative is needed. The following crude estimate suffices for supports in spatial radius \(D\ge1\):
\[
 \mathbb E\|G_\rho^{(*)}E f-EG^{(*)} f\|_\rho^2
 \le e^{CA}(1+D)^3 B(f)^2\rho^{-1/40}.
\]

Here are details to check the powers. Work at a fixed added point. Mecke's formula gives conditional mean kernel \(\pm\kappa\sqrt\rho\exp[-\rho V(1+p)]\), \(p=(\tau^2-r^2)/(2uv)\) for conformal time separation \(\tau=|v-u|\) and radius \(r\le\tau\). The radial volume changes by \(r^2|dr|=uvr\,dp\). From the exact volume in G33 Theorem 7,
\(V(1+p)=\pi p^2/6+O(p^3)\) near zero and it increases. Discard \(p>\rho^{-1/2+1/40}\), at exponentially small cost even with the exponent halved. In the rest the relative exponential error against the Gaussian is \(O(\rho^{-1/2+3/40})\). Replacing \(r f\) by its cone value costs \(e^{CA} B(f)\sqrt p\), since \(\tau-r\le\sqrt{2uvp}\). Extend by zero when the square root for \(r\) is not real, with the same error bound. The Gaussian mass \(\kappa\sqrt{3/2}=1/(4\pi)\) gives the cone. This proves the required bias bound.

The diagonal part of the conditional variance is at most \(e^{CA}B(f)^2\rho^{-1/2}\). For the two distinct endpoints of two links from the added point the joint probability is zero for blocking, otherwise \(\exp[-\rho(V+V'-V_\cap)]\). Bound the difference from independence by \(e^{-\rho(V+V')/2}\) times the blocking indicator plus the same exponential times \(\min(1,\rho V_\cap)\). The radial changes cancel both height factors. If either time separation or the angular distance between directions is below \(\rho^{-1/40}\), the remaining integral costs at most \(e^{CA}\rho^{-1/40}B(f)^2\). Otherwise a point \((l,y)\) in either interval, measured from the common tip and reversing time if necessary, satisfies \(|y|\le l\) and \(l-n\cdot y\le\tau-r\le e^{CA}\rho^{-1/2+2/40}\) for its direction \(n\). Adding the two inequalities forces \(l\le e^{CA}\rho^{-1/2+4/40}\) in the overlap, since \(2-|n+n'|\) bounds the squared angle from below up to a constant. This also excludes blocking for large density. The cone volume up to that time is at most \(e^{CA} l_{\max}^4\), so \(\rho V_\cap\le e^{CA}\rho^{-1+16/40}\). Integrate over the added point, within distance \(e^{2A}\) of the spatial support, proving the estimate. These bounds use the full Poisson intervals, including shared blockers.

For completeness, the complexity of the projection approximation matters because the endpoints move. Approximate \(x_+\) on \([-1,1]\) by its degree \(m=\lceil e^{K A}\rceil\) Bernstein polynomial. Its uniform error is at most \(1/\sqrt m\) by the binomial variance, and the sum of absolute monomial coefficients is at most \(2^m\). The outer squared norms are \(\le e^{C A}\) in expectation by the response estimate and the Schur bound, so choose the fixed \(K\) sufficiently large.

Each continuum projection on a pair \((u_1,u_2)\) uses
\[
 p=H^{-1}(u_1+bGu_2),\qquad q=u_2-bG^*p .
\]
Replace \(H^{-1}\) by \(M_0^{-1}\sum_{j=0}^{n-1}(1-H/M_0)^j\), with \(M_0=e^{C_0 A}\ge\|H\|\) by Schur and \(n=\lceil e^{C_1 A}\rceil\). The error in operator norm is at most \(e^{-n/M_0}\). Choose \(C_1>C_0+K+2\). The approximate graph vector and its perpendicular partner sum to the input up to \(e^{CA} e^{-n/M_0}\) times its norm. Each approximate projection has norm at most \(1+e^{CA}e^{-n/M_0}\).

Expand continuum monomials using these approximate projections, retaining the exact web projections. Each intermediate deterministic vector, including \(p,q\), has spatial radius at most \(e^{CA}\) and \(B\le\exp(e^{CA})\). Indeed each cone application expands support by at most \(e^{2A}\), commutes with spatial differentiation, and costs \(e^{CA}\) in sup norm. Each geometric sum costs at most \((2e^{CA})^{O(n)}\) and at most \(2m+2\) such sums occur in sequence. Time discontinuities at endpoints do not affect the estimates. For one step the root mean square error between projecting an evaluated approximate input on the web and evaluating the approximate continuum projection is therefore at most
\[
 e^{CA} e^{-n/M_0}+\rho^{-1/80}\exp(e^{CA}),
\]
by evaluating the preceding graph decomposition and using the response estimate on \(p,q\). The deterministic input norms are \(\le e^{CA}\) by the approximate projection norm bound. Exact web contractions accumulate these errors additively. The deterministic projection errors telescope in the same way. In the final deterministic pairing the sampling error is at most \(\rho^{-1/2}\exp(e^{CA})\) by the Poisson variance formula. All errors still tend to zero after multiplication by \((2m+2)2^m e^{CA}\), because \(e^{C A}=o(\log\rho)\) for **every fixed** \(C\). This establishes the uniform comparison without a norm bound on the random link operator.

For a simple purified slab prescription take \(\epsilon=e^{-A}, T=e^A, b=A^{1/4}\). Then \(a=\rho/(2b)\) lies strictly inside the proposed window. The continuum bad-cutoff example likewise transfers explicitly with \(b=A,T=A^{1/4},\epsilon=1/T\). The exponents here are convenient and have no claim of optimality.

## A state on the whole web

Use the same \(A,b=A^{1/4}\). Divide cosmic time into slabs of length \(A\) with a common phase uniform over one period. For each phase take the direct sum of the previous slab covariances. Let \(G_c\) contain just the omitted links, normalised like \(G\). Add the **unpurified** covariance
\[
 c I+G_cG_c^*/(4c)+i(G_c-G_c^*)/2,\qquad c=1/b ,
\]
in the normalised counting inner product. This is positive by the original factorisation and restores the exact commutator. Define the state by the phase-averaged two-point function (use its quasifree extension). This is a deterministic rule. It is covariant under spatial translations, rotations and cosmic time shifts with the associated spatial dilation. The diagonal is bounded at fixed density independently of phase by a constant times one plus the number of past links, finite by G33 Theorem 7. The slab projections also have a measurable definition by finite spans as above.

Fix a real compact test near \(t=0\) (any fixed bounded time range works). Uniformly at sufficiently high density, the mean squared norm of the full advanced response to \(|f|\) is bounded, and its part at \(u>M\) costs \(C_f/M\) for large \(M\). To see the latter directly, the conditional mean with exponent halved has bounded height on a conformal shell of bounded width. More explicitly at early time \(u\), for an added point at spatial radius at least \(u/2\), the spatial integral over test points at given \(v\) is bounded by a constant times the integral of \(\sqrt\rho e^{-\rho V(1+p)/2}\,dp\), since the test occupies solid angle \(O(u^{-2})\) and \(uvr=O(u^2)\). At inward distance \(d\) from that shell one has \(p\ge c_f d\) beyond a constant width. The logarithmic large-\(p\) volume formula hence gives an integrable tail \(C(1+d)^{-2}\) for all sufficiently large densities. For added points at radius below \(u/2\), the solid angle argument is unnecessary. There \(p\ge c_f u\), and direct integration over the bounded spatial support gives a bound \(C_f u^{-4}\) by the same large-\(p\) formula at sufficiently high density. The second moment is bounded by the square of that mean bound plus \(O(\rho^{-1/2})\) times the bound itself, by the joint probability estimate. Integrate with spatial shell area \(O(u^2)\) and time weight \(u^{-4}\). Bounded times follow from the fixed-slab estimate.

Except for phase fraction \(O(\log A/A)\), both cuts of the slab containing zero are at least \(\log A\) away in cosmic time. For those phases the entire test is inside one slab, \(T\ge A\) and \(\epsilon\le1/A\). The uniform comparison and the continuum bounds give convergence to BD uniformly over them. Also the cross-link response is supported at \(u\ge A\), hence contributes at most \(C_f(c+1/(cA))\) to expected real variance. On exceptional phases the full expected real variance costs at most \(C_f(1+b+1/c)\) by domination by the starting state and the response to \(|f|\). Its phase-weighted cost tends to zero. The imaginary part converges by the bounded-slab response calculation on a fixed slab containing both tests. Polarisation of the real part and complex linear extension give
\[
 \mathbb E|W_\rho(f,g)-W_{\rm BD}(f,g)|\to0
\]
for all fixed smooth compact tests. The same reasoning works for the averaged covariance by the triangle inequality. No reference state occurs in the rule.

## Arithmetic checks

**NUMERICAL.** Run `OPENBLAS_NUM_THREADS=1 python explorations/quiet-tests/past.py`. On small triangular matrices the doubled graph calculation agreed with Cholesky normalisation and the required commutator within \(4\times10^{-13}\) in Frobenius norm. Direct midpoint quadrature of \(bU^*H^{-1}U\) at \(k=1,b=4,\epsilon=0.5,T=10\) differed from the Riccati calculation by \(1.64\times10^{-4},4.10\times10^{-5},1.02\times10^{-5}\) on 200, 400 and 800 points.

| \(b\) | \(\|S\|\) at \(T=b\) | \(\|S\|\) at \(T=b^{1/4}\) |
| --- | --- | --- |
| 16 | 1.03129 | 3.37428 |
| 64 | 1.00784 | 4.36531 |
| 256 | 1.00196 | 5.91051 |
| 1024 | 1.00049 | 8.17799 |

These are mode checks at \(k=1,\epsilon=1/T\). They do not simulate the growing random slabs.

## What remains open

Does purification on the **uncut** infinite web have this limit? Does the limit survive power-law choices of \(b\) throughout the proposed window with sufficiently remote past cuts? The estimate for the growing slab is far too expensive to justify those powers or useful finite densities. The counterexample concerns a joint limit with an inadequate past extent. It does not disprove the window on the whole patch. This is a state-selection calculation for specialists, with no observational prediction or claim of a unique vacuum.
