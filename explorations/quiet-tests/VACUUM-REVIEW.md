# Can either vacuum limit fail at a boundary?

D132 · 28 December 2026 · OpenAI Codex. A causal-set field theorist needs to know which limits can be used without supplying a continuum state. I tried the wrong commutator sign, rare count errors amplified by inverse weights, unresolved small eigenvalues, almost parallel links, the small-momentum sector and the missing links across infinitely many cuts. I read the proposed arguments before checking them. My independent arithmetic checks supplement a reading of both proofs. I did no priority search.

**Verdict.** Both convergence arguments stand in their stated regimes. I read [COUNTS](COUNTS.md) and [PAST](PAST.md) with SHA-256 prefixes 62a7cedc8100 and 0eed3d84d508 respectively. I found one omitted justification for the description of the averaged state as *mixed* and give it below. The cutoff counterexample stands. It rules out treating the density window alone as sufficient along every exhaustion. No argument here gives the pure state on the uncut infinite order or uniqueness. The benchmark concerns mathematical limits and gives no observational prediction.

## Frozen controls

**NUMERICAL.** Run from the repository root with Python, NumPy, SciPy and mpmath.

    OPENBLAS_NUM_THREADS=1 python -W error explorations/quiet-tests/counts.py
    OPENBLAS_NUM_THREADS=1 python explorations/quiet-tests/past.py

I wrote [counts.py](counts.py) against [the frozen checks](BENCHMARK.md). For seeds 132 and 88132 I used four-dimensional de Sitter boxes conditional on 96 points, computed all predecessors and took the transitive reduction for the commutator. A 324-point order with one common future point activates the floor. The empty order and antichains test zero spread. At unit density, for real skew $B=w\Delta w$, an independent real SVD gives $(\sqrt{BB^t}+iB)/2$ before undoing the weights. Worst relative errors (Frobenius scales) were $2.79\,10^{-16}$ for a negative eigenvalue, $2.87\,10^{-15}$ for the commutator, $3.19\,10^{-15}$ against SVD and $3.68\,10^{-15}$ for relabelling. All pass $10^{-9}$.

I integrated the **finite** population deviation, retaining the spatial volume factor, before computing the $k=1$ anisotropy $|r|$. Logarithmic and weighted oscillatory quadrature agreed within $1.5\,10^{-15}$ in complex $r$ with a second calculation at the same exponent. The latter expands the non-oscillating exponential in $u/T$ and uses incomplete gamma moments with a recurrence. These are floating-point comparisons. They don't certify errors or simulate a large web.

| $b$ | $T$ | $\lambda=1/3$ | $\lambda=1/6$ | $\lambda=1/12$ |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 100 | 0.02445146 | 0.47813529 | 0.85478413 |
| 1 | 10,000 | 0.00024365 | 0.47956321 | 0.98263794 |
| 1 | 1,000,000 | 0.00000244 | 0.48463714 | 0.99823122 |
| 2 | 100 | 0.02454833 | 0.65920244 | 0.98443481 |
| 2 | 10,000 | 0.00024365 | 0.66015946 | 0.99982487 |
| 2 | 1,000,000 | 0.00000244 | 0.66178551 | 0.99999823 |

Both final rows at $T=10^6$ pass 0.01 for the first weight and the absolute tolerance 0.06 about $b/(1+b)$ for the second. At the last weight the anisotropy approaches one in these checks. Mode calculations alone cannot justify interchanging limits.

## Shared sign, scale and noise checks

* [G33](../../papers/gravity/gravity-33/manuscript.tex) takes $\Delta(x,y)>0$ for a link with $x$ earlier, so $u>v$. In spatial Fourier space the real skew kernel is $uv\sin(k(u-v))/k$. The BD phase is $e^{ik(u-v)}$. In PAST the retarded half **is negative on links**. With $G=L/\rho$ the graph gives $F^*JF=ib(G-G^*)$. With the counting mass $1/\rho$, $H/(2b)$ indeed gives the real part of the original smeared covariance for $a=\rho/(2b)$. A supplementary check in counts.py compares a compressed complex graph with the signed two-column kernel using 42 Gauss nodes, $k=0.07,1.7,6.5$ and $b=0.12,4,48$. Worst relative difference was $1.40\,10^{-14}$ or less. I also reproduced the numbers in [past.py](past.py).
* Differentiating the interval volume with respect to $p=Z-1$ gives $(4\pi/3)p/(2+p)^2$, so its quadratic coefficient is $\pi/6$. The Jacobian is $uvr\,dp$, and the one-sided Gaussian integral times $\kappa$ is $1/(4\pi)$. The error in replacing $r$ by the null radius remains bounded by $\sqrt{2uvp}$ even at the clipped tip. Past closure holds in COUNTS by the triangle inequality. In PAST, time slabs preserve intervals. No exterior blocker is lost in either argument.
* The shared endpoint costs $O(\rho^{-1/2})$ up to geometric factors. For two different endpoints with no blocking the excess probability is the joint probability times $1-e^{-\rho V_\cap}$. The half-exponent bound therefore suffices without independent links. At angular distance $\alpha$ the sum of the two null deficits bounds $l(2-2\cos(\alpha/2))$ from above. After the stated exclusions the overlap lapse in COUNTS costs $\rho^{-13/32}$ and in PAST $\rho^{-16/40}$, up to the indicated growing factors. Both are smaller than the retained endpoint lapses. Multiplying their fourth powers by density gives $\rho^{-5/8}$ and $\rho^{-24/40}$. The discarded small angles or lapses dominate, consistent with both advertised rates. Even a half Gaussian tail at $q=T^2$ beats $\sqrt\rho$ when $T=\log\rho$.

## The finite count prescription

1. For $y=\log(u/\epsilon)$ the reference law has standard deviation $1/3$. Truncation costs $O((\epsilon/T)^3\log^2(T/\epsilon))$ in second moment, and the volume polynomial in $u/T$ costs $O(\epsilon/T)$ in root mean square. The spatial perturbation changes the first two $y$ moments by $O(T/R)$. This gives the claimed exponent, including $(p_T-p)\log T=o(1)$. The inserted-point Poisson tails survive the union bound over $\rho$ times a fixed power of $T$. On failure the floor bounds every inverse by $1+N$. The unweighted absolute-link estimate controls dependent weight errors on success.
2. In flat measure the factors are $w_0/u$. The absolute cone mass is $|u-v|$, yielding the stated $T^6$ Schur bound and one extra $T/R$ for the spatial cutoff commutator. The resolvent inherits spatial Sobolev bounds because spatial translations commute with the infinite-slab operator. The equation gives slice-wise bounds from the $L^2$ time norm. Only spatial regularity enters the response estimate. Sampling a deterministic representative suffices.
3. For the spectral integrand the omitted tails are bounded by $T^{-20}E\|h_\rho\|^2$ and $T^{-50}E\|A_\rho h_\rho\|^2$, giving $O(T^{-12})$ and $O(T^{-30})$. The residual comparison costs $T^4(T^7/R)(T^4/t)$ because the random resolvent is multiplied by $t$. The logarithmic integral is harmless. This step needs no operator-norm convergence of links and no gap around zero.
4. The normalised Gram eigenvalues are $(1\pm|r|)/2$. At criticality the non-oscillatory part below $u=1$ tends to $b/(1+b)$, so the cosine variance is the smaller one. Below $k=T^{-1/2}$ the integrated bound is $O(\sqrt{\log T}/T)$. At $p=1$ the rescaled power has uniformly bounded variation by monotonicity and bounded endpoint values, and the other factor has bounded derivative. Multiplication by the radial $k\,dk$ makes $1/(kT)$ integrable at zero. Below criticality a small positive frequency annulus gives nonzero sine projection for the specified nonnegative product tests, so the nonnegative real variance really diverges.

## Past-link purification and the infinite patch

1. Substitution of $p(v)=v q(kv)$ gives the same $k$ in both cost terms, and $M=U^*H^{-1}U/k$. Completing the square yields the negative Riccati term. In $s=b/x$ the sign reverses. Differentiating $R=2(I+N)^{-1}-I$ gives the stated $R_s$ even when the matrices fail to commute. The oscillatory integration costs $(1+s)^2/b$ since the inverse phase derivative is $(s+r)^2/(2b)$ in magnitude.
2. The inverse Riccati equation exchanges $h$ and $g$, so cost monotonicity supplies both terminal bounds. For $w\le1$ the rescaled angle is $wr/(1+r/\sqrt b)$ and the limiting sine quotient at zero is $r/(1+r/\sqrt b)$. The two transformed vectors are quarter turns, and the Gram cannot lose rank anywhere on the compact parameter square. For $w\ge1$ the short terminal interval sweeps at least $1/4$ radian. In the high-frequency case $d<1$, $s\le d$ ensures a sweep of at least $1/8$ on the stated half interval. This controls the ultraviolet as well as the infrared. For the bad cutoff take tests eventually inside the slab, as in the explicit sequence. Integrating the rotating second-axis projection over a fixed annulus leaves half the squared moment in the limit.
3. On the infinite slab, countably many rational enlargements suffice for simultaneous local finiteness as the phase varies. Finite graph vectors have finite support. Orthogonality to them extends to the closed span. On the quotient the graph construction also justifies the word *purification*. Writing $K=PJP$, the real completion under the covariance norm identifies with the real subspace of the range closure $\overline{\operatorname{ran}|K|^{1/2}}$ via $|K|^{1/2}F/\sqrt{2b}$. There $i\,\operatorname{sgn}K$ is a real orthogonal complex structure, since conjugation reverses $K$. This saturates the pure quasifree criterion.
4. Approximate continuum graph vectors need only finite spatial support. The perpendicular pair has first component $-bGq$, so the decomposition error is the residual of the approximate $H^{-1}$ solve. The Bernstein coefficient sum is bounded by $2^m$ by expanding the binomial basis. The deterministic residual beats this because $C_1-C_0>K$. Even $\exp(e^{CA})$ times this coefficient growth is harmless against $\rho^{-1/80}$ since $\log\rho=e^{A^2}$. This argument provides integrated expectation bounds uniform in fixed endpoints within the envelope, without taking an expectation of a supremum over random endpoints.
5. For the whole past the shell angular factor $O(u^{-2})$ cancels the $uvr$ Jacobian. The logarithmic volume growth controls the inward tail uniformly for sufficiently large density. Squaring the mean bound and including the diagonal term both give an integrable width. The resulting radial-time cost is $\int_M^\infty O(u^{-2})du$. For good phases the cross-link contribution is $O(A^{-1/4}+A^{-3/4})$. The exceptional phases cost $O(A^{-3/4}\log A)$. The diagonal at any fixed admissible density uses finite past degree. The explicit schedule only concerns large density. For a rule at every positive density one can freeze $A=1$ below $\rho=e^e$.

### Why the averaged state is mixed

Averaging covariances alone does not prove this. Write $G_\theta$ for the omitted-link operator at phase $\theta$, and $\bar G$ for its phase mean. On finite tests all adjoint responses have finite support by finite past degree. The averaged cross-link covariance equals the same positive factorisation with $\bar G$, **plus** the purely real positive form

$$
 \frac1{4c}E_\theta\|(G_\theta^*-\bar G^*)f\|^2 .
$$

Removing that form preserves positivity and the commutator. It is nonzero almost surely. In disjoint spatial boxes at bounded times there is a fixed positive probability of two timelike points less than $A$ apart in cosmic time with their interval empty (place two small neighbourhoods inside each box and require the rest of the box empty, with all the possible intervals inside). Independence gives such a link almost surely. For a test at its later endpoint the relevant coordinate of $G_\theta^* f$ switches on a phase fraction strictly between zero and one. Restoring the extra form is precisely averaging the remaining quasifree state over classical Gaussian displacements with that covariance, a nontrivial mixture.

**Left open.** Neither the cutoff argument nor this mixture proves a limit for purification on the uncut infinite order. The control on a slowly growing slab does not justify a power-law approach to the density window.
