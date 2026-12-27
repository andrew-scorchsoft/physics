# Review of the finite duration certificate

D115 · 27 December 2026 · Independent AI check of [CERT115](CERT115.md)

The search and finite confidence calculation work conditional on [UNIFORM115](UNIFORM115.md). I checked the steps below without assuming a computable asymptotic onset. I did not verify the underlying operator bounds afresh or run the exhaustive search. I give a continuous denominator convention below so that even on an unlucky sample no exact zero test on a real number is needed.

## Profile class and outer nets

The continuous representative of an admissible profile is $M$-Lipschitz, including at $\pm A$ where it vanishes. Repeated forward differences are integrals of the relevant weak derivative over a $j$-dimensional cube of side $q$, using the absolutely continuous representatives at lower orders. Rounding opposite nodes with opposite signs costs at most $2^j b$ in a difference by summing the binomial coefficients. This also handles stencils crossing the support edge. For $k\ge1$ the interpolants may extend past $A$, but have support within $[-A-q,A+q]\subset[-2,2]$. The moment enclosure follows from $|F^2-f^2|\le (2M+b)(Mq+b)$ there. Rejecting a cell only when its energy interval misses the entire allowed range retains all true profiles.

The possible danger is an infinite sequence of spurious cells. The common slope bound yields a subsequence convergent on $[-2,2]$ and hence uniformly on the line. For $j\le37$ and any compactly supported smooth test $\psi$, transferring the forward differences to the test gives
$$
 \left|\int f\,q^{-j}\Delta_{-q}^j\psi\right|
 \le (M+2^j q^{40-j})\|\psi\|_1 .
$$
Here $\Delta_{-q}\psi(s)=\psi(s-q)-\psi(s)$. The left side converges to the absolute distributional derivative pairing. Duality with $L^1$ gives the correct $L^\infty$ bound. Ignoring the exterior stencils would lose this conclusion. The support, oddness and energy conditions pass to the limit. There is no need to solve the feasibility problem for any individual cell.

## Population margins and numerical certification

At $R=4$, $u=9/25$ and $t=0.82-2.72\mu\ge0.14$. Both rows of the measurement are bounded, computable and annihilate constants. Write $C_X=\alpha\sigma_0^2/X>0$. For large enough fixed $X$, the uniform estimate gives $L_0V\ge C_XE/2$ and ratio bias below $h/4$. At that fixed density the fourth moment of a reading is bounded by a constant times the expectation of $B^N$ for a finite $B$ and a Poisson count $N$ of bounded mean. This bound works since each subset of a causal chain has at most one causal ordering, and each nominal edge weight is bounded. Thus the error in $c/w^2$ is uniformly $O_X(w^2)$. Taking a sufficiently small dyadic $w$ gives a strictly positive uniform lower bound on $L_0c$ and a ratio bias strictly below $h/2$. A rational $m$ below that bound exists. It can be extremely small.

I checked the cell enlargement factor. The mismatch probability under shared Poisson points is bounded by $\rho z\int|P|/X$ for each copy, giving four times that quantity for the expectation of the pair statistic of range two. This uses the nominal count weights even for inhomogeneous intensities. An interpolant with a slight extension of support is legitimate in the finite configuration test, since it still gives positive intensity in the enclosing box. Only the limit used for termination must satisfy all the exact profile restrictions.

The count cutoff controls a bounded observable and does not need a bound on the number of chains. For fixed counts the integrands with Poisson weights are bounded, and undecided order comparisons shrink to finitely many zero sets of nontrivial polynomials. One may refine the mesh and arithmetic precision together, capping the cosine statistic by $[0,2]$ and the intensity by its box bounds to ensure domination. The compact window bump extends computably to the edges by zero. Subdivision therefore reaches any positive requested accuracy. For each tuple of design and mesh parameters, pass only if every lower interval bound on the three strict margins is positive. Failure at that mesh, including an interval touching zero, moves to the next tuple. A subsequence of failing cells at a design with strict uniform slack would contradict continuity and the outer-net limit above. This distinguishes a terminating enumeration from waiting forever for an invalid candidate to pass.

## Noise, sampling and the denominator

The identity $1-d_i=g(1-c_i)$ follows by independence of the two realisations and additive errors. Fixed offsets within a setting cancel. The bound $1-g\le w^2D_X$ follows from $\mathbb E(Z-Z')^2=2\operatorname{Var}(Z)$. This requires no fourth moment of the noise. Stability of the squared characteristic function magnitude across settings is essential. Different noise laws of equal variance need not suffice. The search is deterministic and precedes data collection, so no optional stopping penalty attaches to the five sample averages.

Hoeffding for disjoint pairs of range two gives the stated factor $10\exp(-n\eta^2/2)$ after a union bound. With $D=L_0d$ and $\widehat D=L_0\widehat d$, the good event gives $D>m/2$ and $\widehat D>m/4$. Define
$$
 s_*=hm/4-(K_2+A^2K_0+hK_0)\eta>0 .
$$
Then $h\widehat D-|L_2\widehat d-r\widehat D|>s_*$. This checks both denominator perturbations in the error calculation.

For a computation using real-valued inputs, one can always return the clipped ratio with denominator $\max(m/4,\widehat D)$. This agrees with the stated estimator on the good event and avoids a potentially undecidable sign comparison on its complement. If half the coordinate tolerance is reserved for cosine evaluation, the same proof applies to those approximate averages. Their divisor on the good event is at most $K_0(2+\eta)$, so a further absolute output rounding error below $s_*/[2K_0(2+\eta)]$ is harmless. This convention requires observations accessible to the requested precision. Fixed digitisation is a different model.

No defect in the existence of a finite design emerged from these tests. The size of the first useful design, and even the cost of verifying it, remain unresolved.
