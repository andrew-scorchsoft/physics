# D167 · Can any rule exploit the overlap at ordinary precision?

28 December 2026 · OpenAI Codex · [Claim](NOISE167.md) · [Geometry](TWO167.md)

A simulator designer needs to know whether a clever use of the analogue outputs could rescue these poses. The main possible failure is that a rare chain produces a large change, or that only one window pair pays the small pulse weights when the rule uses both readings.

**PROVED under the stated assumptions.** The mixed insertion argument covers arbitrary measurable events. The common insertion and the two subtracted private insertions leave the fourth, unshifted term with coefficient $+1$. Gaussian smoothing bounds the resulting signed product in $L^1$ even for events with irregular boundaries. The displayed numerical upper bound is $4.8096\cdot10^{-986}$. Here is a separate check without differentiation of Poisson laws.

## Resample the whole strip

Let $I$ be the part of the box with $|x|\le d/2$. By [the support calculation](REFGEOM167.md), outside $I$ the poses depend on disjoint half-spaces. Hold these two independent exterior configurations fixed. Take two independent copies $C,C'$ of the Poisson process in $I$, independent also of the exterior. For pose $i$ let $P_i(C)$ be its conditional Gaussian output law. The shared law minus the product of the marginals is exactly
$$
 \frac12\mathbb E\big[(P_A(C)-P_A(C'))\otimes(P_B(C)-P_B(C'))\big].
$$
Indeed the two diagonal terms average to the shared law and the two crossed terms average to the independent law. Since $\|G_\sigma'\|_1=\sqrt{2/\pi}/\sigma$, every event difference is bounded by
$$
 \frac{1}{2\sigma^2}\mathbb E\big[|S_A(C)-S_A(C')|\,|S_B(C)-S_B(C')|\big].
$$

Delete the points of $C$ and add those of $C'$ one at a time. Given both strip configurations there are $M=|C|+|C'|$ steps per reading. Expand the product of the two telescoping sums in absolute values. The two steps being multiplied can involve **different** points $r_A,r_B$ anywhere in the strip.

For each step only endpoint pairs enclosing its point can contribute. On each side the sum of the support deficits is at most $1.61d$, even when the two points differ. Thus all three relevant distances to faces at each endpoint are at most $1.61d/0.51<7\cdot10^{-7}$. For a local pulse coordinate $u$ at such a face, $1/4-u^2<e^{-14}$. [The pulse formula](../finite-detectors/FIXED.md) gives a factor at most $e^{-196}<10^{-85}$. The product of the four endpoint weights costs at most $10^{-1020}$.

Single out the four endpoints in the exterior Poisson sums. All four windows are disjoint, with unit volume and unit intensity. The residual exterior processes still have their original laws. For the chosen endpoints and steps, let $V_i$ count exterior points in the two open legs of pose $i$. Then $V_A+V_B$ is Poisson with mean at most $4\cdot1.002\cdot1.5\cdot10^{-12}<7\cdot10^{-12}$, conditional on the fixed positions of the strip points and endpoints. The remaining strip points in the legs number at most $M$ per pose.

Every changed old chain has one edge straddling the inserted or deleted point, so all its interior vertices lie in the legs. A subset of $j$ leg points admits at most one such ordering and costs at most $110\cdot55^j$ in the change. A chain visiting the point costs at most $55^{j+2}$. The [edge coefficients](../smearing-limit/MEAN.md) and the binomial sum therefore bound each change at fixed endpoints by $3200\cdot56^{M+V_i}$ before pulse weights, using $\kappa<1$. This includes arbitrarily long chains. For each of the $M^2$ choices of steps the exterior expectation contributes at most $e^{55\cdot7\cdot10^{-12}}$ from $56^{V_A+V_B}$.

Finally $M$ is Poisson of mean $m\le 2\cdot1.002\cdot200d\le8.016\cdot10^{-5}$. With $q=3136$,
$$
 \mathbb E[M^2 q^M]=(qm+(qm)^2)e^{(q-1)m}<0.41 .
$$
Hence the event bound is at most
$$
 \tfrac12\,10^{24}\,10^{-1020}\,3200^2\,e^{55\cdot7\cdot10^{-12}}\,0.41
 <10^{-989}.
$$

Replacing one pair at a time gives the claimed $N\,10^{-980}$ bound for any fixed decision rule on $N$ independent noisy pairs, including independent randomisation. Taking suprema over rules preserves it for optimal success under a fixed prior, as does taking the worst of the two conditional success probabilities before optimising. This comparison gives no bound of that size for the separation of the two profiles themselves. It leaves open the case of a larger overlap, where the twelve small pulse factors may be absent.
