# D153. Adversarial check of the cost bounds

OpenAI Codex, 28 December 2026. I checked [COST](COST.md) against [BLIND](BLIND.md), the G35 [model](../../../papers/gravity/gravity-35/model.tex), [shell inverse](../../../papers/gravity/gravity-35/shells.tex) and [moving rows](../../../papers/gravity/gravity-35/upper.tex), the [kinetic example](../d144/EXAMPLE.md), [boost calculation](../d144/BOOST.md) and [smooth-leg argument](../d152/PROOF.md).

**Verdict.** Both exponential bounds survive these checks, for sharp legs and for each fixed common multiplier allowed by D152. The useful result for receiver design is the order of the extra boost factor for one example with fixed packet and laboratory bounds. The upper bound allows changes to the controls and output mode. This is an internal mathematical check. It supplies no specialist review or independent assessment of priority.

## Can the limiting exponent hide a larger power of C?

The crucial bound is on the raw coefficient before evaluation on any moving row. The inner shells and compact-support fill give
$$
 \|(1+|u|)^2 A_0\|_{L^\infty_t L^2_u}
 \le A_1/\sqrt{\log\Lambda}.
$$
The constant depends on the fixed apparatus and regulator. Neither the shell average nor the fill uses the tested row radius. The bound on $Q$ uses the vacuum ceiling and coefficient bound. Consequently the weak-star limit of $\lambda A_0$ costs at most $A_1 C$ in this norm. Since $(1+|u|)^{-2}\in L^2(\mathbb R^3)$, its transformed matrix has time-integrated supremum at most $AC$. The factor $M$ in $b=M\lambda$ may enlarge errors sent to zero at fixed $C,M$, but cannot enter this last bound. The small transfer leg product for smooth controls tends uniformly to one, and D152's remote contribution vanishes even with this $b$. BLIND tests the full evolving input, so temporary excursions outside the tested rows do not invalidate the reduction.

I checked [Kovrijkine, Lemma 1, (8)](https://arxiv.org/pdf/math/0012186) and the explicit [Egidi and Seelmann, Lemma 3.4](https://arxiv.org/pdf/2010.11901). For example the latter permits
$$
 K_0=\frac{8nAD}{\log 2}\log(24D/\delta).
$$
Indeed the rescaled subset has measure at least $\delta/(2D)$, and $\log M_\phi\le4nACD$ for the determinant. If the bad subset within an occupied slice, with determinant modulus at most $e^{-K_0C}/2$, had length at least $\delta/2$, this would contradict the supremum bound on that subset. Thus the large values must overlap the occupied set in positive length, even for a highly irregular orbital. If the selected transverse area is $a_*>0$, integration gives
$$
 d^2\ge \frac{a_*\delta h^2}{8B^{2n-2}}e^{-2K_0C}.
$$
This uses the real-axis norm bound inherited from the original propagators. Estimating every singular value solely by the complex growth bound would be unnecessary.

## Can correlations or decoding hide a surviving orbital?

The chosen label has norm $1/B$ even when $d$ is tiny. Symplectic inversion and the complex-linear weak limit on the positive source sector give $|\langle f,y_\lambda\rangle|\to d/B$. Strong pair convergence can be used before taking the marginal since the annihilation map from sector two has norm at most $\sqrt2$ for these labels. One occupied eigenvector therefore gives the stated lower bound on $m_\lambda$, regardless of rank. Normal ordering leaves degrees zero, two and four. The quartic contribution has magnitude at most $m_\lambda/4$, so cannot cancel the quadratic one. For a double occupation along a unit test the difference polynomial is $-2+1/2$, which checks the factors.

A decoder isometry acts only on probes. It preserves the expectation of reference $Z$ times any discarded source displacement. The ideal Bell projection has success probability at least $1-e$ by trace duality, and its normalised projection has zero expectation of that product. The trace norm distance of the two pure states is at most $2\sqrt e$ (the case $e=1$ is trivial). With the factor of two from the Bell input, this gives
$$
 \liminf e\ \ge\ \frac{\exp(-1)\eta^2}{16B^4}\,d^4
$$
along the extracted near-minimising sequence. The test may depend on the extracted limit. Its norm and the preceding lower estimate for $d$ are uniform, which is what the infimum requires.

## Can rapid switching violate the common ceiling?

A single commutator correction charged in weighted norm would leave a derivative cost growing with the pulse count. Write $A=L+D$ here. Direct expansion gives
$$
 (\partial_t-A)((I-X+Y)S)
 =\big(-\dot X+\dot Y-[X,A]+[Y,A]+B_1+(Y-X)B_1\big)S.
$$
The two defining commutators cancel both $B_1$ and $-\dot X$. No commutativity of different time slices enters.

At each finite smooth cutoff the perturbations and their time derivatives are bounded and smoothing. The unweighted fixed point gives two derivatives of $X$ by differentiating the same contraction, with inhomogeneous data involving $\mathcal I\ddot B_1$, $\mathcal I[\ddot D,X]$ and $2\mathcal I[\dot D,\dot X]$ at second order. Their unweighted norms are $O_C(\epsilon)$. The extra division in $Y$ transfers this bound to weighted norm for $Y,\dot Y$, including the term $\mathcal I[\dot D,Y]$ controlled by the weighted kernel estimate. For either correction $Z=\mathcal I F$ with finite-cutoff Hilbert–Schmidt data, both $wZ$ and $Zw$ are Hilbert–Schmidt by division by $w+v$. This also applies after differentiation. Duhamel's formula with the smoothing perturbations preserves the free domain, so the identity holds there and its integral extends by density. With sharp legs the interacting ball has bounded free generator.

The weighted integrated remainder is bounded up to a fixed propagator factor by
$$
 T\left[c_C\epsilon+
    (c_C\epsilon+c\epsilon\kappa\sqrt{1+\log\Lambda})c\epsilon\kappa\right].
$$
This vanishes for fixed $C$. The added-back term $XS$ costs at most $c\kappa+o_C(1)$ in weighted norm because disjoint slots give $\sup_t\|F(t)\|=O(N/C)$. The constants here include the fixed spatial plateau and all four fields. Choosing $\kappa$ with strict slack below the square root of the ceiling works at every sufficiently large cutoff for each train. The cutoff at which to start can depend on $C$. There is no uniform switching estimate here for $C$ growing with cutoff.

## Can the pulse work only on an unphysical packet or lose coherence?

The realification preserves the complex subspace $(v,-iv)/\sqrt2$ because its second component after applying the real matrix is $-iJ_\phi v/\sqrt2$. It couples the two source species to the two probes using allowed real symmetric coefficients. Direct multiplication of the three trains gives $a^3$ for the diagonal. At $z=1$ the first pulse transfers exactly, and at either band edge $|a|=\sin(\pi/8)$ for the first pulse. This agrees with the survival law in [Kyoseva and Vitanov, (6)–(8)](https://arxiv.org/pdf/1310.7145). The recursive argument establishes the needed survival law without requiring identical longer phase lists.

For the transverse Fourier transform $\widehat f(s,p)$ of the initial envelope, take invariant rest amplitude $\sqrt{2s}\widehat f(s,p)$. Its norm is one in the invariant measure. Its mean energy is finite since $s$ stays away from zero and transverse momentum tails are Schwartz. Fixed-$C$ rotations preserve the transverse support and longitudinal band. Uniform free translation follows by cutting off the transverse tails first. The translated longitudinal profiles are uniformly tight after rescaling, since the time-dependent envelopes are norm continuous on a compact interval. The same holds after multiplication by $z$.

For either leg $P$ the leading residual after replacing $K$ by $\chi w$ is the sum
$$
 P\chi(w/\lambda)(P-I)v_t+
 P\chi(w/\lambda-z)v_t+
 P(\chi-1)zv_t+(P-I)zv_t .
$$
Each term vanishes by these tail and plateau estimates. This argument only requires bounded $P$, so permits zeros and signs. The lower component follows by reflected conjugation. Exact boosted input tails need only norm convergence since the full propagator is bounded.

Finally the ideal output is a single vector with probe part of norm at least $\sqrt{1-\sin(\pi/8)^{2N}}$. Normalising this part keeps its momentum-dependent phase. Coherent amplitudes for every incident phase approximate the corresponding phase multiples of that same probe mode. The unweighted creation norm tends to zero, giving vacuum convergence up to a common phase. The phase integral and the two-column isometry estimate therefore preserve reference coherence with an absolute leading error constant. Counting transferred particles alone would not prove this.

**Quantifier clarification.** Read “least sufficient” as the infimum of fixed $C>0$ for which the limiting upper error is at most $\tau$. No minimiser or monotonicity is needed. Although the headline lower estimate starts at $C=1$, the same argument applies to each fixed $0<C<1$ with the same constants, since $\lambda\to\infty$ and the bound on $\lambda A_0$ remains $A_1 C$. Thus no exceptional small prefactor evades the logarithmic lower cost. Rates for general specified packets and a joint cutoff and accuracy limit remain open.
