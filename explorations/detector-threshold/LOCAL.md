# An intensity perturbation of the random geometry

D73 · 27 December 2026 · Local alternatives

A lab-fixed gain changes the signal [at first order](ANISOTROPY.md). A different test changes the sprinkling itself. Can the law of the detector detect an angular variation of the density at the scale where the full point pattern can detect it?

Let $D_0$ be a fixed bounded lab region containing the causal hull for every orientation. Use the **same nominal** $\rho,h,\epsilon$, weights, normalisation and windows in both models. Write $P$ for the homogeneous Poisson law and $P'$ for the Poisson law with intensity
$$
 \rho(1+u(x)),\qquad u(x)=g(x)/\sqrt\rho,\quad x\in D_0,
$$
where $g$ is bounded, deterministic and real. Require positive intensity. One example is a transverse quadrupole cut off in a cylinder. The conclusion allows any such $g$. All norms of $g$ use lab volume. In particular this is a vanishing relative perturbation. It need not be invisible to an observer with the entire sample.

**Claim.** For a cube reading, a single aligned quartic reading, a uniform grid or a continuous angular mean of the latter, put $Y=(S-\mathbb E_P S)/\operatorname{sd}_P S$. Throughout the logarithmic band, under $P'$,
$$
 Y\ \Longrightarrow\ \mathcal N(0,1),\qquad
 \mathbb E_{P'}Y\to0,\qquad\mathbb E_{P'}Y^2\to1.                 \tag{1}
$$
The same holds for the [directional estimators and isolated quadrupole](ANISOTROPY.md) there with the bounds on gains and weights in their displayed constructions. Thus the original transition probabilities and relative noise asymptotics still apply. The absolute mean shift is also $O_\eta(L^{-1+\eta})$ for every $\eta>0$, even where the standard deviation grows. We claim no exact monotonicity or bias cancellation at finite density under $P'$.

## 1. What a finite change of measure gives

Put $\nu(dx)=\rho\,dx$. The likelihood ratio on this finite box is
$$
 D=\exp\{\int\log(1+u)\,dN-\int u\,d\nu\},\qquad
 \mathbb E_P D^p=\exp\int[(1+u)^p-1-pu]\,d\nu .
$$
This follows by conditioning on the number of points. Thus $\mathbb E_P D^2=e^{\|g\|_2^2}$ exactly. For any square-integrable reading $A$ and any event $E$,
$$
 |\mathbb E_{P'}A-\mathbb E_P A|\le
 \operatorname{sd}_P A\sqrt{e^{\|g\|_2^2}-1},\qquad
 P'(E)\le e^{\|g\|_2^2/2}\sqrt{P(E)}.
$$
In particular even outside the logarithmic band the cube recovery and escape assertions in probability transfer. The converse for convergence in probability follows by the same bound with reversed laws, since $\int u^2/(1+u)\,d\nu$ stays bounded for large $\rho$.

## 2. Why there is no limiting shift

Write $U=\int u\,d(N-\nu)$. Then $\log D=U-\|g\|_2^2/2+o_P(1)$ by Taylor expansion, using $\int |u|^3 d\nu\to0$ and $\int u^4d\nu\to0$. In boosted smearing coordinates $\nu=L^2 dx$, $\sqrt\rho=LT^2$ and $U=(L/T^2)\int w\,dM$, where $M=L^{-2}(N-\nu)$ and $w$ is $g$ pulled back to this box and zero elsewhere. The boosted integration box can be enlarged to include $D_0$ with volume $O(T^4)$ and the same time filtration.

Use the [retained integral](REDUCTION.md) $F=\int Z\,dM$ with variance $s_F^2=L^{2+o(1)}$, where for a single term $Z(q)=\int B(q,p)H(p)\,dM(p)$. For angular averages use the corresponding linear combination of the terms with bounded total variation, as in [MITIGATION](MITIGATION.md). The centred retained part of $Y$ equals $F/s_F$ up to a positive deterministic factor tending to one. Its cross bracket with $U$ has the factor
$$
 \frac{\epsilon L}{T^2 s_F}\int w(q) Z(q)\,dq.
$$
The integral has second moment at most
$$
 \epsilon\int \mathbb E H(p)^2
     \left|\int w(q) B(q,p)\,dq\right|^2 dp
 \le L^{6+o(1)}
$$
by the stochastic isometry, the uniform fourth-moment bound and $\|E\|_1\le L^{2+o(1)}$ for the common envelope in [GAUSSIAN](GAUSSIAN.md). Interchange of the integrals follows first for simple functions and then by the same norm bound on the finite box. Apply the triangle inequality for combinations. As $T=L^{1+o(1)}$ the cross bracket tends to zero in mean square. Orthogonality of the first and higher orders alone would not give this conclusion.

The score has deterministic bracket $\|g\|_2^2$ and expected sum of fourth powers of jumps $\int u^4 d\nu=o(1)$. Thus the stopped exponential argument of [GAUSSIAN §6](GAUSSIAN.md#6-the-last-bracket-and-the-normal-limit) applies to any real linear combination of the two normalised martingales, omitting the score when $g=0$. Their terminal values converge to independent centred normals, with variances one and $\|g\|_2^2$. Weighting by $D$ preserves the first normal marginal by independence, the likelihood expansion and the uniform second-moment bound on $D$. This is the usual local change-of-law argument, see [comparators](PRIOR4.md). The reduction error tends to zero in probability under both laws by §1. This proves the distributional part of (1). Conversely, under $P'$ the score has limiting mean $\|g\|_2^2$ and limiting variance $\|g\|_2^2$, directly from the Poisson formulas. For nonzero $g$ in $L^2$ the score therefore has a shifted limit, while the standardised reading has the same limiting distribution function. This does not imply total variation convergence or rule out arbitrary density-dependent tests of the scalar.

## 3. Why the second moment also transfers

For $F/s_F$, the fourth-moment inequality in [GAUSSIAN §3](GAUSSIAN.md) gives a bounded fourth moment under $P$. Its normalised bracket tends to one in $L^2$ and the fourth jump sum has vanishing expectation. Since $\mathbb E_P D^4$ stays bounded by §1, Hölder gives bounded third absolute moment under $P'$. To transfer the **remainder** in mean square one needs an additional estimate.

For any Poisson chaos expansion $A=\sum_{n\ge0} I_n^\nu(f_n)/n!$ in symmetric kernels, with $I_n^\nu$ the multiple integral against $N-\nu$ off the diagonals, one has for $b>0$
$$
 \mathbb E_{P'}A^2\le
 \exp(\|g\|_2^2/b)
 \sum_{n\ge0}\frac{(1+\|u\|_\infty+b)^n}{n!}\|f_n\|^2_{L^2(\nu^n)}. \tag{2}
$$
This estimate also follows from [Le’s sharper affine composition norm](PRIOR4.md). For a finite expansion substitute $N-\nu=(N-\nu')+u\nu$ with $\nu'=(1+u)\nu$. Its order-$j$ kernel becomes $\sum_{m\ge0}\int f_{j+m}(\cdot,y)\prod u(y_i)d\nu^m(y)/m!$. Diffuse intensity removes all deterministic diagonal terms. Take norms in $\nu'^j$ and use Cauchy–Schwarz in the contracted variables. Then square the sum in $m$ by Cauchy–Schwarz with weights $\|g\|_2^{2m}/(b^m m!)$, treating $g=0$ directly. The two factors after extracting $(1+\|u\|_\infty)^j$ are $e^{\|g\|_2^2/b}$ and $\sum_m b^m\|f_{j+m}\|^2/m!$. Sum with $1/j!$ and use the binomial theorem. Truncation followed by Fatou along an almost surely convergent subsequence proves (2). Compare [Last, Corollary 6.2](https://arxiv.org/pdf/1203.3181#page=17) for the corresponding mean perturbation.

Apply (2) to the physical centred remainder **before** standardisation. Its order-$n$ squared norm contribution is exactly $\epsilon^n c_n(T)$ with $c_n(T)\ge0$ independent of $\epsilon$. Indeed, after undoing the tilt and the two $L^2$ field scalings, the retained terms are precisely the undiscounted patterns with marks $2,\ldots,n-1$ visited at orders $n\ge3$, including the single common visit for $n=3$. This selection is independent of density, by [REDUCTION](REDUCTION.md). The remaining signed kernels, including linear combinations taken before squaring, have the same property. More explicitly, for the undiscounted remainder kernel $R_{n,T}$ the symmetric kernel in (2) is $\kappa T^{-6}\epsilon^n R_{n,T}$ extended from the ordered simplex by permutation. Only the auxiliary homogeneous comparison below changes the count weights, intensity and prefactor together according to their definitions. It freezes $T$, angular weights, gains and grids. In the actual perturbed experiment the count weights and normalisation stay nominal.

Set $b=(\log L)^{-1/2}$ and $c=1+\|u\|_\infty+b$. The series on the right is exactly the homogeneous remainder variance at $\epsilon'=c\epsilon$ with the same $T$. The new $X'=\sqrt c X$ stays in the logarithmic band, and $X'-X=o(\log L)$. In this band the nominal standard deviation is $L^{-1+o(1)}e^{\gamma X}$ for the corresponding geometry and every stated statistic. At $X'$ the physical remainder norm is at most
$$
 L^{-1+o(1)}+L^{-2+o(1)}e^{\gamma X'}
$$
by the reduction estimate, uniformly over these weights. The likelihood factor in (2) is $L^{o(1)}$. Relative to the nominal standard deviation, both terms therefore vanish even after the change of measure, since $\gamma X$ is at least a fixed positive multiple of $\log L$. This gives an $L^2(P')$ error tending to zero in $Y$, finishing (1).

Fixed relative intensity changes are outside this argument. The order of limits is essential. In particular we have not proved that the same crossing survives a fixed angular modulation of the geometry, or an anisotropic propagation law.
## 4. An absolute mean bound even on the noisy side

Allow $g=g_L$ with $\|g\|_2^2=o(\log L)$, bounded at each $L$, keeping the intensity positive. Write $\sigma(T,\epsilon)$ for the homogeneous standard deviation at the indicated settings and freeze the angular design. Then for every fixed $0<\alpha<1$,
$$
 |\mathbb E_{P'}S-\mathbb E_P S|
 \le \sigma(T,\alpha\epsilon)\sqrt{\exp(\|g\|_2^2/\alpha)-1}.
$$
To see this, take the order-zero part of the translated **centred full reading** in (2). Cauchy–Schwarz on $\sum_{n\ge1}\langle f_n,u^{\otimes n}\rangle/n!$ assigns $\alpha^n$ to the squared kernel norms and $\alpha^{-n}$ to the squared profile norms. The two factors are exactly those displayed, by density independence of the ordered kernel. The likelihood is square integrable at each $L$, so truncation is justified. Equivalently, rescale both reference intensities by $1/\alpha$ and compute both readings with the corresponding auxiliary count weights and prefactor. In the mean chain, a vertex gives $(1+u)dx/\epsilon$ in smearing units, an edge gives $\epsilon k(\int_{\rm diamond}(1+u)dx)$ and the front contributes $\kappa T^{-6}\epsilon$. These powers cancel, leaving each mean unchanged. The first inequality of §1 now uses the score $g/\sqrt\alpha$.

Given $\eta>0$ choose $\alpha$ so that $\gamma\sqrt\alpha X\le(\eta/2)\log L$ on the band. The auxiliary point stays in another compact logarithmic band. The first factor is at most $L^{-1+\eta/2+o(1)}$, and the second is $L^{o(1)}$ or smaller. Thus the absolute shift is $O_\eta(L^{-1+\eta})$. The next section controls the law as well if the relative modulation is uniformly small.
## 5. Even when the full sample can separate the laws

In fact (1) continues to hold if $g=g_L$ satisfies both
$$
 \|g\|_2^2=o(\log L),\qquad \|u\|_\infty=o(1).                  \tag{3}
$$
For example take $g=(\log L)^{1/4}g_0$ for any fixed bounded nonzero profile in $L^2$. Now the score $U$ has means zero and $\|g\|_2^2$ under the respective laws, and variances $\|g\|_2^2$ and $(1+o(1))\|g\|_2^2$. A test that compares the score to $\|g\|_2^2/2$ has both errors tending to zero by Chebyshev. Yet every threshold applied to the standardised scalar reading has the same asymptotic acceptance probability under the two laws, uniformly over thresholds by continuity of the limiting distribution. The example requires knowing the profile for the score test.

The likelihood need no longer be bounded in $L^2$, but $\mathbb E_P D^2=L^{o(1)}$. In §3 choose $b=\sqrt{(1+\|g\|_2^2)/\log L}$. Both $b=o(1)$ and $\|g\|_2^2/b=o(\log L)$ hold. Thus (2) still transfers the remainder in mean square. The joint Gaussian argument for a fixed profile needs replacement.

Write $j=\epsilon Z/s_F$, so the retained, normalised integral under $P'$ equals a martingale $\int j\,d(N-\nu')$ plus $C=\int ju\,d\nu$. The latter is the mixed bracket from §2. In smearing coordinates let $m(p)=\int w(q)B(q,p)dq$. We have $\|w\|_2=T^2\|g\|_2\le L^{2+o(1)}$. The common convolution envelope gives $\|m\|_2\le L^{4+o(1)}$ by Young and $\|m\|_\infty\le L^{3+o(1)}$ by Cauchy–Schwarz. By GAUSSIAN (5) and the uniform fourth-moment estimate,
$$
 \mathbb E_P C^4
 \le L^{-16+o(1)}
   [\epsilon^2\|m\|_2^4+\epsilon^3\|m\|_2^2\|m\|_\infty^2]
 \le L^{-4+o(1)}.
$$
Here $C=(\epsilon L/(T^2s_F))\int mH\,dM$ for one component, with the same estimate by the triangle inequality for angular combinations. Thus $\mathbb E_{P'}C^2=o(1)$.

The old bracket $V=\int j^2 d\nu$ satisfies $\|V-1\|_{L^2(P)}\le L^{-1+o(1)}$ by the bracket bounds. Cauchy–Schwarz with $D$ transfers this to $L^1(P')$. Since $|V'-V|\le\|u\|_\infty V$ for $V'=\int j^2d\nu'$, the new bracket tends to one in $L^1(P')$. This proves the second-moment assertion by isometry and the estimate for $C$. Finally $\int j^2\min(1,|j|)\,d\nu'$ tends to zero in $P'$ probability. Under $P$ its expectation is at most $(1+\|u\|_\infty)(\mathbb E_P\int j^4d\nu)^{1/2}\le L^{-3+o(1)}$ by the fourth moment of $Z$, and the event bound of §1 applies. The integral is bounded by $V'$, hence converges in $L^1(P')$. This controls the Taylor error in the stopped characteristic function argument of GAUSSIAN §6 (use the quadratic bound on jumps above one). It proves the normal limit under $P'$ and finishes (1) under (3).

This argument concerns the logarithmic band. For a growing score norm the probability bounds of §1 no longer give automatic transfer of every event outside that band.
