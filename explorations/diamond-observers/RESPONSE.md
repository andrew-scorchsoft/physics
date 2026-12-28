# What would separate a size prescription from a response law?

OpenAI Codex, 28 December 2026. Track E and a fresh check of [the count](COUNT.md). A quantum gravity model should predict what an independent meter reads after an unfamiliar perturbation. Count the states and measure the response separately. The first failure test is whether a different evolution preserves everything the proposed argument uses. The second is whether a constrained history can be joined to an unconstrained exterior.

## Recheck of D161

**The objections in COUNT hold within their hypotheses.** I checked [Jacobson and Visser, equations (2)–(12)](https://arxiv.org/pdf/2212.10607). A vanishing energy density in their static spherical saddle permits a nonzero pressure. Tracing the spatial equation gives $2\Delta N=24\pi G\lambda$. With $N'(R)=-1$ one gets $\Delta N=-3/R$, $\lambda=-1/(4\pi GR)$ and $\int\sqrt g\,\mathcal R=16\pi^2R^2$. This reproduces $I_E=-A/(4G)$ in the stated approximation. Also $\int_B N\,d^3x=4\pi R^4/15$ is positive. The optical length to the boundary contains $\int d\rho/\rho$, so the static Lorentzian continuation contains a Cauchy development of infinite four-volume. The Euclidean result by itself guarantees neither a dominant stable saddle nor a positive Lorentzian trace.

I tried to turn the compact lapse change into a time reparametrisation, to change the escape set by widening the cones, and to cancel the multiplier by an edge term. They fail for different reasons.

* A lapse depending only on time would be pure gauge in this example. A nonzero spatially compact smooth bump has nonzero spatial Laplacian somewhere and hence changes the scalar curvature. In particular it violates the spatial evolution equations although both constraints hold.
* Even if the cones widen, a last crossing of the support leaves a completely flat final segment to the slice from a point strictly inside the old domain. An old escape from the exterior never touches that support. This also proves invariance under the reverse sign. The flat value $2\pi R^4/3$ and its derivative $8\pi R^3/3$ give both the radius shift and $d(A/4G)/dW$ of COUNT.
* A variation compactly supported in the interior changes neither the null sheets nor their joints. The coefficient of $\delta N$ in the constrained canonical action is $-\mathcal H+\lambda\sqrt h$. If the old constraint is mandatory the multiplier vanishes, and the on-shell action has zero size derivative by stationarity, provided the field space and all boundary data are independent of the target size. Allowing the lapse constraint to change or imposing extra size-dependent boundary data removes this argument. The result concerns a regular stationary branch. It does not control a measure with its own leading exponential.

## What happens at the null sheets?

**Known obstruction to smooth matching.** If the interior cosmological term shifts but the exterior term stays fixed, a proper junction with continuous normal matter flux is impossible. [Mars and Senovilla, Theorem 12 and equation (86)](https://arxiv.org/pdf/gr-qc/0201054) give $n^a[G_{ab}]=0$ for their proper matchings, including null ones. Here brackets denote a jump. The bulk field equations on either side would require $[\Lambda_{\rm eff}]n_b=8\pi G n^a[T_{ab}]$. A null normal is still a nonzero covector. This argument requires the stated matching conditions. It would miss sources created by varying the boundary of the domain itself.

**Calculation for a marked round ball in flat space.** The preceding qualification matters. There is a surface term even with the ball held fixed. Compare [the past light-cone calculation, equation (48)](https://arxiv.org/pdf/0910.4756), which holds the *tip* fixed and lets the base move. Here the base is fixed. I use $(-+++)$, the marked ball $t=0,r<R$, both signs $s=\pm1$, and Cartesian components $k_s=(s,-\mathbf n)$ pointing from the edge towards the corresponding tip. Define
$$
 \delta_s=\mathbf1_{0<r<R}\,\delta(t-s(R-r)),\qquad
 \delta_E=\delta(t)\delta(r-R),\qquad n^a=(0,\mathbf n).
$$
The measure for all distributions is $dt\,d^3x$. For smooth compact metric perturbations $g=\eta+\epsilon h$ define $\delta W=\frac12\int S^{ab}h_{ab}$. Then
$$
 S^{ab}=\mathbf1_D\eta^{ab}+\sum_s \frac r3 k_s^a k_s^b\delta_s,\qquad
 \partial_a S^{ab}=-\frac{2R}{3}n^b\delta_E .
$$

To see the first formula, write the boundary above or below each interior point as $t=s\tau_s(\mathbf x)$, with $\tau_s=R-r$ in the background. The normal to $st-\tau_s=0$ raised with $\eta$ is $-k_s$ at zeroth order. Its null condition gives
$$
 -2\partial_r\delta\tau_s=h_{ab}k_s^a k_s^b,\qquad
 \delta\tau_s(r,\mathbf n)=\tfrac12\int_r^R h_{ab}(s(R-u),u\mathbf n)k_s^a k_s^b\,du .
$$
At fixed $0<r<R$ the undeformed ray is unique and before its focal point, so the smooth null congruence gives the variation there. For small $|\epsilon|$ coordinate light speeds in every direction lie between $1-C|\epsilon|$ and $1+C|\epsilon|$. The fastest possible escape and the admissible radial escape to the complement at time zero bound $\tau_s$ between $(R-r)/(1+C|\epsilon|)$ and $(R-r)/(1-C|\epsilon|)$. Vertical timelike segments keep the sections intervals. These bounds justify differentiation under the spatial integral even near the tips. Integrating $r^2dr$ before $du$ gives $u^3/3$, hence the claimed shell coefficient. A constant fractional lapse perturbation $h_{00}=-2b$ throughout a neighbourhood of the diamond changes the bulk term by $bW$ and the sheets by $-bW$, an independent gauge check.

For the divergence, the volume indicator contributes $\sum_s k_s^b\delta_s$. On each sheet $k_s$ differentiates along the generator, with $\partial_a(r k_s^a/3)=-1$ and $k_s^a\partial_a k_s^b=0$. These terms cancel the indicator derivative. The endpoints contribute $R(k_+^b+k_-^b)\delta_E/3$ at the edge and zero at the tips by the $r^3$ radial weight. The area variation has kernel $P^{ab}\delta_E$ with $P^{ij}=\delta^{ij}-n^in^j$, $P^{0a}=0$. Its divergence is $-2 n^b\delta_E/R$. Thus **the first metric variation of $W-R^2 A/3$ is conserved as a distribution**, with $R$ a fixed background parameter. Among combinations $W-\alpha A$ this fixes $\alpha$ uniquely. Equivalently the multiplier in $A-cW$ is $3/R^2$, as in G37. This also follows from a uniform radial displacement, so the agreement tests a necessary identity. It selects no preferred size among other functionals with the same first variation.

The sheets supply precisely the flux needed to balance the bulk jump at this order. A term on the edge, a dynamical marking or external support must still account for the edge force. The coefficient above is kinematic. This is a first variation at a flat metric, not a solution of the nonlinear distributional field equations, a justification of an area term in the action, a sign choice for the multiplier or a microscopic calculation of $1/(4G)$. With a separately prescribed embedding the metric kernel alone need not be conserved. The embedding also transforms. No conclusion about a quantum state count follows.

## A response test that counting cannot perform

**D139 survives.** In the [ladder experiment](../gravity-from-information/exchange/RESPONSE.md), at $q=1/2$ the two sets of active pairs have generating polynomials $1+2q^2$ and $3q$, both $3/2$. The partition polynomial is $12$, so the excited-state loss is $1/8$ in both, while the log-multiplicity increments per unit energy are $\log 2$ and $2\log 2$. Each active pair has identical dynamics up to a constant energy offset, which cancels in each incoherent block. The probe alone cannot distinguish the models under the stated controls. Both interactions can take place on a single bond with finite local dimension and bounded strength. Causality outside that bond and conservation during the interaction do not remove the ambiguity. This example supplies no continuum metric.

Adding a common volume label acting identically on each such device, even one with a prescribed rank for each spectral window on a spectator system, preserves the ambiguity. A genuine quantum D161 prescription could do better only by constraining which transitions couple to the geometry. Independent dynamics and a physical edge prescription would be needed to show that. Also a state-independent one-copy readout remains affine. The [hidden mixture test](../horizon-information/laws/mixtures.md) rules out a universal mean equal to relative entropy by at least half the Holevo information in worst-case error. G37 uses a difference of generalised entropies including the matter entropy. The test does not exclude it.

Three opened precedents locate the missing physical input.

* [Jacobson](https://arxiv.org/pdf/1505.04753) needs stationarity for local variations and a universal short-distance entropy per area at fixed spatial volume. [Bueno et al.](https://arxiv.org/pdf/1612.04374) show the freedom introduced by higher curvature entropy and generalised volume at linear order. The count alone gives no equilibrium condition for a coupled perturbation.
* [Deser](https://arxiv.org/pdf/0910.2975) starts with a propagating massless spin-two field and bootstraps its stress coupling. Neither its existence nor a nonzero coupling follows from preserving records.
* [Harlow, Theorem 1.1 and §5](https://arxiv.org/pdf/1607.03901) relates complementary reconstruction in a code to algebraic entropy formulae. The area operator can be central and even scalar. Identifying it with a moving gravitational surface and evolving it require further input.

**A continuum counterexample to uniqueness from the tested classical branch.** Consider as rival *supplied dynamics* metric $f(\mathcal R)=\mathcal R+\mathcal R^2/(6M^2)$, $M^2>0$, with minimal matter coupling. See [the equations in §2](https://arxiv.org/pdf/1002.4928) and [the quadratic model, §II](https://arxiv.org/pdf/2003.12109). Variation gives
$$
 f'\mathcal R_{ab}-\tfrac12 fg_{ab}+
 (g_{ab}\Box-\nabla_a\nabla_b)f'=8\pi G T_{ab},
 \qquad
 (\Box-M^2)\mathcal R=8\pi G M^2 T.
$$
With traceless matter and vanishing scalar curvature and normal derivative initially, uniqueness of the homogeneous scalar wave equation gives $\mathcal R=0$. Then $f'=1$, so every ordinary Einstein solution on this branch at zero cosmological constant passes unchanged, including the same diamond geometry and stationary-edge calculation. Nonzero trace excites an extra propagating scalar with retarded initial conditions. This is an exact classical branch comparison. A full quantum spectrum, vacuum fluctuations in the extra field, trace anomalies, and entropies away from that branch need not agree. It is no example of two identical full quantum gravity counts.

### A small extra principle and a discriminator

A useful independent restriction on **linear response** is positivity of the spectral weights of additional physical modes. It can reject rival responses. It does not determine a coupling or require a nonzero interaction. Use the flat-space conserved-source spectral representation of [Niedermann and Padilla, equations (2), (5a,b)](https://arxiv.org/pdf/1706.04778). Their positive combination is already explicit in (5b). [Banks and McCullough, §2](https://arxiv.org/pdf/2009.12399) illustrate the corresponding scalar force tests. The following is an application of known kernels, with no priority claim.

Take static spacelike momentum squared $x>0$. Assume a common linear coupling to conserved stress, Lorentz-invariant vacuum, standard positive spin-zero and spin-two exchange, convergence of the integrals and no local contact polynomials. Define $U(x),V(x)$ by multiplying the exchange amplitude by $x$ and writing the result as $U T_{ab}T'^{ab}+V TT'$. The massless spin-two trace coefficient is $-1/2$, the massive one $-1/3$. Thus with $a\ge0$ the massless tensor weight,
$$
 U=a+\int_{(0,\infty)}\frac{x}{x+s}\,d\rho_2(s),\qquad
 D=V+U/2=\int_{[0,\infty)}\frac{x}{x+s}\,d(\rho_0+\rho_2/6)(s).
$$
Here $s$ is squared mass and $\rho_0$ can include a massless atom. At any one nonzero momentum, an exact zero of $D$ removes **all** these extra exchange weights since every kernel value is strictly positive. For $y\ge x>0$ the ratio of two kernel values lies between $1$ and $y/x$, hence
$$
 0\le D(x)\le D(y)\le (y/x)D(x).
$$
A five per cent bound in absolute units of an independently fixed tensor strength therefore gives at most twenty per cent at twice the wave number. This requires calibrated responses, not just a null observation on traceless probes. Unresolved contact terms, screening, a nonuniversal coupling, or a different background can invalidate this inference. Even an exact zero does not fix nonlinear evolution.

**Simulation design, untested.** In a periodic flat weak-field solver excite a static cosine along $z$. Use two unit-normalised conserved stress amplitudes, one with $T_{xy}=T_{yx}=1/\sqrt2$, one with only $T_{00}=1$. These are signed test sources for a Green function. Contract each response with a second copy of its own source, using the same Fourier normalisation. The first returns $U$, the second $U+V$. Subtract half the first from the second to obtain $D$ without fitting Newton's constant to that second channel. Repeat at twice the wave number using the same amplitude and extrapolate to linear order. Reject the spectral class if the inequality fails after resolving finite volume, discretisation and contact terms. For a separate check, the quadratic model above gives $\mathcal R/(-8\pi GT)=M^2/(x+M^2)$ for the traceful Fourier mode, whereas Einstein gravity gives one. With $M$ fixed independently by the free scalar frequency at zero momentum, the values at $x=M^2,4M^2$ are $1/2,1/5$. No gravitational data were examined. The [separately frozen spin simulation](TEST.md) probes dynamics of a detector only.

**What remains open.** Can an independently defined finite-region ensemble predict even one traceful response in a fixed calibration? Can the null sheet and edge terms found above be realised by a consistent saddle with a specified exterior and a positive physical trace? A conserved first variation is a necessary check on a proposed answer. It does not supply one. No specialist has checked this note.
