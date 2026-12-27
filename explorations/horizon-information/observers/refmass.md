# D97 · Check of the unknown-density and compactness results

**Verdict.** Both calculations stand for a fixed regular observation window of positive finite four-volume and homogeneous Poisson sampling. For the mass formula assume a spherically symmetric spacetime near the orbit sphere with a symmetry-invariant slice. Intrinsic roundness alone does not force the two expansions to be constant.

**Coefficients.** I integrated the flat and linear terms directly as polynomials in the displayed cap coordinates, subtracting the both-far contribution from the unrestricted-middle one before integrating the mixed row. In the order $H_1,H_2,M_2$, I get stripped areas $(2/5,3/14,1/210)$ and curvature matrix
$$
R=\begin{pmatrix}
-21/50&-21/50&-7/20\\
-101/400&-81/400&-133/480\\
-13/1200&-13/1200&-7/2400
\end{pmatrix}.
$$
Its determinant is $-77/600000$. The rows $(0,0,1)R^{-1}$ and $(0,2,-1)R^{-1}$ are $(-325/77,0,1800/11)$ and $(-7180/231,40,3000/11)$. The radial integrals supply the same $c$ as in [the estimator](observer.md) and $D_A=\sqrt3/10$. Increasing the number of colours by a factor of 16 doubles $h$, so the two area terms in $4U_{16k}-U_k$ cancel in expectation at fixed $k$ to leading order.

**Random scale.** The raw variance bound allows inserted anchors in one another's caps. Conditional averaging over $j$ independent colour classes gives the stated bound for deterministic integer $j$. It would be unsafe to assert this independence conditional on $N$. On the good event the ratio of extreme admissible dyadic scales is at most $2\cdot4^{1/3}<4$. Summing the unconditional squared errors of at most two deterministic candidates works even at a rounding boundary. For either expansion or the area, write the normalisation error as
$$
(\nu/N)^q (X_k-x)+[(\nu/N)^q-1]x,
\qquad q\in\{1/4,1/2\},
$$
ignoring the fixed power of $V$. The second term costs $O(\nu^{-1})$ in mean square on the good event. The first costs $O(\nu^{-1/3})$. Every score is bounded by $N$ before averaging, so the Poisson tail argument works for all three measurements. The zero threshold costs at most $O(\nu^{-1/6})$ error probability at a true zero. The fixed nonzero margin bound applies to the unthresholded sign. These are pointwise statements at fixed geometry.

**Compactness.** With $L_+\cdot L_-=-2$, the product $(L_+r)(L_-r)=-g^{-1}(dr,dr)$. Thus $\mathcal E_+\mathcal E_-/(16\pi A)$ equals this product. This agrees with [Hayward, Eq. (4)](https://arxiv.org/pdf/gr-qc/9408002#page=4) after adjusting the null normalisation. Minkowski space gives $1-1=0$. A marginal sphere gives one. The factors of $k/N$ cancel exactly. Positivity of the limiting normalised area and a union bound justify both the fixed-tolerance bound and $O_{\mathbb P}(\nu^{-1/6})$ error, even with a fixed fallback at a zero denominator. No moment bound on the ratio follows from this argument. A spatially varying boost generally invalidates the product of integrated expansions.

**Conformal test.** [Nielsen and Faraoni, Eqs. (50)–(53)](https://arxiv.org/pdf/1103.2089#page=12) give the fixed-vector shift $L\log W$ for $W=e^{2f}$, followed here by the null normal rescaling $e^{-f}$. The proposed $f$ vanishes along the whole marked horizon, leaving its intrinsic metric and the generator expansion there unchanged. It yields $Lf=d$ at the cut. The density factor $e^{-4f}$ cancels the four-volume factor pointwise, including the total count law. With nonzero generator expansion $\theta_+$, the compactness changes by $r^2\theta_+d/2$, even at fixed cut area. If $\theta_+=0$ this particular deformation leaves compactness one while still shifting the other expansion. Specify an arbitrary smooth positive **spacetime** density field. The example need not be time-independent in a prescribed slicing.

**Targeted final search, 27 December 2026.** Web and arXiv full-text searches, including indexed GitHub and Zenodo and a past-month check, combined Misner–Sharp, Hawking or quasi-local mass, compactness, trapped spheres, null expansion, causal order, sprinkling, unknown density, horizon molecules, closed HRV and single-sprinkling inference. [Barton et al., §6.2](https://arxiv.org/pdf/1909.08620#page=30) give ordinary count contrasts with a discreteness scale. The [December candidate, specialist summary, smoothing and rank](https://evidencepress.org/releases/horizon-molecules-single-sprinkling/) treats the two accessible combinations. [Eichhorn, Gamito and Stokes, §IV.2](https://arxiv.org/html/2605.06813v1) average a ladder statistic over many sprinklings. We found no earlier example of estimating spherical compactness from the mixed count and two ordinary counts on a single marked sample of unknown constant density. The continuum identities and the counting observable already have antecedents. See the [prior implementation check](orderfinal.md). This targeted check cannot rule out earlier work outside indexed sources.
