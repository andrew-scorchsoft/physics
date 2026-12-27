# D97 · Can the sign be recovered without the density?

**Kill tests.** The marked order is unchanged by a constant metric rescaling with a compensating change of density. Any claim for an absolute length must fail. Also, the number of points is a statistic of the very same process. Plugging a random retention rate into a variance theorem for fixed rates without a dependence argument would leave a gap.

**Focused search, 27 December 2026.** Following [the search for the observable](orderfinal.md), I checked web and arXiv full text for horizon molecules, unknown sprinkling density, normalised volume, order and scale, signs of null expansion, thinning, relative curvature and single-sprinkling inference, including indexed GitHub and Zenodo and results from the past month. [Barton et al. §6](https://arxiv.org/pdf/1909.08620#page=29) scale counts with the discreteness length. The [December candidate, Summary for specialists, items on smoothing and rank](https://evidencepress.org/releases/horizon-molecules-single-sprinkling/) gives smoothing at prescribed effective density and two visible curvature combinations for ordinary molecules. [Eichhorn, Gamito and Stokes §IV.2.3](https://arxiv.org/html/2605.06813v1) estimate signs in 1+1 dimensions by averaging ladder measurements over many sprinklings. I found no earlier example of estimating this transverse sign without supplied density on one labelled four-dimensional sample. Treat the following as a statistical corollary of the mixed response, not a separate priority claim.

## A dimensionless measurement

Use [the same geometry, labels, complete caps, counts and contrast](observer.md). Let the fixed observation region have unknown four-volume $0<V<\infty$. Write $N$ for the total sample size, $\nu=\rho V$ for its unknown Poisson mean, and $U_k$ for the conditional average of $Y$ at retention $1/k$. Set the answer to zero for $N=0$. Otherwise take
$$
 k=2^{\lfloor(\log_2 N)/3\rfloor},\qquad
 Z=\frac{(k/N)^{1/4}}{c}\, b\cdot(4U_{16k}-U_k).
$$
This uses no dimensionful input. For fixed geometry as $\nu\to\infty$,
$$
 \mathbb E|Z-\mathcal E/V^{1/4}|^2=O(\nu^{-1/3}).
$$
Thus taking the sign of the count contrast suffices for either strictly nonzero sign. At dimensionless margin $m>0$ the error probability is $O(\nu^{-1/3}/m^2)$. To include an exactly zero answer, report zero if $|Z|\le N^{-1/12}$ and otherwise its sign. This is pointwise consistent for all three possibilities.

**Proof.** For a deterministic integer $j$ put $X_j=(j/\rho)^{1/4} b\cdot(4U_{16j}-U_j)/c$. The one-sample estimate gives $\mathbb E|X_j-\mathcal E|^2=O((j/\rho)^{1/2}+1/j)$. On $G=\{\nu/2\le N\le2\nu\}$ the possible values of $k$ lie between $(\nu/2)^{1/3}/2$ and $(2\nu)^{1/3}$ and include at most two powers of two (the ratio of the endpoints is less than four). Bound $\mathbf1_G|X_k-\mathcal E|^2$ by the sum of the two deterministic squared errors. Their unconditional expectations are $O(\nu^{-1/3})$ for fixed $V$. On $G$,
$$
 Z = V^{-1/4}(\nu/N)^{1/4} X_k .
$$
The extra factor $(\nu/N)^{1/4}$ is bounded and differs from one by at most $C|N-\nu|/\nu$, which contributes $O(\nu^{-1})$ in squared error after splitting off $\mathcal E$. No independence of $k$ and the scores is used. Off $G$, $|Z|\le C N$ since $k\le N$ and every component counts at most one per retained anchor. Cauchy–Schwarz, the Poisson fourth moment and exponential Poisson tails make this contribution exponentially small. The sign assertions follow from the second moment, using $N^{-1/12}\asymp \nu^{-1/12}$ on $G$ for the zero test.

**Sharp limitation.** Under $g\mapsto a^2g$, $\rho\mapsto a^{-4}\rho$, $a>0$, the point process has exactly the same measure, order and labels. The unit normal expansion scales by $a^{-1}$ and the cut area by $a^2$, so $\mathcal E\mapsto a\mathcal E$ and $V\mapsto a^4V$. The absolute nonzero integral is unidentifiable. The measured ratio is invariant. This statement concerns an unknown constant density. Arbitrary smooth variation across spacetime would permit a nonconstant conformal rescaling, which need not preserve the expansion sign.

**What fails under an unknown positive spacetime density field.** In a smooth example write $L=N_{\rm slice}-e$ for the transverse null normal and choose a smooth defining function $u$ for the horizon near the cut with $Lu=1$ there (divide any defining function by its nonvanishing transverse derivative). With a compactly supported smooth cutoff $\chi$ equal to one near the cut, take $f=d\chi u$ for any constant $d$. The replacement $(g,\rho)\mapsto(e^{2f}g,\rho e^{-4f})$ preserves order, both labels, the intrinsic horizon metric and the full Poisson law. The cut area form transforms by $e^{2f}$ and the normal by $e^{-f}$, so the expansion becomes $e^{-f}(\theta_L+2Lf)=\theta_L+2d$ on the cut. This is the usual [Nielsen–Faraoni transformation, Eqs. (50)–(53)](https://arxiv.org/pdf/1103.2089#page=12). Thus two observationally identical models can have opposite signs even with the same intrinsic horizon. No field equations are imposed. In spherical symmetry one may choose the defining function and cutoff spherically symmetric.

**Search after calculation.** Repeated the query for dimensionless curvature ratios, dyadic thinning from cardinality and expansion signs without density, and checked the conformal transformation against the cited source. No claim of priority for the scale ambiguity or the conformal formula.
