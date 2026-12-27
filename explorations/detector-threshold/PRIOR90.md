# Can the receiver detect a change confined to the gap?

D90 · Independent search · 27 December 2026 · [D87 search](PRIOR87.md) · [Previous finite test](FINITE87.md) · [Plan](PLAN90.md)

We found no earlier example in the accessible literature of a **finite** test of the sampled four-dimensional six-layer inverse with a smooth, bounded change of Poisson intensity between unchanged windows, fixed spatial gains and stated noise on the sums. The likelihood, information and noise bounds below use **KNOWN** methods. The ability to distinguish the two point patterns gives a ceiling on performance. Establishing that the wave reaches 55% correct requires a separate test.

## What has already been measured?

* [Reid, §IV](https://arxiv.org/pdf/gr-qc/0207103#page=8) samples conformally flat geometries by rejection and tests dimension estimators, including in four dimensions. [Nomaan X, Dowker and Surya, (26), (84) and p. 17](https://arxiv.org/pdf/1701.07212#page=16) connect the link probability to diamond volume and study the mean Green function, including in de Sitter space. Their discussion explicitly leaves fluctuations open. [Hinrichsen and Kastrati, Fig. 3](https://arxiv.org/pdf/2604.24812#page=9) average an exponential of the link matrix in two dimensions. [Kastrati, abstract](https://arxiv.org/abs/2608.18753) reports the curvature response of that construction on two constant-curvature backgrounds. We could check only the abstract of that follow-up.
* [Dowker, Henson and Sorkin, §3.2](https://arxiv.org/pdf/1009.3058#page=9) bound fluctuations of a finite detector using direct links. [Tsilioukas et al., Fig. 5 and p. 10](https://arxiv.org/pdf/2612.35925#page=10) evolve a plane wave on a spatial torus using a four-dimensional smeared retarded operator. Their three samples per smearing show phase fluctuations and their correlation across wavefronts. D90 asks how often a fixed receiver can identify which intensity generated a single realisation.
* We followed their [references 51 and 54–57](https://arxiv.org/pdf/2612.35925#page=15). [Aslanbeigi, Saravani and Sorkin, Appendix D](https://arxiv.org/pdf/1403.1622#page=25) derive count weights preserving the mean of one application. [Moradi, Yazdi and Zilhão, §3 and Fig. 1](https://arxiv.org/pdf/2407.03395#page=10) split overlapping regions into disjoint pieces to calculate correlations of counts. Resampling each interval independently would change the experiment. Later field values in the inverse depend on the earlier counts on that same sample.
* [Boguñá and Krioukov, §§III–IV](https://arxiv.org/pdf/2610.03247#page=3) discuss how finite cutoffs bias normalised link statistics. Here every contributing chain, including interiors of the diamonds counted along it, must lie in a source-to-receiver diamond by transitivity. One can omit everything outside their union. A narrow tube around the limiting segment has no such justification.
* A close precedent from passive imaging is [Garnier and Sølna, §4.1, (33)–(34)](https://josselin-garnier.org/wp-content/uploads/2013/12/radon.pdf#page=11). They place a compact change of wave speed between sources and sensors and use cross-correlations of recorded waves to locate the scatterer. Their randomness comes from the source. Here the medium enters the random retarded evolution and even the source and receiver are sampled.

[D87](FINITE87.md) used either an intensity change extending into both windows or an abrupt mask outside them. The polynomial reached 25 on the hull. [BULK §4](BULK.md#4-two-experiments-with-exactly-unchanged-endpoints) and [NOISE87](NOISE87.md) concern a limit with fixed smooth functions followed, in the design calculation, by an approximation to sharp bands. They supply neither a density nor a noise calibration for D90.

## What information survives?

For an exchange-odd contrast, swapping the two transverse axes takes one intensity to the other and preserves causal order. On a symmetric hull even the **whole unlabelled order**, including membership of the two symmetric windows, has identical laws. For mirrored gains and exchangeable read errors the two output laws differ by swapping the channel labels. An invariant decision has success exactly one half with equal priors. The receiver needs a supplied orientation. The scalar controls in [the plan](PLAN90.md) lack this antisymmetry.

[Bombelli, §III, (10)](https://arxiv.org/pdf/gr-qc/0002053#page=7) compares distributions of induced partial orders by the angle between their square-root probabilities. [Braun, Theorem 1.4](https://arxiv.org/pdf/2507.01907#page=4) characterises smooth isometry by equality in law of chronological adjacency matrices at **every** sample size under causal continuity, future chronocompleteness and equal finite volume. The elementary swap above needs no reconstruction theorem.

### The most that accessible points can tell us

Use lab window units and intensities $\rho(1\pm h(x))$, with $|h|\le1$ and $h$ confined to the gap. Condition on both endpoint patterns $E$, whose joint distribution is common. Write $D(E)$ for the intersection of the gap with the union of diamonds from active source points to points at which at least one receive weight is nonzero. The intervening Poisson process is independent of $E$, so conditional on $E$ the restriction is to a **fixed** region. See [Last and Penrose, Definition 3.1 and Theorem 5.2](https://stoch.math.kit.edu/img/Last/lastpenrose2017.pdf#page=51). Other points with sign-independent intensity can be supplied by independent sampling.

Give an observer $E$ and every coordinate in $D(E)$. For $|h|<1$, [Leskelä, Theorem 4.1](https://arxiv.org/pdf/2404.00294#page=10) gives the conditional log likelihood ratio
$$
 \sum_{x\in D(E)}\log\frac{1+h(x)}{1-h(x)}
       -2\rho\int_{D(E)} h(x)\,dx .
$$
The sum is over observed points. **Keep the integral.** An individual pattern of endpoints generally breaks exchange symmetry even when the entire hull has it. An observed region with positive volume and no points can favour one sign. A region of zero volume gives a tie.

[Leskelä, Theorem 5.3](https://arxiv.org/pdf/2404.00294#page=13) gives conditional affinity $e^{-d(E)}$, where
$$
 d(E)=\rho\int_{D(E)}[1-\sqrt{1-h(x)^2}]\,dx .
$$
This still applies at $|h|=1$. Total variation is at most the square root of one minus squared affinity by Cauchy–Schwarz on the sum and difference of square roots of densities. Passing to the noisy readings can only reduce the best success, since the point observer can simulate them ([Blackwell comparison, Theorem 3.1](https://www.tamuz.caltech.edu/teaching/info.pdf#page=3)). Averaging the conditional bound and using concavity gives
$$
 P_{\rm correct}\le\tfrac12+\tfrac12\mathbb E\sqrt{1-e^{-2d(E)}}
 \le\tfrac12+\tfrac12\sqrt{1-e^{-2\mathbb E d(E)}}.
$$
For $x$ in the gap let $V_s(x)$ be the volume of the active source window in its past and $V_r(x)$ the volume of the union of active receiver supports in its future. The two hit events are independent because the windows are disjoint. Hence
$$
 \mathbb E d(E)=\rho\int_{\rm gap}[1-\sqrt{1-h(x)^2}]
       (1-e^{-\rho V_s(x)})(1-e^{-\rho V_r(x)})\,dx .
$$
Zero contrast gives exactly chance. At small $\rho$ the two hit factors cost two additional powers of $\rho$ in this exponent. To beat 55% one needs $\mathbb E d(E)>-\log(0.99)/2$. Passing this necessary check gives no lower bound on wave accuracy.

An easy check at low density uses the ordering in $t-x$. Both unit windows have the same distribution of this coordinate. Given a combined count $n$ their labels in increasing order are independent fair marks, by Poisson superposition and thinning. In $n+1$ of the $2^n$ sequences all receiver points precede all source points in this coordinate, including the cases of an empty window. No source can then influence a receiver. Averaging over $n\sim{\rm Poisson}(2\rho)$ gives probability $(1+\rho)e^{-\rho}$, hence success at most $1-(1+\rho)e^{-\rho}/2$. At $\rho=1/2$ this is below 55% even at zero noise.

### Check that the points really have enough information

A loose upper bound above 55% cannot establish feasibility. Here is a check using a deliberately stronger observer than the receiver. It needs the two endpoint patterns and a count inside their connecting diamonds, with spatial coordinates in the lab frame. Use the **full** two cubes and any $\rho\ge12$. We can thin the accessible interior points independently to density $12(1\pm h)$ ([Last and Penrose, Theorem 5.8](https://stoch.math.kit.edu/img/Last/lastpenrose2017.pdf#page=55)).

Consider the central box $B$ given by $|t-2|\le1/2$, $|t-x|\le0.2$, $|y|,|z|\le1/4$. Its volume is 0.1 and $w=1$. Each point in it lies in $D(E)$ with probability **above 0.59**. To check this, for a source point write $d=x_s-t_s$, $v_s=t_s+x_s$. At $d\ge0$ its available longitudinal area element is $(1-d)\,dd$, and $v_s\le1-d$. The product of the two null-coordinate increments to a point in $B$ is at least $(d-0.2)(1.8+d)$ for $d\ge0.2$. In the three intervals of $d$ with edges $0.4,0.6,0.8,1$, it suffices to allow each transverse displacement up to $0.46,0.69,0.75$ respectively, since twice each square is below the product at the lower edge. Clipping to the source cube leaves transverse widths at least $0.71,0.94,1$. Thus
$$
 V_s\ge 0.10(0.71)^2+0.06(0.94)^2+0.02=0.123426.
$$
The same estimate holds in the future by reflection, and $(1-e^{-12(0.123426)})^2>0.59$.

Set $K=B$ for either scalar and $K=B\cap\{h>0\}$ for either directional profile, using $h$ as defined for the plus hypothesis. Guess plus if the thinned count in $A=K\cap D(E)$ is positive. Conditional on $E$, the advantage is
$$
 e^{-12|A|}\sinh\!\left(12\int_A h\right).
$$
Since $\sinh x\ge x$ for $x\ge0$, the unconditional advantage is at least $0.59\cdot12 e^{-12|K|}\int_K h$. For the scalars this exceeds $0.59\cdot1.2\cdot0.30\cdot0.25>0.05$.

For the directional profiles $|K|=0.05$ by exchange. Over either half of the transverse square the average of $|F|$ is above 0.46. Indeed, scale the absolute coordinates by four and split the unit triangle $0\le v\le u\le1$ into a grid of side $1/16$. Discard cells touching the diagonal in their interior. The lower sum for $\tanh(3(u^2-v^2))$ exceeds 0.46 even replacing $\tanh x$ by $(x+x^2)/(1+x+x^2)$, from $e^{2x}\ge1+2x+2x^2$. The exact rational check is
~~~py
from fractions import Fraction
x = (Fraction(3*(i*i-(j+1)**2), 256) for i in range(16) for j in range(i))
assert sum((a+a*a)/(1+a+a*a) for a in x) / 128 > Fraction(46,100)
~~~
The reversal adds a time factor with mean $\log(\cosh 2)/2>0.65$ in absolute value. Therefore the advantage for either exceeds $0.59\cdot0.6\cdot0.54\cdot0.9\cdot0.46\cdot0.65>0.05$. This comparison uses no wave solve. It excludes insufficient information in the full accessible point pattern as the explanation for any missed 55% target at these densities. The points available to a restricted aperture can be fewer.

### What the compression costs

For the local family $\rho(1+\theta h)$, the score at zero for the accessible point experiment is $U=\sum_{x\in D(E)}h(x)-\rho\int_{D(E)}h$. Its conditional variance is $\rho\int_{D(E)} h^2$. With fixed coefficients and gains, let $Y$ be the noisy readings only. The score after observation is $\mathbb E_0[U\mid Y]$ and the loss of Fisher information is $\mathbb E_0\operatorname{Var}_0(U\mid Y)$ by [Pollard, Theorem 7](https://arxiv.org/pdf/1107.3797#page=6). Include the independent noise in the original experiment to treat $Y$ as a statistic. Bounded $h$ on a finite hull permits differentiating the likelihood in quadratic mean near zero by domination using exponential moments of the Poisson count. [Clarkson, (49)–(51)](https://arxiv.org/pdf/1902.04606#page=10) treats the analogous loss when binning imaging events. Here the map to the detector involves a full random inverse. Local information alone does not give the fixed-contrast decision probability.

For a **finite** noise check couple the two solves with common endpoint patterns and write $S_\pm$ for their vectors of noiseless physical sums. Add independent Gaussian errors of standard deviation $\tau>0$ per component. [Polyanskiy and Wu, (26) and (42)](https://arxiv.org/pdf/1405.3629#page=12) compare translates of a Gaussian and average over any coupling. With $\Phi$ the standard normal distribution function, every decision using just the noisy vector satisfies
$$
 P_{\rm correct}\le\mathbb E\Phi\!\left(\frac{\|S_+-S_-\|_2}{2\tau}\right).
$$
If $\Delta_j$ is the physical difference at receiver point $j$ including its pulse weight but before spatial gains, then
$$
 \|S_+-S_-\|_2
   =\left\|\sum_j\Delta_j f(\zeta_j)\right\|_2\le\sum_j|\Delta_j|
$$
for disjoint gains of peak at most one, since the vector $f$ has norm at most one at each point. To bound **all** such designs retain every receiver point in both solves. Equal fields give chance in the bound. Large differences can make the bound vacuous even when the decision fails. The calculation changes if noise enters before the gains.

## Designing a comparison

* For $h=a\,w(t)\,q(y,z)$ on the hull with $w$ supported strictly in $(1/2,R-1/2)$, the segment average is $a\,q\int w/(R+1)$. A smooth cutoff equal to one on the compact hull can make the extension compact in every coordinate without changing this identity. In the [plan](PLAN90.md), $S(u)+S(1-u)=1$ on $[0,1]$, so the two ramps together contribute $0.2$ and the plateau $2.5$. The odd time reversal integrates to zero. The weaker scalar control peaks at 0.25 and all others stay at or below 0.9, ensuring positive intensity everywhere.
* A fixed smooth approximation to the eight [NOISE87 bands](NOISE87.md#two-ways-to-allocate-the-pulse) needs explicit edge widths, peak and relative weights. A broader pair tests the cost of sparse occupancy. The limiting Gaussian likelihood weights need not be optimal for sparse non-Gaussian outputs. A threshold selected on independent training samples is fixed conditional on those samples. Tuning on the test samples would invalidate that argument.
* Count independent **pairs** of draws under shared thinning. Include empty patterns and half credit for ties. The paired advantage has range width one. The Gaussian bound is a mean of numbers in $[1/2,1]$. [Maurer and Pontil, Theorem 4](https://arxiv.org/pdf/0907.3740#page=2) and the [D87 accounting](PRIOR87.md#follow-up-on-the-paired-experiment) allow simultaneous intervals after counting all declared endpoints. For 128 two-sided intervals at 99% the logarithm is $\log(51200)$. Conditioning on occupied, connected or large-amplitude draws addresses a different task.

## Coverage and limits

The search covered web and indexed arXiv text, Zenodo and GitHub, including December 2026 and title and citation searches around the closest papers. Terms included nonuniform and conformal sprinklings, sampled retarded evolution, fluctuations of the inverse, finite-volume bias, causal-order distinguishability, compact changes between sources and sensors, passive imaging, list-mode detection, Poisson observation windows, empty bipartite graphs, ordering of two samples, thinning, conditional scores, discrimination after spatial filtering and Gaussian convolution. We checked [CausalSetCurvature](https://github.com/cdPfeiffer/CausalSetCurvature) (applications of the operator and its square) and [niell-lang/causet](https://github.com/niell-lang/causet) (longest paths).

[Ghosh’s Zenodo description, version 3](https://zenodo.org/records/21894198), reports Fisher information bounds from the underlying sprinkling, restricted chain counts and the value of directional data in curvature estimation. We could not retrieve the paper or its later version. [Bai’s indexed Zenodo description](https://zenodo.org/records/22810458) covers coordinated thinning, count information and six deterministic detector quadratures. It distinguishes predicted risks from simulated losses. The files are embargoed until 7 March 2027. We could not reopen [Kaneko](https://zenodo.org/records/23091783), [Khedayr](https://zenodo.org/records/25056533) or the [Tsilioukas implementation](https://github.com/stelios-tsilioukas/swerving_gravitons/blob/main/cst4d/bd4d.py). [PRIOR87](PRIOR87.md) records the earlier code inspection. See also the [earlier source review](../named-problems/final-checks/search-r100/REPORT.md#kaneko). A finite discrimination result in unavailable material would change the comparison. This search establishes no priority.

The useful question for simulations is whether enough information reaches a stated aperture at a usable noise level. A ceiling on all decisions can rule a setting out. A successful fixed decision can demonstrate feasibility there. A failure of one decision leaves the others open, and even a successful density need not be the lowest one.

## Follow-up after the finite tests

On 27 December 2026 we searched again using the outcomes in [FINITE90](FINITE90.md) and [the separate simulation](REPLICATE90.md). We found no earlier example in the accessible sources of the scalar magnitude successes at densities 12 and 24, or of the directional success above 55% at 64 with the eight equal-width bands in $Q$, their mirrors and noise SD $10^{-10}$ on the physical sums. Nor did we find the numerical exclusion of 55% at SD $0.0096$ for this class of gains. The measurements concern fixed profiles, a single draw for each decision and a labelled frame. Neither the required density nor the best statistic follows from them.

**The log score has established precedents.** [Müller, Compression Function](https://www.audiolabs-erlangen.de/resources/MIR/FMP/C3/C3S1_LogCompression.html) gives exactly $\log(1+\gamma v)$ for a nonnegative magnitude $v$. His [spectral change example](https://www.audiolabs-erlangen.de/resources/MIR/FMP/C6/C6S1_NoveltySpectral.html) takes positive differences after compression and sums across frequency bins. [Ahmed, Yang and Hanzo, §II, Fig. 1 and (6)](https://eprints.soton.ac.uk/262634/1/4-03D5.PDF#page=2) combine square-law outputs across frequency hops by multiplication. Their introduction notes the equivalent use of logarithms. For D90 take $\gamma=1/\tau$ and compare the two products of $1+|Y_j|/\tau$ across spatial bands by summing their logs. This explains the exact agreement with the energy decision for one pair, since both order single magnitudes monotonically. With several pairs they can differ. The result here is a measured success rate for this inverse. It gives no general optimality claim for logarithmic compression or product combining.

**The bound for all decisions is a direct application.** [Polyanskiy and Wu, (42)](https://arxiv.org/pdf/1405.3629#page=12) already allow any input coupling before additive noise, and [(26)](https://arxiv.org/pdf/1405.3629#page=6) already gives the Gaussian displacement formula. [Calmon, Polyanskiy and Wu, Theorem 1](https://arxiv.org/pdf/1512.06429#page=9) also study Gaussian channels under a quadratic constraint using mutual information. Here a peak bound and disjointness give a pointwise bound on the Euclidean norm of the gain vector. This lets the **same** pre-gain sum of absolute differences control every allowed design. The random upper bound is evaluated once per coupled pair, so taking the supremum over those designs incurs no extra multiple-testing factor. Independent noise after weighting and a common fixed gain rule under the two signs are essential to this application.

The follow-up covered indexed arXiv text, GitHub, Zenodo, recent December work, nonuniform retarded propagation, count-based curvature inference, logarithmic envelope detection, noncoherent integration, product combining, compressed magnitudes, Gaussian mixtures and total variation after convolution. We followed the [2 December Evidence Press release](https://evidencepress.org/releases/causal-order-curvature-precision/) on pointwise curvature noise in a two-dimensional diamond to [Madsen, §1](https://arxiv.org/pdf/2610.36695#page=1), which discusses reconstruction with order and counts under uniform counting assumptions. Those observations differ from fixed noisy outputs of an evolved field. We could read the release but could not retrieve its linked paper. The gaps in the original search still apply.
