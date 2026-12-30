# What a detector sees at the transition

D52, D54, D58, D59, D61, D62, D71, D72, D73, D77, D78, D80, D87, D90, D91, D102, D103, D104, D105, D114, D115, D133 and D134 · 28 December 2026 · [Combined paper and PDF](../../papers/gravity/gravity-21) · AI review only

A single sample recovers the continuum pulse up to a sharp threshold. Near that threshold the **whole signed detector reading** has a Gaussian limit after centring and scaling. A growing variance here really does mean that a typical reading loses the signal. The threshold depends on the longest proper time across the two windows, even though the line between their centres is null.

**After version 12 · D163.** [Sharing the original five](FIVE163.md) still costs at least order $a^{-4}$. [Two tilted scans](SHARED163.md) of 1,201 readings each recover the quadratic rate for the weak pair. The [signed test](SIGN163.md) has an impractical constant. See [plan](PLAN163.md), [initial](PRIOR163.md) and [final search](FINAL163.md), [decoder review](REFSCAN163.md), [sign review](REFSIGN163.md) and [arithmetic](check_shared163.py). D167 below resolves the two-scalar existence question.

**D167 · Two readings suffice.** With [two almost touching regions](TWO167.md) the [signed covariance bound](BOUND167.md) gives an inverse-square test using just two bits per shared realisation. A [bound for every decoder](NOISE167.md) shows why the gain is negligible at finite budgets with read noise. See the [plan](PLAN167.md), [initial](PRIOR167.md) and [final searches](FINAL167.md), [geometry check](REFGEOM167.md), [sign check](REFBOUND167.md), [independent noise argument](REFNOISE167.md) and [rational checks](check_two167.py). D177 tests larger overlaps.

**D177 · A million pairs still leave the observer near chance.** At amplitude 0.001 the [accessible information bound](REACH177.md) caps success at 50.47% at a million pairs and 64.49% at a billion, even with exact readings. It covers any overlap in the specified geometry. The [mirror calculation](CAP177.md) separately bounds the change in the joint law. See the [targets](PLAN177.md), [initial](PRIOR177.md) and [final searches](FINAL177.md), [independent disk calculation](ALT177.md), [information review](REFREACH177.md) and [mirror review](REFCAP177.md). D183 asks whether a stronger signal helps before fresh sampling catches up.

**Version 12.** The [third correction](MARKS133.md) separates Figure 7 in the original ordinary variance through total pair separation. See the [independent check](REF133.md), [search](PRIOR-G21-FOLLOWUP.md) and [failure tests](PLAN133.md). The result assumes the earlier estimates.

The [finite expansion and schedule obstruction](FINITE134.md), [simulation](TRIAL134.md) and [information bound](COST134.md) separate truncation error, sampling scatter and the cost of observing only one number. See [checks](REFCOST134.md), [final reading](READ12.md) and the [handover](HANDOVER12.md).

**Version 11.** The [plan](PLAN114.md) tests two limits of reconstruction. The [second correction](BLIND114.md) also cancels for the Figure 7 pair on one shared sample. See the [review](REF114.md) and [prior work](PRIOR114.md). Version 12 resolves the question at order $X^{-3}$ for one pose.

The [uniform bias estimate](UNIFORM115.md) permits a [finite search](CERT115.md) under a common regularity budget and an energy floor. The [example](BUDGET115.md) and [arithmetic checks](check_budget115.py) separate peak and derivative bounds. See the reviews of [regularity](REFUNIFORM115.md), [finite precision](REFCERT115.md) and the [example](REFBUDGET115.md), and the searches on [estimation](PRIOR115.md) and [characteristic functions](COSPRIOR115.md).

**Version 10.** The [test plan](PLAN104.md) covers joint observations and the cost of a duration measurement. The [mixed covariance](JOINT104.md) agrees for the Figure 7 pair through the first correction, even with both views on one sample. See the [independent argument](REF104.md) and [literature search](PRIOR104.md).

For a fixed time-odd quadrupole a [five-setting scan](SCAN105.md) estimates the squared rms duration. The [sampling theorem](SAMPLING105.md) separates bias from sampling error. Compare the [designs](DESIGN105.md) with the [reproduction script](check_design105.py). The [finite obstruction](LIMIT105.md) explains why no finite budget suffices uniformly. See the [search](PRIOR105.md) and separate checks of the [scan](REFSCAN105.md), [sampling law](REFSAMPLE105.md), [calculations](REFDESIGN105.md) and [obstruction](REFLIMIT105.md).

**Version 9.** A [quarter turn](TURN103.md) separates the Figure 6 histories. [Two separations](TWO103.md) determine the centred coordinate-axis family through the first correction. A [different pair](ALLVIEWS103.md) still agrees through this order for all separate views with the complete perturbation in the gap. See the [review](REF103.md), [independent cancellation argument](ALLREF103.md), [algebra checks](check_views103.py) and [prior work](PRIOR103.md).

The [pixel test](PIXELS102.md) and [replication](REPLICA102.md) assess one finite sample at a time. They test a different question from the population covariance results. See the [protocol](PLAN102.md), [search](PRIOR102.md) and [review of the solvers and inversion](REF102.md).

**Version 8.** A smooth change strictly between identical endpoint samples can be detected in a [finite experiment](FINITE90.md) and a [separate replication](REPLICATE90.md) at high contrast and low read noise. The [initial protocol](PLAN90.md), [higher density protocol](HIGH90.md) and [search](PRIOR90.md) distinguish the primary tests from the secondary logarithmic comparison.

When the segment averages vanish, the [odd correction](ODD91.md) recovers a time moment under reversal. The [even correction](EVEN91.md) yields two more statistics for a separable profile. [Three cross covariances](MOMENTS91.md) suffice for the calibrated time-odd quadrupole, yet two disjoint time profiles can agree through this order. See the [prior work](PRIOR91.md), [proof checks](REF91.md) and [version 7 review](REVIEW7.md).

**Version 7.** The [segment rule](BULK.md) extends the cube law to smooth space-time changes. A wave can carry the sign in the limit even when the two windows have identical point laws. The [finite controls](FINITE87.md) missed the five percentage point target at accessible densities. The [precision calculation](NOISE87.md) bounds the performance of fixed disjoint mirrored gains in the Gaussian limit. See the [search](PRIOR87.md), [trial plan](TESTS.md#d87-finite-mirrored-readouts), [block summaries](check_sign.py), [independent solver](check_sign_trace.py) and [noise integration](check_noise87.py).

**Version 6.** A transverse density change of relative order $1/X$ changes the noise seen by the cube detector. For a quadrupole, the unweighted scalar is exactly blind to the denser axis. The [joint law](RESPONSE.md) gives a [sign test from mirrored parts of the receiver](READOUT.md).

1. The [earlier bound](QUADRUPOLE.md) cancels the diagonal terms. The [local estimate](COLUMNS.md) controls the change in each visit and in the counts at both ends.
2. The [path calculation](RESPONSE.md) retains the overlap with the receiver. The [normal comparison](NORMAL_RESPONSE.md) transfers the law using two readings on the same changed sample.
3. The [readout proof](READOUT.md) gives the scope and cost of the ideal test. The [numerical checks](check_response.py) evaluate the limiting formulae by independent methods. [Search record](PRIOR_RESPONSE.md).

## Experiment and result

Use precisely the [two pulses](../finite-detectors/FIXED.md) and the [six-layer reading](../smearing-limit/PROOF.md). One Poisson process in flat four-dimensional spacetime supplies all the sampled points and all the interval counts. Use the width of one window as the unit, fix the separation $R\ge4$, take $h\downarrow0$ with $0<\ell=\rho^{-1/4}\le h$ and set

$$
 T=1/h,\quad X=\ell^2/h^3,\quad D=2\sqrt R,\quad
 \gamma=D\lambda_*,\qquad
 \lambda_*=\left(\pi\int_0^\infty s\, r(s)^2\,ds\right)^{1/2}.
$$

Here $r$ is the [regular mean resolvent](../smearing-limit/MEAN.md) evaluated at proper time $s$. The measured reading is $S$, the continuum reading is $S_0>0$, and $\sigma_T(X)$ is the standard deviation of $S$. The mean is $S_0+O(T^{-2})$. Whenever $X/\log T$ stays in a compact subinterval of $(0,\infty)$,

$$
 \log \sigma_T(X)=\gamma X-\log T-4(\log X-\log\log X)^2+O(\log X),
 \qquad
 \frac{S-\mathbb ES}{\sigma_T(X)}\ \Longrightarrow\ \mathcal N(0,1).
 \tag{1}
$$

For all large $T$ let $X_*(T)$ be the unique value with $\sigma_T(X_*)=1$. With $u=\log\log T$,

$$
 \gamma X_*(T)=\log T+4(u-\log u)^2+O(u). \tag{2}
$$

For **any** sequence of allowed densities the following hold.

* $S\to S_0$ in probability if and only if it converges in mean square, equivalently $X-X_*\to-\infty$.
* If $X-X_*\to s$ finite, then $S\Rightarrow\mathcal N(S_0,e^{2\gamma s})$, where the second parameter is variance.
* If $X-X_*\to+\infty$, the probability of lying in any interval of fixed length tends to zero, uniformly in its centre.

In particular, at $X=a\log T$ the detector recovers the pulse for $0<a\le1/\gamma$ **including equality**, and escapes for $a>1/\gamma$. D52 used the lab time span $R+1$ instead of the window width. Thus for its $T_D=(R+1)T$ and $x=(R+1)X$ the answer is

$$
 \lim_{T_D\to\infty}\frac{x_0(T_D)}{\log T_D}
 =\frac{R+1}{2\sqrt R\,\lambda_*}.
$$

The power rule $h=\ell^\alpha$ recovers the continuum reading precisely for $0<\alpha\le2/3$ among $0<\alpha\le1$. Above that boundary [the earlier probability argument](../typical-smearing) gives the stronger escape from every polynomial interval in inverse spacing. These results concern this linear inverse and these smooth fixed pulses. They give no finite density guarantee or direct astronomical prediction.

## Proof of the transition law

**Tests set before the calculation.** A point growth rate alone misses the polynomial cost at a smooth endpoint. A variance calculation alone cannot rule out rare events. The proof must retain changes in the counts even when a path skips an inserted point.

1. [Reduce the exact chain expansion](REDUCTION.md) to two signed endpoint kernels and a causal stochastic integral $F$. Writing $L=T/X$, $w=\log X$, $b=\exp[-2(w-\log w)^2]$, the upper estimate is $\mathbb E F^2\le L^2 b^4 X^{O(1)}$.
2. [Bound the same integral from below](LOWER.md) by $L^2 b^4 X^{-O(1)}$ in mean square. Four flat faces cost the factor $b^2$ in standard deviation. This cost resolves which side contains the leading-order equality.
3. [Control the conditional variance](GAUSSIAN.md) of the last integral to get a normal limit. Here the box called $D$ in that lemma is a region, and the kernel called $R$ there is $\mathcal R$ in the reduction. The lower bound is $L^{2-o(1)}$, as required.

By the reduction the standard deviation of the retained part is
$\kappa T^{-6}L^4 e^{\lambda_L DX}(\mathbb EF^2)^{1/2}$. Its relative root mean square error is at most

$$
 X^{O(1)}\left(L^{-1}+b^{-2}e^{-\lambda_L DX}\right)=o(1).
$$

The approximation and the original reading use the same sample. Thus the reverse triangle inequality and convergence in mean square of the standardised difference transfer both assertions of (1), using $(\lambda_L-\lambda_*)X=o(1)$ and $\log L=\log T-\log X$.

**Why the error in (1) does not spoil the fixed-shift law.** At fixed $T$, [the exact chaos expansion](../smearing-limit/TRANSITION.md) makes $\sigma_T(X)^2$ a series in $(X/T)^2$ with nonnegative coefficients and zero constant term. It is finite even at $X=T$. Thus it is continuous, strictly increasing once any coefficient is nonzero, and $f_T(y)=\log \sigma_T(e^y)$ is convex. Equation (1) brackets the unit crossing between any two fixed multiples of $\log T$ straddling $1/\gamma$. Substituting $\log X_* = u+O(1)$ proves (2).

For $X/\log T\to 1/\gamma$, take the left and right secants at $y=\log X$ of widths $\eta>0$ fixed. By (1), after dividing by $X$, these slopes tend to $\gamma(1-e^{-\eta})/\eta$ and $\gamma(e^\eta-1)/\eta$. Squeezing and then sending $\eta\downarrow0$ yields $d\log\sigma_T(X)/dX\to\gamma$ along every such sequence. Differentiability holds inside the radius of convergence. Integrating on any bounded shift from the crossing gives $\sigma_T(X_*+s+o(1))\to e^{\gamma s}$. The mean limit and (1) now give the fixed-shift law.

Monotonicity and comparison with arbitrary fixed shifts give vanishing or diverging variance at offsets tending to minus or plus infinity, respectively. Vanishing variance gives recovery by the mean estimate. In the divergent case inside the logarithmic band, standardise and use uniform convergence of distribution functions to the continuous normal limit. Intervals of fixed length shrink to length zero in these units. Beyond the band use [D51](../typical-smearing) for $X\ge C\log T$ with its sufficiently large $C$. Finally any sequence of offsets failing to tend to minus infinity has a subsequence tending to a finite offset or plus infinity, excluding convergence in probability. This also proves the equivalence for arbitrary sequences.

## From the leading constant to an explicit crossing

The argument above stands independently of this refinement. An alternative [projected renewal proof](CENTRE.md) first gives bounded additive error. We then compute [the signed response at each end](PROFILE.md), retaining the count changes, and combine it with the transverse overlap in [the relative variance formula](LOCATION.md). With $x=\log T/\gamma$ the resulting crossing is

$$
 X_*=x+\gamma^{-1}\left[\tfrac94\log x-\log\big(K I(a_0,x)I(a_1,x)\big)\right]+o(1).
$$

All constants and integrals are defined in [LOCATION](LOCATION.md). Substituting this predicted centre for the implicit one leaves the fixed-shift law unchanged. No fit to a detector simulation is involved.

## How much difference do the weights and shape make?

* [Paired readings](PAIRED.md) use the same vertices and change the edge weights. There is an exact common mean. The [spectral proof](SPECTRAL.md) with an [independent direct term](DIRECT_BOUND.md) encloses the limiting count-to-volume standard deviation ratio between 5.23 and 5.46. At the volume rule's tolerance crossing, the volume rule passes while the count rule fails on 57.5–58.4% of shared samples in the limit. The [real-space calculation](DIRECT.md) is an independent numerical estimate.
* [Rounded supports](ROUNDED.md) give a different proper-time maximum and a curvature-dependent overlap. At $R=4$ and $X=0.22\log T$ the balls recover their continuum signal and cubes escape all bounded intervals. This compares two different pulse averages.
* [Finite sizes](FINITE.md) show why the explicit centre can mislead a simulation. [Conditioning the propagation on two null sums](BRIDGE.md) gives a rigorous finite correction for one part of the calculation. The crossing at T = 100 is unknown. The [finite bracket](BRACKET.md) guarantees one at every T ≥ 100,000 for the R = 4 cubes.

## Turning both windows on one sample

[Flat directions](FLAT.md) allow a receiver rotation to switch the outcome even with fixed maximum proper time. The stronger control keeps the target unchanged. Rotate **both** pulses together and average the paired readings. [The covariance estimate](MITIGATION.md) and [the sharp angular gain](AVERAGE.md) explain why distinct orientations help and why the returns eventually diminish. With $r=X^{1/4}$ the uniform angular average has asymptotic variance $D_a(\log r)/r$ times that of one aligned pair. The [reference solver](rotation_reading.py) reuses the same interval counts. The asymptotic design assumes the logarithmic band.

For the original cubes, [the separation certificate](SEPARATION.md) proves a ratio of standard deviations above 2.03 at $R=4$ for $1\le T,L\le1.01$. [The absolute bound](ABSOLUTE.md) rules out the unit crossing throughout $1\le T\le2.5$. [Direct finite tests](SAMPLES.md) compare the actual signed readings. Their empirical ratios depend strongly on the density and are sensitive to uncommon events. See [the extended search](PRIOR3.md).

## Finite rotations and imperfect symmetry

* [Angular tests](ANGLE_SAMPLES.md) compare grids of 1, 2, 4, 8 and 16 orientations on each sample. Eight missed the 10% empirical variance benchmark at the primary setting. Two gave nearly all of the observed reduction. The conditional dispersion statistic answers a different question.
* [Explicit crossing proof](BRACKET.md) uses [run and geometry checks](check_bracket.py). At T = 100,000 we prove existence below X = 83,000, leaving a large interval of uncertainty.
* [Directional weights and receiver corrections](ANISOTROPY.md) restore the signal for a lab-fixed quadrupole response, with a [numerical certificate](check_anisotropy.py) that its amplitude is nonzero. The quadrupole alone has a later transition and a faster angular decorrelation.
* [Density changes](LOCAL.md) treat weak deviations of the geometry itself. A known spatial profile can be detected in the points while the scalar threshold law remains unchanged in the logarithmic band. The [follow-up search](PRIOR4.md) distinguishes these results from established symmetry, coherence and change-of-measure methods.

## The finite ceiling and the smooth stability range

The [bounded sampler](TILT.md) uses two paths to give rare high-amplitude configurations more weight during sampling. A correction accounts for the change of law. At the primary setting the 99% interval for the eight-angle population saving is 8.91–9.08%. An independent [Fourier and count certificate](HARMONICS.md) limits the extra saving from continuous rotation to less than 0.002 percentage points. The result resolves the 10% question at this density in the stated statistical sense.

The [smooth density proof](DENSITY.md) couples the complete reading under a growing class of perturbations. A uniform rescaling provides an explicit example outside that range where the width of the noise changes by an order-one factor. See [precedents and limitations](PRIOR5.md).

## Checks and limits

Run the following from the repository root. Use Python 3.10 or later with assertions enabled, python-flint 0.9.0 for the certificates, and NumPy and SciPy for the separate numerical quadratures.

~~~sh
python explorations/smearing-limit/check_mean.py
python explorations/smearing-limit/check_contacts.py
python explorations/typical-smearing/check_switch.py
python explorations/detector-threshold/check_patterns.py
python explorations/detector-threshold/check_rounded.py
python explorations/detector-threshold/paired_reading.py
python explorations/detector-threshold/certify_direct.py --check
python explorations/detector-threshold/certify_mass.py
python explorations/detector-threshold/certify_paired.py
python explorations/detector-threshold/certify_bridge.py
python explorations/detector-threshold/check_feasibility.py
python explorations/detector-threshold/direct_mass.py
python explorations/detector-threshold/certify_separation.py
python explorations/detector-threshold/certify_absolute.py
python explorations/detector-threshold/check_flat.py
python explorations/detector-threshold/check_average.py
python explorations/detector-threshold/rotation_reading.py
python explorations/detector-threshold/check_bracket.py
python explorations/detector-threshold/check_anisotropy.py --check
python explorations/detector-threshold/check_views103.py
python explorations/detector-threshold/check_pixels102.py
python explorations/detector-threshold/replicate102.py
python explorations/detector-threshold/check_odd91.py
python explorations/detector-threshold/check_interior.py
python explorations/detector-threshold/check_higher.py
python explorations/detector-threshold/replicate90.py
python explorations/detector-threshold/check_harmonics.py --check
python explorations/detector-threshold/check_tilt.py
# Optional full Monte Carlo replay, requires g++ with C++17
python explorations/detector-threshold/finite_sample.py
python explorations/detector-threshold/angle_sample.py
python explorations/detector-threshold/angle_sample.py --connections
# A new output directory and about 1 GB of scratch space
python explorations/detector-threshold/check_tilt.py /tmp/g21-tilt --run
~~~

The [pattern check](check_patterns.py) enumerates 177,138 patterns through order 11 and tests the projected coefficient for the limiting step distribution by two methods. It does not test finite-density accuracy. Separate AI readers examined the reduction, noncancellation, fourth moments, centre, two-dimensional projection and the endpoint approximation. The review caught a factor of two in an intermediate limiting density, corrected before using it here. No outside specialist has checked the combined argument. The [search record](PRIOR.md) and [follow-up](PRIOR2.md) include inaccessible work. Additional readers checked the two integrations, paired law, geometric cutoff, finite-size inequalities and conditional propagation estimate.

## What remains open

[D104](../../DIRECTIONS.md#d104) asks if different views of the same sample can distinguish the matched histories. [D105](../../DIRECTIONS.md#d105) asks how many samples it takes to estimate a duration. How does the finite angular gain approach the transition? Can one narrow the full crossing bracket to calibrate simulations?
