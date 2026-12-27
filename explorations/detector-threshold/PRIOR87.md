# Can two finite receivers tell which axis is denser?

D87 · Independent search · 27 December 2026 · [Ideal experiment](READOUT.md) · [Earlier comparisons](PRIOR_RESPONSE.md)

We found no earlier example in the accessible sources of a finite sign test for the four-dimensional six-layer inverse using two mirrored odd gains on **one** sprinkling, with an explicit readout error model. Nor did we find the corresponding bounded-gain optimum for this pulse with independent output noise. Much of the statistics is **KNOWN**. The distinction that matters here is what the receiver can see.

## Which data reach the receiver?

* [Dowker, Henson and Sorkin, §3.2](https://arxiv.org/pdf/1009.3058#page=9) bound fluctuations of a finite detector signal for direct links. [Generalized causal set d’Alembertians, Appendix D](https://arxiv.org/pdf/1403.1622#page=25) treats smearing the operator applied to a field. In the inverse, later points use the earlier random field values again.
* [Tsilioukas et al., Fig. 5 and pp. 9–10](https://arxiv.org/pdf/2612.35925#page=10) measure phase fluctuations under actual retarded evolution in four dimensions. We followed their reference 72 to the [simulation code](https://github.com/stelios-tsilioukas/swerving_gravitons/blob/main/cst4d/bd4d.py). It draws a Poisson number of uniform points on a spatial torus over a time interval and evolves three inputs together, a constant and two plane-wave components. The common sample is a close precedent. Their test looks for correlations of phase errors across wavefronts. D87 holds the source fixed, changes the spatial intensity and compares gains at the output.
* [Bai's Zenodo description](https://zenodo.org/records/22810458) reports deterministic quadrature for a smooth source and finite detector, thinning checks and predicted reconstruction risks. It explicitly distinguishes the risk predictions from simulated losses. The files are embargoed until 7 March 2027. We cannot exclude overlap in the underlying manuscript.

**Raw coordinates give a different experiment.** [Leskelä, Theorems 4.1 and 5.3](https://arxiv.org/pdf/2404.00294#page=10) give likelihood ratios and Hellinger distances for Poisson point patterns. For intensity $\rho(1\pm sQ)$ on a swap-symmetric region, the integrated intensities agree. With both densities positive, the log likelihood ratio for the full coordinates is therefore
$$
 \sum_x\log\frac{1+sQ(x)}{1-sQ(x)}.
$$
A receiver that can inspect every point can use this without propagating a wave. Even a pair of support counts is informative. For disjoint mirrored supports with Poisson means $u,v$ exchanged under the signs, the corresponding log ratio is $(N_+-N_-)\log(u/v)$. Recording only occupied or empty replaces these counts by Bernoulli variables with parameters $1-e^{-u},1-e^{-v}$. A comparison that uses only the two signed field sums sees neither of these data sets directly.

[Vilnrotter et al., equation (12) and the paragraph following it](https://ipnpr.jpl.nasa.gov/progress_report/42-148/148K.pdf#page=10) include the all-empty event and randomised ties in an exact Poisson pulse-position receiver calculation. [The Quanta Image Sensor, §4.1](https://www.mdpi.com/1424-8220/16/8/1260) separates count randomness from read noise and gain variation. In the cube an empty source or two empty receiver supports force the underlying outputs to vanish. Occupancy alone does not establish a nonzero response. A source point must precede an enabled receiver point, and the signed contributions can cancel. [Earlier finite simulations](SAMPLES.md) make the same distinction between occupancy and causal connection. Independent output noise can remove ties while leaving a pair of zero signals uninformative.

## What is already known about the noisy optimum?

* [Tse and Viswanath, §3.5.1, equations (3.146)–(3.148)](https://web.stanford.edu/~dntse/Chapters_PDF/Fundamentals_Wireless_Communication_chapter3.pdf#page=56) give the optimal comparison of two noisy energies in non-coherent orthogonal signalling with Rayleigh fading. Their branches are complex. The mirrored limiting experiment has real Gaussian channels, so the degrees of freedom differ. [Hanson and Lewis, pp. 3–5](https://arxiv.org/pdf/0908.0963#page=3) use quadratic statistics to recover anisotropic modulation in noisy sky maps.
* [Noh and de Sa, CSP algorithm](https://pages.ucsd.edu/~desa/CCACSP.pdf#page=1) describe spatial filtering to separate classes by variance. [The low-rank Gaussian classification result, Theorem 3.2](https://elad.cs.technion.ac.il/wp-content/uploads/2018/02/17_Class_SPIE_2003.pdf#page=7) requires a plateau in the extreme eigenvalues. [Coutino, Chepuri and Leus, pp. 3 and 7](https://arxiv.org/pdf/1710.09676#page=3) discuss the distinction between optimising a divergence and minimising detection error when selecting sensors. None of these assumptions by itself fixes the gain bound or the spatial weight of the cube.
* **The optimisation method is standard.** [Barros et al., §2, Lemma 2.1](https://repub.eur.nl/pub/11635/A_new_algorithm.pdf#page=3) review the Dinkelbach reduction from a ratio to the zero of an optimised difference in a compact finite-dimensional setting. [Del Pezzo and Fernández Bonder, Theorem 2.3](https://mate.dm.uba.ar/~jfbonder/papers/delpezzo-bonder2.pdf#page=3) state the bathtub principle for a bounded weight of **prescribed mass**. Without a mass constraint one simply keeps the positive part. For a disjoint mirrored pair with $0\le f^2\le1$, a common additive variance $a>0$ after each gain and $c=\gamma |b|/2$, the difference at trial ratio $r$ is
$$
 (1-r)a+\int f^2(e^{cQ}-r e^{-cQ})\,d\nu .
$$
For $r>1$ this favours $Q>\log(r)/(2c)$. That observation explains the threshold in a relaxed problem. A smooth odd design still has to approach it, and a model that adds noise **before** weighting could change it.

## What smoothing buys

Adding an independent non-degenerate Gaussian of fixed scale in the normalised output units upgrades weak convergence for any fixed finite design to total variation. Each convolved density converges pointwise by bounded continuity of the Gaussian kernel. [Scheffé's lemma, §8.2](https://shuaiwei-math.github.io/assets/pdf/pe.pdf#page=51) applies, with the same argument in several dimensions since the minimum of the two densities is dominated by the limit density. This supplies no rate and does not cover an arbitrarily decreasing noise floor or a varying sequence of gains.

For a quantitative comparison [Polyanskiy and Wu, equation (26)](https://arxiv.org/pdf/1405.3629#page=6) give the total variation between two translates of the same spherical Gaussian. At standard deviation $\tau$ and displacement $d$ this is $2\Phi(\|d\|/(2\tau))-1$, zero at $d=0$. Averaging over a coupling of two noiseless readouts bounds the change in any decision probability. The missing finite input is a bound on the coupled displacement or a direct test of the noisy decision on the sampled inverse. Finite arithmetic, bounded deterministic errors and stochastic read noise need separate assumptions.

## Coverage and limits

We searched indexed arXiv text, the web, Zenodo and GitHub, including December 2026 results. We followed the detector citation from Tsilioukas et al. back to Dowker et al., checked the authors' implementation, and searched by title for follow-ups. Other code checked includes [Causal-set-wave](https://github.com/pikaism/Causal-set-wave) (one spatial dimension and a relaxed evolution), [CausalSetCurvature](https://github.com/cdPfeiffer/CausalSetCurvature) (applications of the operator and its square) and [q5m-ai/causal-sets](https://github.com/q5m-ai/causal-sets) (including action limits). We could not retrieve the [Zenodo code record](https://zenodo.org/records/23610990) or [Kaneko record](https://zenodo.org/records/23091783) directly.

Search terms also covered nonuniform sprinklings, inverse wave variance, anisotropic intensity, quadrupole estimation, thinning and response information, finite Poisson tests, photon-counting ties, quantisation and read noise, square-law receivers, covariance discrimination, common spatial patterns, bounded spatial filters, optimal observation domains, fractional programming and Gaussian smoothing. This is a search for prior examples, not a priority determination. A finite error guarantee for the actual inverse cannot be read off from the limiting variance ratio.

## Follow-up on the paired experiment

[The finite protocol](TESTS.md#d87-finite-mirrored-readouts) shares randomness across signs. Write $D_+,D_-\in[0,1]$ for the two decisions in favour of the positive sign, giving half credit for ties. With equal priors the advantage is the expectation of the **one** variable $Z=(D_+-D_-)/2$ per independent pair. Its range has width $B=1$. A difference of two such advantages computed within each draw has width at most $B=2$. Dependence inside a pair or across readouts on the same draw is allowed.

[Maurer and Pontil, Theorem 4](https://arxiv.org/pdf/0907.3740#page=2) give a one-sided bound for independent, identically distributed observations in $[0,1]$. Rescale the observations, apply the bound to both signs and use the union bound for at most 64 preselected means. With $n$ independent pairs at a given setting and unbiased sample variance $v$ of the paired statistic, a simultaneous 99% half-width is
$$
 \sqrt{2v\log(25600)/n}+\frac{7B\log(25600)}{3(n-1)}.
$$
The logarithm follows from $\delta=0.01/(2\cdot64)$ per tail and the theorem's $\log(2/\delta)$. The theorem counts independent draws, not the two margins separately. It covers sampling uncertainty under the stated simulation law. It gives no allowance for solver or random number generator defects.

## A change between the two windows

Keeping both windows homogeneous removes direct endpoint information about the sign. The joint law of their two point patterns, including every causal relation among these points, is then common to the alternatives. A change in the output distribution must come through the intervening process. The abrupt mask in [the finite protocol](TESTS.md#d87-finite-mirrored-readouts) differs from a smooth perturbation that vanishes in neighbourhoods of both windows. A result requiring smoothness does not automatically cover the mask.

**KNOWN mechanism.** Several fields have an exponential of a potential integrated along a path.

* [Florescu, Schotland and Markel, (4)–(7)](https://arxiv.org/pdf/physics/0703118#page=4) give a straight-segment exponential for the unscattered optical Green function. [Kian, (4.5)–(4.8)](https://arxiv.org/pdf/1603.09600#page=9) constructs wave amplitudes using the exponential of an integral of the smoothed damping along a **null** line. The factor of one half there is part of the wave transport equation.
* [Crisan, Otobe and Peszat, (9)–(10) and Lemma 3.7](https://www.impan.pl/~peszat/Crisan-Otobe-Peszat.pdf#page=7) give a particularly close stochastic precedent. A point observation of their one-dimensional transport equation contains the exponential of an integrated potential plus a Brownian term. Thus changing the deterministic potential between the endpoints multiplies even the random part of the signal. The solution in these equations is a lognormal factor times the initial value, with prescribed transport speed.
* [Bogdan, Hansen and Jakubowski, (42)–(45) and the next example](https://arxiv.org/pdf/0806.3549#page=18) give the ratio of perturbed to unperturbed heat kernels as a bridge expectation of an exponential. They also give the exact exponential integral for time-only perturbations of general transition densities. Concentration of a bridge around a straight path would replace a bounded continuous potential by its values along the path. Such concentration needs justification for the weighted paths at hand.

The question for [the inverse](RESPONSE.md) concerns a **variance** accumulated along many visits near a **timelike** segment. Its density change affects both the chance of a vertex and the counts inside each intervening diamond. To extend the transverse result one would have to justify the local mass response of each type of column, locate the starting points of the changes along that segment and control the signed remainder at the scale of the endpoint overlap. None of the cited transport formulae determines this coefficient. In particular, the half in the damped-wave amplitude is no evidence for a half in a Poisson variance exponent.

## Unequal noisy pairs and disjoint spatial allocation

**The angular error integral is KNOWN in another experiment.** [Simon and Alouini, §9.2.3.1, (9.11), Table 9.1 and Fig. 9.3](https://eclass.uop.gr/modules/document/file.php/2343/Alouini%20Simon.pdf#page=278) integrate a product of moment generating functions for independent fading paths with maximal-ratio combining. For binary phase-shift keying take $g=1$, Nakagami shape $m_i=1/2$ and mean signal-to-noise ratio $\bar\gamma_i=\sinh^2(a_i)/2$. Then the factor for path $i$ is
$$
 (1+\bar\gamma_i/(m_i\sin^2\phi))^{-m_i}
   =(1+\sinh^2(a_i)\sec^2\theta)^{-1/2},
 \qquad \theta=\pi/2-\phi .
$$
This is exactly the factor in [the unequal-pair error (1)](NOISE87.md#exact-comparison-of-unequal-pairs). A zero ratio of signal to noise gives a factor of one. The physical data models differ. The calculation in NOISE87 shows why the real Gaussian test with exchanged variances has that error.

**The partition bound has a direct precedent.** [Dall’Aglio and Di Luca, Propositions 3.1 and 3.3](https://arxiv.org/pdf/1110.4241#page=7) bound the best minimum utility over partitions by integrating the largest weighted utility density, for any simplex of weights. They describe minimisation over the weights on [p. 11](https://arxiv.org/pdf/1110.4241#page=11). [Jaśkiewicz and Nowak, Corollary 1](https://arxiv.org/pdf/1712.07577#page=4) give a related purification result on atomless spaces. One may replace random assignments by measurable assignments preserving finitely many integrals under their hypotheses. This does not ensure smooth gains or separated supports.

For prescribed positive half-log variance ratios $a_i$ in [NOISE87](NOISE87.md), put
$$
 h_i(w)=\frac{[\sinh(w-a_i)]_+}{\sinh a_i}.
$$
By (2), $s^2\le\int f_i^2 h_i\,d\nu$. The pointwise maximum argument therefore gives
$$
 s^2\sum_i\alpha_i\le\int\max_i \alpha_i h_i(w)\,d\nu
 \qquad(\alpha_i\ge0).
$$
There is no need to assume the gains avoid negative $w$. Taking the positive part has already relaxed that constraint. The balanced threshold in (4) follows on using equal weights and equal ratios. Attainability by smooth approximations needs the separate symmetry and boundary argument in NOISE87.

For the bound in [NOISE87 (3)](NOISE87.md#a-limit-on-all-disjoint-pairs), choose the angle-dependent weights $[L_\theta(a_i)-d]_+$, omit pairs at or below $a_0$, and enlarge the pointwise maximum to **all** $a\in[a_0,w]$ when $w>a_0$. This last relaxation removes dependence on the particular ratios and gives an upper bound on their summed log factors for every disjoint design. The fair-division result alone supplies neither this objective nor the numerical band edges. The unequal bands provide one design, not an assertion that a single partition maximises the integrand at every angle.

The follow-up search on 27 December 2026 covered the finite controls and the explicit formulae in NOISE87. It included stochastic transport, damping and optical tomography, bridge potentials, varying sprinkling density, exponential gain in random media, unequal fading branches, Craig integrals, weighted partitions, generalised allocation, sensor selection and power allocation. We checked indexed arXiv text, recent preprints, GitHub and Zenodo. We found no earlier example in the accessible sources of the proposed timelike variance law for a smooth interior perturbation of this inverse, or of the specific all-ratios bound (3) and eight-band numerical comparison for the cube. The general integral, optimisation and concentration methods should receive credit separately.
