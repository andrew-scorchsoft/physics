# What could falsify the extensions?

D58 and D59 · 27 December 2026 · Before the calculations

* A finite-density prediction needs an error bound or an independent test on the observable concerned. Reject an extrapolation of the asymptotic curve as a finite-density guarantee. Check the necessary number of points before launching a full simulation.
* In a matched count versus volume comparison, keep every vertex on the same Poisson sample. A shared leading exponent does not guarantee a common crossing. Check whether the signed endpoint norm equals the volume norm, and whether their normalised inner product could have magnitude one.
* Reject a shape argument based only on the tips. Check the transverse displacement law, frequency localisation, the full end factors and the upper bounds after the shape change. Do not transfer far-side escape to a different pulse without proof.
* Check any computed constant by independent methods. Distinguish exact statements, numerical estimates and conjectures. Never infer a signed tube median from a linear detector.

## Finite counts and flat directions, before the tests

D61 and D62 · 27 December 2026

* For the full signed cube detector at $R=4$ test whether the standard deviation ratio exceeds two at accessible densities. Primary benchmark $T=L=1$ and secondary $T=1,L=2$. Also examine $T=1,L=4$ for attenuation. These choices allow complete finite samples. The working conjecture is a ratio above two for the primary case. Report uncertainty, concentration of the second moment and null samples. Neither an empirical ratio nor a reduced kernel proves the full ratio. A small variance from missing rare samples would disqualify a claimed calibration.
* Use the same points for both rules. Record the result of at least one direct implementable comparison with a bounded event if second moments are unreliable. A useful observable is the probability of a larger absolute reading with counts conditional on a timelike source–receiver connection. Since the target is small and the windows often empty here, this does not by itself test recovery. Check the exact mean identity separately.
* Try to enclose the variance ratio without Monte Carlo by comparing a positive lower bound for counts with an upper bound for volume. A bound must include the full inverse, sampling of both windows and the common random geometry. Test the unit crossing separately.
* For quartic directions a vanishing overlap can swamp an absolute remainder. Require relative control, including high frequencies, endpoint replacement, rotated axes and the central density tails. Test against the quadratic limit. Do not transfer the far-side theorem to new shapes without proof.

## How much does co-rotation buy in a finite experiment?

G21 directions D71, D72 and D73 · 27 December 2026 · Before looking at any of these simulations

* D71. Keep $R=4$, $T=1$ and use the aligned quartic pairs of FLAT. Use one Poisson process at each draw. The primary setting is $L=2$, $N=8$ equally spaced common rotations over $[0,\pi)$. Secondary settings are $L=1,4$ and nested grids $N=1,2,4,16$. Record empirical variance reduction relative to a uniformly chosen single orientation, using all $N$ marginal readings for its second moment and the same estimated mean. Check the identity via within-draw dispersion. Ten per cent variance reduction is our illustrative materiality threshold at the primary setting. Record block variation, dominance of rare samples, timing and the cost in repeated solves before claiming efficiency.
* Use a separately interpretable bounded statistic. On each draw where $\sum S_j^2>0$ compute $F_N=1-(\sum S_j)^2/(N\sum S_j^2)$. Report the fraction of these nonzero draws, the conditional mean of $F_N$ with a bounded-variable confidence interval, and the conditional fraction with $F_N\ge0.1$. The test is whether the primary conditional mean also exceeds 10%. This weights configurations equally, unlike the variance comparison. Do not use the bounded result to certify a population variance ratio. Report misses and any discrepancies. Validate by a second sampling route and direct checks against the small solver. Use no tuning of the window shape after a run.
* D72. Try to improve the certified interval for the absence of a crossing, or bracket one using the full inverse. A sign-blind upper bound cannot locate the crossing without an independent lower bound. Do not fit the finite centre from rare tails.
* D73. Hold the target direction fixed. Exhibit a perturbation with an actual preferred direction and an explicit bias test. If a response family has more harmonics than the weights reproduce, do not claim a general correction. A change of the detector response is distinct from a change in the probability law of the geometry or the mean propagation operator.

## Finite angular tails and intensity changes

D77 and D78 · 27 December 2026

* D77. Keep the primary geometry, sampling law and 10% population variance benchmark of D71. A certificate must include every amplitude and any mean correction. A confidence statement must specify a failure probability. Check the largest observed contributions against any proposed analytic bound. If neither decides the sign, give the strongest justified interval or one-sided result and name the missing control. Treat results based on existing sample summaries as retrospective.
* D78. Hold the nominal weights fixed when the intensity changes. Test a bounded spatial profile of score norm proportional to the square root of log L, then look for a stronger interval. Require a limit, a response estimate or a counterexample for the actual reading. Failure of the likelihood bound alone cannot imply movement of a crossing. Distinguish the mean, variance and distribution. Compare any exact rescaling with the known homogeneous law.

### D77 confirmatory run

A discarded pilot of 200,000 planted-path draws (seed 770001) informed allocation and sample size. Keep its five category multipliers 4,1,1,1,0.4 and 50% mixture. Use **32,000,000 fresh draws**, eight blocks of four million with seeds 771001 through 771008. For the two population variance reductions and the fraction of the eight-angle saving captured by two, invert the nonnegative product tests in TILT.md with joint 99% coverage. Use 1/600 per side per ratio. For a trial ratio t in [0,0.12] use per-draw factors 1 ± (1.2 / total) times the estimated saving minus t times estimated variance, with the multiplier applying to the entire difference. For the capture fraction on [0,1] use 1.5 / total against the difference of the two savings. Subtract a conservative truncation allowance from each signed difference. Include the independent product for the squared mean. The 10% test uses the upper side of the eight-angle comparison. Allow inconclusive outcomes. Sampling guarantees presume independent draws and exact arithmetic.

## D87. Finite mirrored readouts

27 December 2026 · Plan before the finite draws

The G21 v6 benchmark $R=4, |b|=1$ requires $X\ge25$ for a valid intensity over the causal hull. Do not simulate it with a negative intensity or silently clip the profile. Use instead the **finite** contrast $s=b/X=0.04$ on $Q=4(z^2-y^2)$ throughout, with both signs. Thus $b=0.04X$ varies. This is a model calculation with no direct observational prediction.

* Keep the same source, detector and nominal six coefficients. Use $\rho=4$, $L=1,2$ on identical point sets, $T=\rho^{1/4}/\sqrt L$, $X=T/L$. The primary comparison is the eight mirrored pairs in Figure 4 at $L=1$ with no added noise. Also report one broader odd pair with gain $2z\exp[0.05(1-1/Q)]$ on $Q>0$, zero elsewhere, and its exchange. Use a common scale on the figure gains so that the largest peak equals one. Repeat for $\rho=1,L=1$ and $\rho=16,L=1,2$ as secondary settings.
* Use 16 blocks of 65,536 draws at density 1, 16 of 32,768 at 4 and 16 of 1,024 at 16. Seeds are $870000+100\rho+i$ for $0\le i<16$. Use paired thinning with a common proposal for plus and minus, and the same outer process for a control in which only points **outside both windows** have a density contrast. This separates information carried by occupancy from a change in propagation. Also test the sign using the receiver point coordinates alone via their likelihood ratio. These controls have different data or different geometry. Do not subtract their accuracies as if effects added.
* Compare the two energies. Use the expected half credit for ties. Add a separate fixed noise condition of independent Gaussian errors per signed sum with standard deviation $10^{-10}$ in the units of the physical reading $S$ (an illustrative absolute noise level, not a calibrated instrument). Share each Gaussian vector between signs to reduce simulation variance. For each independent pair use half the difference of the two positive decisions as the advantage over chance. Include every draw, including ties and empty windows. Use simultaneous 99% bounded-variable intervals for up to 64 mean advantages or paired differences. Treat any other diagnostics as descriptive. The demonstration of above-chance accuracy requires a positive lower bound. A material advantage here means at least five percentage points above chance, distinct from the limiting benchmark. If intervals overlap the target say so.
* Cross-check against a second solver on exported point sets, exchange symmetry and support or occupancy probabilities. Give deterministic ceilings from empty supports where possible. Precision, gain and support can each block the limiting prediction at finite density. A negative or unresolved finite test leaves the asymptotic proof intact.

