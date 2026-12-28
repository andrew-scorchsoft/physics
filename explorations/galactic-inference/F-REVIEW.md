# What a finite set of probes can certify

D164, F and H. A survey designer needs to know whether a bound survives fixed probe errors and a change of physical scale. I tried a persistent small tail, a tail beyond the enlarged aperture and two scaled copies of one source. This checks the arguments and constants in [BUDGET](BUDGET.md), [SCALE](SCALE.md) and the relevant [optical inversion](OPTICS.md). It makes no priority claim. No outside specialist has checked this review.

**Verdict.** The displayed bounds survive. **FALSE** if read as exponential decay of total uncertainty at fixed nonzero worst-case error. Only the truncation term decays exponentially for a fixed interior interval. The scale and range obstructions survive under their stated restrictions.

## A fixed error can hide a fixed signal

Choose a non-negative smooth bump supported strictly beyond $B$. At any fixed $0<R<B$ its positive amplitude gives a strictly negative mass change. On $0\le z\le\zeta<1$ the change in $F$ from zero is uniformly bounded by a constant times that amplitude, including at the centre. For any fixed $\delta>0$ choose a **single** positive amplitude small enough to meet $|F|\le\delta$ everywhere, the tail cap $\eta>0$ and the matter constraints in OPTICS. It works for every number and placement of probes. The same argument works directly with a common positive absolute compactness tolerance.

For bounded errors the two states can report the midpoint of their predictions at each query if half their separation is within each error bar. This defeats even adaptive queries. At a fixed target radius one of the two states then incurs expected absolute error at least half the gap, by the triangle inequality. The gap can be tiny but stays fixed as the probe count rises. Independent Gaussian repetitions are a different experiment.

## Independent check of the upper bound

With $x=(B/b)^2$, the optical tail identity reads
$$
 F(z)=-\frac1{2\pi}\int_0^1
 \frac{\Delta\alpha(B/\sqrt x)}{(1-zx)^{3/2}}\,dx .
$$
This verifies the sign, the factor of two and the absence of a residual scale $B$. For a constant tail the kernel integrates to $[(1-z)^{-1/2}-1]/(\pi z)$ including the prefactor in magnitude. At $R/B=1/2$ the multiplier for $|\Delta A|$ is $0.04924271076$. With the example in OPTICS this gives $0.09957866$ of $m_c$. For a $K/b$ cap, substituting $b=R/\sin u$ leaves $K\int_0^\theta \tan^2u\,du/(\pi R)$ as claimed.

Here is a second derivation of the interpolation estimate. Expand about $a=\zeta/2$, write $z=a(1+w)$ with $|w|\le1$ and put $d=1-a$. Change variables to $v=dx/(1-ax)$, where the numerator denotes the product $d\,x$. Then
$$
 (1-zx)^{-3/2}\,\mathrm{d}x
 =\frac{(1-(a/d)vw)^{-3/2}}{\sqrt{d(d+av)}}\,\mathrm{d}v .
$$
The weight is at most $1/d$. In the binomial series the integrated coefficient of $w^j$ has magnitude at most
$$
 \frac{\eta}{2\pi d}\frac{(3/2)_j}{j!(j+1)}(a/d)^j.
$$
The factorial ratio starts at one and decreases by the factor $(j+3/2)/(j+2)$. Since $a/d<1$, the uniform error of a degree $n-1$ polynomial is at most
$$
 E'=\frac{\eta}{2\pi(1-\zeta)}
 \left(\frac{\zeta}{2-\zeta}\right)^n
 \le \frac{\eta\zeta^n}{2\pi(1-\zeta)}.
$$
At the specified nodes the polynomial is bounded by $\delta+E'$. On these nodes the cosines of orders zero to $n-1$ are orthonormal for the discrete mean after multiplying the nonconstant ones by $\sqrt2$. Hence the Euclidean norm of the expansion coefficients is at most $\delta+E'$. The basis vector at any point has norm at most $\sqrt{2n-1}$. Cauchy–Schwarz gives
$$
 |\Delta(m/r)|\le z\big[\sqrt{2n-1}\,\delta+
 (1+\sqrt{2n-1})E'\big].
$$
This implies the stated constants $2n-1$ and $n/\pi$, also for $n=1$. Neither argument proves optimality. Both need identical continuous inner deflections, a common lapse and a fixed gap to the aperture edge.

Indeed $\partial A/\partial(m/r)=1/[(1-q)s^3]$. It is at least one and at most $1/(d_0s_{\min}^3)$ on the segment between the models. Two models fitting one reading with absolute mass error $e_i$ in geometrical units can differ in compactness by $u_i=2e_i/r_i$. Thus $\delta_i=u_i/(z_i d_0s_{\min}^3)$ is the correct pairwise bound. The smallest node is $\zeta\sin^2(\pi/(4n))$. A fixed absolute mass tolerance costs order $n^3$ in this conversion at a regular centre since $r_i$ there scales as $\sqrt{z_i}$. A guarantee for the inner mass does not recover the unmeasured exterior curve.

## Testing a known pair

For $T\ge\tau$, first and last exposure starts can differ by at most $T-\tau$, giving the stated count for positive spacing. A uniform beam captures at most $\min(2h,\ell)$ of the support length. With real Gaussian readings and equal costs, attenuating the best standardised reading by $d_j/D_*$ leaves exactly $1-(d_j/D_*)^2$ of the variance to supply independently. This simulates the next observation conditional on any past choices. At $D_*=0$ the laws coincide. Otherwise the oriented sum has mean $\pm nD_*/2$ and variance $n$, so both conditional errors equal $\Phi_{\rm N}(-D_*\sqrt n/2)$. The equal-prior optimum therefore also attains the minimax bound.

For $D_*=1$, the continuous threshold is $10.82217382$ readings. Ten give error $0.05692315$ and eleven give $0.04862721$. For zero threshold error I summed the binomial probabilities with $p=0.69146246$. Fifteen signs give $0.05838717$ and seventeen give $0.04781230$. A bounded threshold offset costs at most $e$ in the normal argument. Two counters ranging from zero to $n$ suffice with the stated serial bit cost, after analogue comparison. This does not prove a minimum memory or arithmetic budget. The real-valued optimum provides a lower bound on the error of encoders using the same readings.

## Which comparison fails?

For any preassigned finite aperture multiplier $L\ge1$ put the bump strictly above $LB$ and fix a finite outer cutoff enclosing it before choosing the positive-pressure background. The Abel inverse below the bump has strict sign at every positive interior radius. The lapse stays fixed and both pressure margins persist for sufficiently small amplitude on the affected compact ball. Thus the enlarged record has exactly zero acceptance gap while the mass gap is positive. This refutes universal recovery of a positive *fraction* of each hidden difference. It permits useful absolute error bounds as $L$ grows. In the ramp example $e^z=1+z$ gives $2(e^{2z}-1-2z)/(2z)^2=1/2$ at the reference start. No analogous support restriction forces a lens signal into the next annulus.

Under homology the density scales as $\lambda^{-2}$ and proper volume as $\lambda^3$. The baryonic conclusion requires the baryonic component to scale with the family too. A corresponding nonzero speed measured on a finite flat region is invariant, as is $\kappa$ times a scaled duration. A finite-mass system need not have a nonzero speed at infinity. Both accelerations inferred from the scaled mass and speed vary as $\lambda^{-1}$. A fixed deep-law scale would require $\lambda^{-1/2}$ for the inferred total acceleration. For a doubling the two Tully–Fisher speed targets differ by a factor $2^{1/4}$. Their symmetric fractional error intervals are disjoint below $(2^{1/4}-1)/(2^{1/4}+1)\simeq0.08643$. Identical output laws cannot then succeed with probability above one half on both. This assumes a covariant observing protocol as well as reconstruction, including the calibration, selection and noise. It does not test an observed population with extra dimensional inputs.

Against the [observer goal](../joining-up/OBSERVER-GOAL.md), the simple pair has matching achievable and impossible error thresholds for full real readings. The broader class has a sufficient design, an exact ambiguity and a persistent bounded-error example. It lacks a matching general rate or a transferred physical law. The open design question is how tightly one can bound the mass at a chosen radius with errors on both the inner deflections and the local probes under a specified matter model.
