# What could already explain the detector threshold?

D52 and D54 · Independent search · 27 December 2026

**We found no earlier example** locating the variance-one crossing to leading order or giving the probability law through that crossing for the [six-layer inverse](../smearing-limit/MEAN.md) between these [two sampled pulses](../finite-detectors/FIXED.md). We also looked for a more precise result giving an explicit centre to within a bounded error or covering other smooth pulse shapes. The search has gaps, particularly the direct comparison with Bai below.

In window units put $T=1/h$, $X=\ell^2/h^3$ and let $X_*(T)$ solve $\operatorname{Var} S=1$. Let $\lambda$ denote the limiting positive rate in [POINT §1](../typical-smearing/POINT.md). For $X$ comparable to $\log T$, the more specific statements checked were

$$
 \log\operatorname{sd} S
 =2\sqrt R\,\lambda X-\log T
   -4(\log X-\log\log X)^2+O(\log X)
$$

and, for each fixed $s$ at $X=X_*(T)+s$, Gaussian fluctuations of the centred reading with limiting **standard deviation** $\exp(2\sqrt R\,\lambda s)$. These are the search targets. The logarithmic estimate alone cannot give the fixed-shift law. Its remainder is larger than the change being measured. D52's original variables are $DT$ and $DX$ for $D=R+1$.

## Closest work on the same question

* [Sorkin, p. 10](https://arxiv.org/pdf/gr-qc/0703099#page=10) asks whether averaging the field after evolution could hide the growing fluctuations. [Aslanbeigi, Saravani and Sorkin, Appendix D](https://arxiv.org/pdf/1403.1622#page=25) give a smearing construction preserving the continuum average. The question here concerns the spread of the result of evolution on a single sprinkling.
* [Dowker, Henson and Sorkin, §3.2](https://arxiv.org/pdf/1009.3058#page=9) bound fluctuations of a detector fed by direct links. [X, Dowker and Surya, p. 17](https://arxiv.org/pdf/1701.07212#page=17) leave fluctuations of their Green functions open. [Tsilioukas et al., §IV B](https://arxiv.org/pdf/2612.35925#page=9) give finite simulations of propagation with another operator. The [Causal Set Wave toolkit](https://github.com/pikaism/Causal-set-wave) reports numerical instability in 1+1 dimensions.
* [Canli, open question 1](https://github.com/arhancanli/quantavane-stable-causal-set-dalembertian/blob/main/paper/main.tex#L454-L458) explicitly asks about a stable operator on one sprinkling. His [operator bounds and action theorem](https://github.com/arhancanli/quantavane-causal-set-fluctuations/blob/main/paper/main.tex#L52-L66) include a fourth moment for one application to a given field and anti-concentration for the unsmeared action. The input field in the inverse depends on the same points as the operator. Iterating that fourth-moment estimate would require additional work.
* **A common threshold and a Gaussian law already occur in causal sets.** For the two-dimensional action [Corollary 2 of the Evidence Press release](https://evidencepress.org/releases/causal-set-action-fluctuations/) gives the same recovery criterion in probability and mean square and a normal limit at critical scaling. The [two-dimensional curvature calculation, Corollary 3](https://evidencepress.org/releases/causal-order-curvature-precision/), also gives a sharp probability criterion for a prescribed field. Neither observable sums signed chains of all lengths through the intervening random region.
* Within this project, [G13 v8, Theorems 13 and 15](https://github.com/andrew-scorchsoft/physics/blob/445a94510f4c6aef5b4bb03385ecee44afb8543d/papers/gravity/gravity-13/noise.tex) already identify the same leading weak-noise rate for typical point growth and root mean square growth. They take late time first at fixed smearing, with two inserted points. [D49](../smearing-limit/TRANSITION.md) controls the width between variance levels. [D51](../typical-smearing/README.md) bounds the location of the probability transition up to constant factors. Its [interior normal approximation](../typical-smearing/POINT.md) concerns an inserted point pair with random displacement. A proof for the detector needs the signed sum over both sampled windows, including the count changes, in one joint limit.

## What transfers from stochastic propagation?

**An exponential rate can miss a power.** [Chen and Dalang, (3.1) and Corollaries 3.2–3.3](https://arxiv.org/pdf/1401.6506#page=25) give an instructive comparison for a unit-speed wave with multiplicative Gaussian white noise of strength $b$ in one spatial dimension. At the origin, with unit impulse initial velocity and zero displacement, the second moment is $I_0(|b|t/\sqrt2)/4$. With unit constant displacement and zero initial velocity it is $\cosh(|b|t/\sqrt2)$. The same exponential comes with different powers of $t$. Even exact knowledge of a point exponent need not locate a detector transition.

[Balan and Ndongo](https://arxiv.org/pdf/1505.04167) prove weak intermittency for a Lévy-driven wave. [Balan and Song](https://arxiv.org/pdf/1704.02411) study second-order Lyapunov exponents with constant initial data. [Balan, Chen and Chen](https://doi.org/10.1214/21-AIHP1207) and [Wang, Xia and Zheng, Theorem 1.2](https://borowiecki.dev/pdf/2611.37469#page=5) obtain precise moment growth with time-independent Gaussian noise. Those models do not include changes in overlapping Poisson interval counts.

**Variance can misdiagnose recovery.** In [Kim and Yi, Theorem 1.1, p. 4 and Lemma 5.1](https://arxiv.org/pdf/2009.09658#page=4), take the parabolic Anderson example started at one, averaged over radius $e^{at}$. Its moment exponent is $\gamma(p)=p(p^2-1)/24$. For $1/12=\gamma'(1)<a<\gamma(2)=1/4$ the average converges in probability to one while its variance grows exponentially. This explains why D54 needs an argument beyond D52.

**Time matters in normal approximation.** [Delgado-Vences, Nualart and Zheng, Theorem 1.1](https://arxiv.org/pdf/1812.05019#page=2), [Balan and Zheng, Theorem 1.1](https://arxiv.org/pdf/2302.14178#page=5), [Balan and Stephenson, Theorems 1.4–1.6](https://arxiv.org/pdf/2602.23137#page=7) and [Milesis and Li, Theorem 1.1](https://arxiv.cnoctave.top/pdf/2612.17288#page=3) study spatial averages of waves at fixed times as the radius grows. [Tudor and Zurcher](https://www.sciencedirect.com/science/article/abs/pii/S0304414924000395) allow time to grow for the excursion volume of an additive Gaussian wave. [Caravenna, Sun and Zygouras, Theorem 1.1](https://arxiv.org/pdf/2109.03766#page=5) have a critical window for random measures on pairs of endpoints in a two-dimensional directed polymer. The environment, evolution and limit law differ. The martingale normal approximation in [Mourrat, Theorem 3.1](https://arxiv.org/pdf/1105.4485#page=3) is known. Its use requires a concentrated predictable quadratic variation and control of jumps for the actual normalised signal.

## How far can endpoint asymptotics go?

The one-dimensional logarithmic saddle is **KNOWN**. [Asmussen, Jensen and Rojas-Nandayapa, Propositions 2.1–2.2 and Corollary 2.3](https://pure.au.dk/ws/files/69804982/math_thiele_2013_06.pdf#page=6) give the Laplace transform of a lognormal variable to relative error $O(1/\log\theta)$. For example, completing the square after putting $v=e^y$ gives, for $a>0$ and fixed real $m$,

$$
 \int_0^\infty v^m e^{-a\log^2 v-\theta v}\,dv
 \sim \sqrt{\frac{\pi}{a(1+w)}}\,
 \exp\!\left(\frac{(m+1)^2}{4a}-a(w^2+2w)\right),
 \qquad
 w=W\!\left(\frac{\theta}{2a}e^{(m+1)/(2a)}\right).
$$

Here $W$ is the positive real Lambert function. Thus a term involving $(\log\theta-\log\log\theta)^2$ is expected for a face with this profile. This scalar calculation does not determine which faces contribute, their combined coefficient, the transverse integrations or the loss from a changed count at either end.

For other flat pulses the scale itself can change. Minimising $a/v^p+\theta v$ for $p>0$ gives a cost of order $\theta^{p/(p+1)}$. [Johnson, §3](https://arxiv.org/pdf/1508.04376#page=5) treats related endpoint saddles for Fourier transforms of smooth bumps. An explicit detector centre with bounded error would require controlling the remaining log prefactors to bounded error too. For an explicit centre with error tending to zero, a relative asymptotic for the complete variance would suffice if its local slope stays bounded away from zero. This would let simulations target a particular variance without first measuring the crossing.

## Search scope and limits

I followed the [D49](../smearing-limit/PRIOR.md) and [D51](../typical-smearing/PRIOR.md) searches, references and subsequent work. I searched the web, arXiv including indexed full text, GitHub repositories and source, indexed Zenodo records, [Quantavane](https://quantavane.com/results/new/) and [Evidence Press](https://evidencepress.org/releases/), including December releases. Terms included single sprinkling, stable d'Alembertian, response under thinning, retarded Green function, weak disorder, time-dependent averages, intermittency, hyperbolic Anderson, Gaussian limits, renewal and Lyapunov exponents. I repeated the search for the proposed window using critical scaling, finite detectors, moving time, impulse data, polynomial prefactors, lognormal Laplace transforms and flat bump asymptotics.

[Bai, Zenodo 22810458](https://zenodo.org/records/22810458) describes coordinated thinning, stochastic response and a smooth-source finite-detector example. I checked the record. Its files are embargoed until 7 March 2027 and I could not locate a public manuscript. For Kaneko and Khedayr I relied on the [earlier repository review](../named-problems/final-checks/search-r100/REPORT.md). I checked the abstract and introduction for Tudor and Zurcher and used mirrors for two recent preprints linked above. Search results cannot establish priority.

## Follow-up on the explicit centre

After the relative variance formula in [LOCATION](LOCATION.md) we repeated the search on 27 December 2026 for causal-set retarded inverse fluctuations, critical Gaussian limits with smearing, a joint variance asymptotic, Lambert W, a fixed smooth source and receiver, and growing-time weak-noise Poisson wave averages. We included indexed GitHub and Zenodo results, the [Bai record](https://zenodo.org/records/22810458) and work on [precise wave moments with time-independent noise](https://web.math.utk.edu/~xchen3/AIHP1207.pdf). We found no earlier example of the signed endpoint constant or the resulting crossing formula for this detector. The public description of Bai's work addresses finite-order response identities and detector quadrature, and the underlying embargoed material is an unresolved comparison. No priority claim rests on the Lambert function, a Gaussian martingale argument, or a renewal theorem in isolation.

