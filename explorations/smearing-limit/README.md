# When one random spacetime recovers an ordinary wave

D49 · 27 December 2026 · Working proofs, checked by AI only

**Yes, changing the smearing can recover the wave.** The same recursive rule that failed with fixed weights in [D43](../finite-detectors/FIXED.md) works for a range of density-dependent weights. The smoothing length can still go to zero in physical units. How fast it goes to zero matters.

**Follow-up.** [D51](../typical-smearing) now closes the middle row of the original table below and locates the transition in probability up to constant factors.

## The experiment

A smooth source emits a pulse. A smooth receiver sits a fixed distance away along a light ray. Populate flat four-dimensional spacetime with a Poisson process of density $\rho=\ell^{-4}$. The two windows, every intermediate step and the counts inside those steps all use the same points. The experiment gives **one signed number** on each sample.

Use the [specified six-layer rule](MEAN.md) from Gravity 13. It gives each step a weight depending on how many points lie strictly between its ends. Longer chains multiply these weights and the measurement sums over all chains. The smearing length $h=\ell_k$ sets $\epsilon=(\ell/h)^4$, the fraction used in computing the binomially averaged weight. Both $\ell$ and $h$ shrink. The continuum target is the positive retarded pulse of the ordinary massless wave equation.

In units of the [fixed window width](../finite-detectors/FIXED.md) take $h=\ell^\alpha$. The mean tends to the **same** continuum answer in every row.

| Choice as $\ell\to0$ | Mean-square error | Reading on one random sample |
| --- | --- | --- |
| $0<\alpha\le2/3$, for example $h=\ell^{2/3}$ | Tends to zero | Converges in probability to the continuum pulse |
| $2/3<\alpha<79/80$, for example $h=\ell^{3/4}$ | Diverges | D49 alone was inconclusive. [D51 proves escape](../typical-smearing) |
| $79/80\le\alpha\le1$, for example $h=\ell^{0.99}$ | Diverges | Magnitude beats every fixed power of density in probability |

The boundary $2/3$ for pure powers in mean square is exact. The bound $79/80$ for escape is only sufficient. **The middle row was a limitation of the original proof.** The table gives no estimate of the density at which an experiment or simulation would start to show these effects.

## A finer test than powers

Let $D$ be the fixed duration of the apparatus, $T=D/h$ and $x=D\ell^2/h^3$. All comparisons use dimensionless quantities. For the fixed pulses there are positive constants $c<C$ such that, eventually,

* $x\le c\log T$ gives convergence in mean square and hence in probability.
* $x\ge C\log T$ forces divergent variance.

The inequalities mean that the corresponding condition holds along the chosen sequence as $h\to0$. The [variance transition](TRANSITION.md) is narrow. At fixed $h$, going between any two fixed positive variance levels takes a change of order one in $x$, while the location is of order $\log T$. Its leading constant is unknown. At $h=(D\ell^2)^{1/3}$, for example, $x=1$ and the bound on the standard deviation is $O(\log T/T)$.

## Where the result comes from

| Step | What has to be shown |
| --- | --- |
| [Mean and stability](MEAN.md) | The specified rational coefficients have no growing mean mode. The mean error for separated pulses is $O(h^2)$. |
| [Upper bound](PROOF.md) | Inserted points can change a count as well as supply a vertex. Keep both contributions and sum the noise over **all** orders. |
| [Inside a chain](INTERIOR.md) and [at the receiver](TERMINAL.md) | Use the vanishing light-cone moment while the sign is still present. Bound the result uniformly even when the incoming field oscillates rapidly. |
| [Lower bound](LOWER.md) | Insert a chain of approximately $\log T$ points. Arrange the directions and the ends so that paths missing those points cannot cancel the main term. |
| [Typical failure](ESCAPE.md) | With much weaker smoothing, expose independent choices at a sequence of bends. The signed measurement is unlikely to lie in any given polynomial-sized interval. This uses [G13 v4](../../papers/gravity/gravity-13/typical.tex). |
| [Many detectors](KERNEL.md) | In the successful regime, the random response kernel converges in a negative Sobolev norm on bounded regions. A single sample works simultaneously for a bounded smooth class of tests. Along geometric sequences the convergence is almost sure under the stated conditions. |

For someone simulating causal-set wave propagation, the useful comparison is between the first and third rows of the table with the **same** detector. A check of the ensemble average alone would give both prescriptions a pass. The estimates concern a particular flat-space scalar model. They give no astronomical prediction, and do not settle the dynamics of spacetime or quantum gravity.

## Reproduce the checks

From the repository root with Python 3.12, run the following in a disposable virtual environment with assertions enabled.

~~~sh
python -m pip install python-flint==0.9.0
python explorations/smearing-limit/check_mean.py
python explorations/smearing-limit/check_contacts.py
~~~

* [The interval certificate](check_mean.py) checks the exact moments and encloses the complex symbol on both sides of its cut by conjugation. It used 25 upper-lip intervals. An independent repeat with higher precision and a longer series gave the same cover.
* [The counting test](check_contacts.py) compares the chain recursion with direct inclusion–exclusion. Both explicit shared-endpoint controls and all 360 seeded finite examples agreed exactly.
* Independent AI readers checked the mean proof, the two Fourier estimates, the upper sum, the variance obstruction, the endpoint geometry and the probability argument. A separate calculation suggested the scale $x$ without seeing the result. The proof is not formally verified. The finite checks do not decide the continuum limit by themselves.

The [literature review](PRIOR.md) separates the known thinning formula, spectral representation and moment cancellation from the question about the recursive inverse on one sample. We found no earlier example of the combined bounds in the accessible sources. Related material by Bai is embargoed, and the search records other access limits. No outside specialist has checked these arguments.

## Subsequent result

[The detector transition](../detector-threshold) answers D52 and D54 for these same windows. The [combined paper](../../papers/gravity/gravity-21) derives the centre to additive $o(1)$ and finds a Gaussian law for the entire detector on the transition scale. The numerical onset and the effect of other pulse shapes remain open.
