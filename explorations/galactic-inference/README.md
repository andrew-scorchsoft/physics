# Could missing information explain missing mass?

**D164 · 28 December 2026 · Research notes, AI derivations and checks only.**

Incomplete observations can hide **where mass is**. We found no mechanism by which incomplete information supplies the gravitational pull missing from the visible matter. Two tests make that distinction concrete.

* [A pair of exact spherical models](OPTICS.md) differs in the mass inside every positive radius in the observed optical region. Both give exactly the same circular speeds and bend every tested ray by the same angle. Both satisfy Einstein's equations, conserve stress and can have non-negative density and pressures satisfying the dominant energy condition. The difference can be very small. Both models contain gravitating energy. That seed has no smooth kinetic exterior. [D170](kinetic/README.md) now realises the same ambiguity on a different seed using one massive particle species, with a linear radial stability estimate in a specified norm.
* [The SPARC test](SPARC.md) lets each galaxy use its most favourable positive average of visible-matter speeds. In 128 of 129 eligible galaxies even the fastest such input over the outer fifth of the measured radius falls short after subtracting twice the listed speed error. The median shortfall is 41.87 km/s. Allowing the whole tabulated curve leaves 99. The true telescope and fitting pipeline can do more than average listed speeds.

## The strongest restriction on pressure

Imagine a circular orbit at 200 km/s, measured locally in an isolated static spherical system. Write $q=(v/c)^2$ and $m_c=rq/(1+2q)$ in geometrical units. This is the enclosed mass implied by **zero radial pressure**. No flat rotation curve is required for the following test.

Suppose an independent observation caps the mass throughout the exterior by $M$, transverse pressure is non-negative out to infinity, there are no thin shells and the lapse tends to one. For $x=M/r<1/2$, the [exterior comparison](EXTERIOR.md) and [pressure check](G-REVIEW.md) give
$$
 \frac{m_c-m(r)}{m_c}=\frac{4\pi r^2p_r}{q}
 \le\frac{x^2}{q\sqrt{1-2x}\,[1-x+\sqrt{1-2x}]}.
$$
Even a cap **ten times** $m_c$ limits the possible positive contribution to **0.00223%** of $m_c$ at that speed. This is an illustrative conditional ceiling. We have measured no such independent cap for the SPARC sample. A cap inferred by assuming the halo under test would be circular. A very loose cap gives little information. The argument allows large effects of radial tension in the opposite direction and fails if the transverse stress can be tensile.

Without this exterior information, an exactly flat decade of circular speeds at 200 km/s and the dominant energy condition still require at least **49.50%** of $m_c$ at the outer edge. Ordinary slow particles lead to a much stronger floor. [Derivations, a bound for finite radial bins and the failure of a pressure-only example](PRESSURE.md). The assumptions differ. Neither percentage estimates a universal fraction of dark matter.

## How to expose hidden mass

Take the whole gravitational redshift profile as known. In the spherical model without trapped rays, perfectly calibrated bending angles at **all** impact parameters then determine the total mass and pressures. With angles only up to $B$, an unobserved change outside the field can exactly offset an interior mass change. This is a difference between two positive sources. Positivity would instead forbid an individually invisible, non-vacuum-like source on a fully covered set of positive null tests.

1. **One sign.** If two candidate bending curves differ with one sign outside the field, one exact extra interior mass value separates them. A calibrated radial oscillation frequency of a slightly perturbed circular orbit can give such a value away from marginal stability.
2. **Up to $k$ changes of sign.** Exactly $k+1$ such values suffice in the worst case. Without a sign bound, any finite list can fail. [Proof](OPTICS.md) · [Independent zero count](OPTICS-REVIEW.md) · [Synthetic forward test](NUMERICS.md).
3. **Precision.** With exact inner angles and a bound on the unobserved difference, the mass uncertainty from the tail falls quadratically well inside the field. Carefully placed exact probes improve it exponentially on a fixed smaller interval. A common systematic uncertainty can leave a permanent floor. For a calibrated pair separated by one standard deviation in the best additional independent Gaussian reading, eleven real readings or seventeen transmitted signs suffice for 5% error. [Budget](BUDGET.md) · [Error checks](F-REVIEW.md).

An actual survey often measures reduced shear or image positions, not absolute bending as a function of impact parameter. The usual mass-sheet transformation keeps reduced shear unchanged by rescaling shear and adding a uniform convergence term. Multiple source distances can constrain one physical sheet, while more general image degeneracies can survive. Tracer anisotropy and line-of-sight projection add unknowns. [The optics register](PRIOR-OPTICS.md) separates these experiments. A spherical static model has no net radial momentum flux. In a moving source, even a local null contraction mixes density, directed flux and projected stress. One sky direction cannot recover those components or a history of metric fluctuations. No unrestricted four-dimensional inversion is claimed.

## Verdicts

| Hypothesis | Classification and limitation |
| --- | --- |
| H1. Admissible alternatives imitate halos | **Established for restricted records, open for a realistic replacement.** The circular particle pair agrees outside a shell. The stronger common-lapse pair passes equilibrium and energy checks. D170 adds a common kinetic law and a restricted linear radial bound. No demonstration with one stable matter theory and survey likelihoods. |
| H2. More measurements resolve ambiguity | **Established under stated assumptions.** The point count is exact. The Gaussian test is pair-specific. Arbitrary noisy shear inversion remains open. |
| H3. Averaging creates cold matter | **Known in scalar equations, disproved for a specified weak-limit correction, otherwise open.** In the Buchert closure $W=3Q<0$ the extra scalar density scales as dust. This supplies no perturbations, lensing or realisation. The Green–Wald correction has zero trace under its assumptions. |
| H4. Inferred mass depends on scale | **Established for the ambiguity bound. Numerically supported for the discrete speed test.** Enlarging the allowed input set can only lower the minimum residual. This does not measure how an actual inferred halo changes with telescope resolution. |
| H5. Limited resolution generates the acceleration relation | **Disproved for a scale-covariant observer on homologous families.** A population scale or a dimensional physical law could evade this. No successful universal fit was derived. |
| H6. Joint data rule out unresolved stress or geometry | **Conditional obstruction, universal version false for finite fields.** The ideal full profiles fix total stress. A change only to late catalogue processing leaves early acoustic and growth data unexplained. No theorem excludes all alternatives. |
| H7. Information sets an acceleration scale | **Still open.** The [scaling and transfer tests](SCALE.md) reject a universal recovery factor. No numerical scale follows from bit counts, a horizon defect or web variance. |
| H8. Perfect restricted observations still miss a difference | **Established under stated assumptions.** The exact pair survives unlimited processing of the common records. A different measurement can distinguish it. |

## What the wider evidence adds

[Published data checks](OBS-CHECK.md) reproduce central values from KiDS stacks, MACS 1206 and Planck. They use different samples, not a joint likelihood. The conditional Planck cold density is about 5.36 times the baryon density. Under ordinary early physics, converting it all to baryons spoils light-element abundances. [The cosmology review](PRIOR-COSMOS.md) gives the assumptions and quantitative tests for acoustic peaks, BAO, growth, dark pressure and sound speed, cluster dynamics and merging clusters. The comparison has no candidate that independently predicts these records. Fitting a separate unseen profile to each galaxy would evade the question.

## Checks, status and next tests

[Search register](SEARCH.md) · [Failures](DEAD-ENDS.md) · [D164](../../DIRECTIONS.md#d164) · [Frozen test P19](../../PREDICTIONS.md#p19). From this directory run the commands below with Python 3, NumPy and SciPy. [SPARC instructions](SPARC.md) give the download commands and checksums via the script.

```bash
python check_limits.py
python optics_check.py
python obs_check.py
python sparc.py "$folder"
```

The lead and a question-only solver separately obtained the optical formula and annulus comparison. The exterior argument was checked by subtraction and by a weighted lapse. Separate readers challenged the stress bounds, optical realisation, point count, interpolation, statistics, observational conversions and cross-domain analogy. A further reader checked the tighter interpolation estimate, thin-layer limit, tension example and the ten-times-cap arithmetic. These checks do not include a human specialist, a proof assistant or a full reanalysis of cosmological or lensing data.

**Readiness.** Exploratory results R386–391. N211 and N212 are possible specialist notes. Known antecedents are close. No priority claim, paper, release or external submission. The paper-only readiness list has no entry for this exploration.

* [D170](../../DIRECTIONS.md#d170). [Answered for supported linear radial perturbations of finite kinetic norm](kinetic/README.md). [D180](quadrupole/README.md) adds a coupled quadrupole bound, including changing orbital planes. The [sharp mass coefficient](kinetic/BOUNDS.md) and [high-degree evolution](quadrupole/LIMIT.md) remain open.
* [D171](../../DIRECTIONS.md#d171). On independent resolved hydrogen cubes, freeze the beam changes, pipeline and nuisance ranges. Compare the same held-out systems with and without injected halos. Refit inclination and streaming motion. A reproducible large bias surviving those controls would change the empirical conclusion.
