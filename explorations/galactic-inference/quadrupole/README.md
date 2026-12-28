# Can a change of shape expose the hidden mass?

D180 · 28 December 2026 · Mathematical research notes · Independent AI derivations and adversarial checks. No human specialist review.

**The two clouds pass a stronger stability test.** [Previously](../kinetic/README.md) we let each spherical cloud expand and contract. A possible objection was that a slight distortion might grow into a bar. Such a distortion can change the particles' angular momenta, which the earlier stability argument needed to stay fixed.

For sufficiently weak members of that same family we find a time-independent bound on **all linear quadrupole disturbances in the stated energy space**. This includes the particles, their self-gravity and the two freely propagating gravitational degrees of freedom. The two solutions still have exactly the same clock rates and circular speeds everywhere and the same deflections over a continuous range of light rays. Their enclosed masses differ at every positive radius inside that optical aperture for a one-signed bump. The result concerns the unperturbed observations. A driven response need not be identical.

Specify **any finite** highest angular degree $m$ before building the clouds. We can make one pair pass the linear tests in every degree from two to $m$ together, as well as the earlier separate radial test. We put the changed population on sufficiently deep orbits. Rescaling sets the desired aperture, potentially requiring a much larger star. The allowed amplitude can shrink. This reasoning cannot send $m$ to infinity for a single fixed pair.

## How the test works

1. [Orbits](ORBITS.md). An almost radial particle returns almost along its previous line. Repeated weak torques could then accumulate. The angular advance exceeds a half-turn by an amount comparable to angular momentum. The population's response to torque carries the same small factor.
2. [Gravity](FIELD.md). Eliminating the constraints leaves a negative gravitational term. Translation would exactly exhaust the particle budget in the limiting dipole problem. A quadrupole costs an extra four units in the angular gradient, enough to leave a strictly positive margin. Keeping gravitational waves and the corrections at finite field strength preserves this margin for sufficiently weak stars.
3. [Checks](REVIEW.md). The energy bound controls a weighted square integral of the distribution change in occupied phase space, plus the field in a fixed gauge. It does not bound every point of the density or force perturbations to decay. [Two numerical orbit calculations](CONTROLS.md) test the cancellation on a smooth seed. Run `python orbits.py` here with NumPy and SciPy. The continuum argument does not rely on a grid.

## What this changes for an observer

* **Size.** For fixed $m$ take a small fixed core, a fixed one-signed smooth bump and a fixed sufficiently small nonzero scaled amplitude. The constants in [the proof](FIELD.md) then work for all sufficiently small $\kappa$ and smoothing. The [R406 lower construction and upper bound](../kinetic/BOUNDS.md) still apply at a fixed interior radius. The worst allowed difference in $M(r)/r$ has order $\kappa^2$ for a depth cap proportional to $\kappa$ in classes containing these stars with the common absolute lapse and pressure signs of R406. A specified record can have zero ambiguity. The coefficient can depend on $m$, aperture and position. This does not increase the upper bound of 4.3 parts per million of the pressure-free estimate for the illustrative 200 and 600 km/s circular and escape speeds.
* **Finite measurements.** For any $n$ extra deterministic adaptive scalar readings, each continuous in the coefficients at fixed setting, take the $2^n$ bumps of [R407](../kinetic/BOUNDS.md) inside the chosen band of unobserved rays. All derivative estimates in the inverse and the torque bound are uniform on the unit coefficient sphere by finite summation. Shrinking its common scale preserves the same energy margin. Thus the antipodal argument there still gives equal transcripts with distinct mass profiles somewhere inside. A targeted local measurement can still identify one specified mass. This argument gives no uniform positive lower separation as $n$ or $m$ increases.
* **Even a complete static metric can miss the population.** In [R408](../kinetic/RANGE.md) choose the three cancelling components inside the same core. The scaled derivative in squared angular momentum is a linear polynomial with small coefficients on a bounded accessible interval. Thus the same estimate applies to two profiles differing in a fourth moment at identical stress and geometry. This last example has **equal** mass profiles. It motivates velocity observations when the population itself is the target.

In D170 language this extends H3 within linear theory, and H5 and H10 still cannot force uniqueness from those stability requirements. H1–2, H4 and H6–9 retain their [earlier qualifications](../kinetic/README.md). There is no new empirical prediction without a way to select an equilibrium, excite it and read the response. No galaxy data were used.

## Where the energy test breaks

For a **fixed** changed star we found an obstruction at fine scales. [In each sufficiently high angular degree](LIMIT.md), the energy of rearranging the particles can have either sign, even after imposing the gravitational constraints. In each parity its ratio to the squared particle norm has no upper or lower bound. The generators can concentrate arbitrarily closely to a zero of the directional distribution derivative, where the orbital frequency itself is nonzero. This is the energy of a perturbation, not the rest energy of the particles. No negative matter was introduced.

An indefinite energy can describe two independent oscillations that both stay bounded. It can also allow growth if they couple. We have not found a growing mode. The construction rules out using this particular energy to certify full stability.

## Assessment and open questions

The [literature checks](SEARCH.md) trace all four parts of the argument. The result looks worth a focused stellar dynamics paper, subject to a specialist check of the gauge reduction, the energy domain and older literature. No submission or release. The work assumes Einstein gravity and establishes no unification result.

1. [D187](../../../DIRECTIONS.md#d187) asks the following question. For a single fixed anisotropic sphere, do the opposite signs at high angular degrees couple through any nonzero metric moment strongly enough to produce unbounded linear evolution? Test the self-consistent response near the resonance in [the high-degree calculation](LIMIT.md). An indefinite form alone cannot decide.
2. [D179](../../../DIRECTIONS.md#d179) still asks how large the effect can be with a fixed aperture and certified margins. The present result supplies no explicit lower coefficient at specified stellar parameters.
3. [D190](../../../DIRECTIONS.md#d190) asks whether a displacement inside the cloud can grow after removing translation and uniform motion of the whole cloud.
4. [Q0002](../../open-problems/areas/mathematical-physics.md#q0002) asks a different nonlinear question even for spherical perturbations.
