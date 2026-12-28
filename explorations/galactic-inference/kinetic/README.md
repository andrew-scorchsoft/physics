# Can two clouds of collisionless particles hide different masses?

**D170 · 28 December 2026 · Research notes. AI derivations and independent AI checks. No human specialist review.**

**Yes, in a precise sense of stability.** Put two spherical clouds of the same species of massive particles in otherwise empty space. The particles travel freely under gravity. At every radius a stationary clock runs at the same rate in both models, and a circular orbit has the same speed. Send light through the clouds from far away. The total bending is identical for **every** impact parameter up to the chosen limit. Yet for one family the mass inside each positive radius in the observed optical interior is smaller in the second cloud. The total masses agree.

The missing information is how the particles divide their motion between the radial and sideways directions. Radial pressure contributes to the gravity felt by a circular orbit. A small change in this pressure allows a change in enclosed mass at fixed speed. The outer parts of the rays then compensate exactly for the inner change. A single calibrated measurement of how a slightly eccentric orbit oscillates can reveal the local mass.

**The effect is too small to explain a large galaxy discrepancy in the weak fields tested here.** At 200 km/s circular speed, if the escape speed at the same radius is 600 km/s, the mass difference is at most **4.284 parts per million** of the mass inferred by neglecting radial pressure. The illustration at 10 kpc allows about 398,400 solar masses out of 93 billion. Both clouds contain real gravitating matter. The result uses a static sphere with an absolute lapse measurement. We did not infer an escape speed from a catalogue, fit a galaxy, or predict a universal dark fraction.

## What changed since D164

| Question | Result | Evidence |
| --- | --- | --- |
| Can both stress tensors actually come from particles? | R404. Yes, after replacing the old seed. Use a smooth energy cutoff, then change only particles well below it. The moment inversion works for the nonlinear geometry. | [Derivation](PAIR.md) · [Independent construction](INDEPENDENT.md) · [Challenge](PAIR-REVIEW.md) |
| Do the clouds stay stable? | R405. The coupled linearised radial evolution stays bounded for all times in the stated kinetic norm. The energy gap on the zero first-order mass subspace is at least 1/32 for sufficiently small parameters. | [Estimate and proof](STABILITY.md) · [Controls](ENERGY-REVIEW.md) |
| How large is the ambiguity? | R406. An absolute clock rate and circular speed bound the pressure contribution without a total-mass cap. In a weak-field family the worst gap in compactness has quadratic order in the potential depth. | [Local bound](INDEPENDENT.md) · [Upper and lower orders, four speeds](BOUNDS.md) |
| Can more observations always reconstruct the interior? | R407. Any finite adaptive list of continuous scalar readings can miss a pair. A bound on tail sign changes restores a sharp count for local probes. | [Measurement design and delays](BOUNDS.md) |
| Do isotropic pressures force an energy-only distribution? | R408 and C26. No. Three angular components can change a fourth moment while leaving the entire metric fixed. | [Range tests](RANGE.md) · [Check of the preprint](PAIR-REVIEW.md) |
| Does extra regularity help? | R409. Interior analyticity with identical exterior restores exact uniqueness. Arbitrarily small observation errors can still hide a fixed positive gap without uniform analytic control. | [Approximation and edge estimates](RANGE.md) |
| Can we resolve a specific example numerically? | R410. Two sampled inversions, independent velocity and ray tests and constrained energy estimates. The larger example has fractional gap about $8.32\times10^{-11}$ at the test radius. | [Particle and ray checks](TESTS.md) · [Seed](SPECTRUM.md) · [Perturbed examples](PERTURBED.md) |

The energy estimate allows **spherical perturbations on occupied phase space with finite weighted norm**. Some smooth changes at the energy edge have infinite norm. The result controls the first-order dynamics of the particles and their gravity together. A nonlinear instability, a growing mode outside the [tested angular band](../quadrupole/README.md), or failure to form such clouds could change the physical assessment. The proof specifies an existence neighbourhood. Its size has not been certified at the numerical parameters.

## Hypotheses

| Hypothesis | Verdict within the specified experiment |
| --- | --- |
| H1 · Same full lapse | **PROVED** for smooth anisotropic equilibria. Isotropy of the pressure tensor in both would force equal mass profiles. |
| H2 · Also same absolute inner bending | **PROVED** on a single transparent turning branch, with room for a missing band inside the matter. Full coverage instead determines mass. |
| H3 · Two stable equilibria | **PROVED** for the linear radial test above and [D180’s selected shape tests](../quadrupole/README.md). **OPEN** for unrestricted stability. |
| H4 · Kinetic positivity tightens bounds | **CONDITIONAL.** A slow population gives a strong integrated trace bound even at one radius. The sharper clock bound here uses only pressure signs. Positivity cannot improve the weak-field exponent across our class. |
| H5 · Extra ceiling from stability | **OPEN** for an optimal coefficient or threshold. A positive radial margin alone cannot remove the quadratic ambiguity. |
| H6 · Exact impossible, approximate survives | **FALSE** for ordinary smoothness. **PROVED** with the stated interior analyticity and matching exterior, without a uniform analytic norm. |
| H7 · Universal scaling | **PROVED** in order for the worst compactness gap with a weak depth cap in the scaled experiment. **OPEN** for a sharp joint aperture and stability law. |
| H8 · Significant fraction of missing mass | **EXCLUDED** at the stated weak depths for an order-unity discrepancy. **OPEN** for other classes or a very deep exterior potential relative to the circular speed. No survey detectability result. |
| H9 · Additional observables | **PROVED** for point recovery and sign-limited tails. A calibrated absolute flight time saves one point measurement under the compact-tail condition. A finite number of continuous scalar observables cannot identify every full profile. |
| H10 · A general recovery mechanism | **FALSE** for the combination of smooth massive dynamics and the linear radial margin. More restrictive laws can restore uniqueness. No universal mechanism established. |

## Reproduction and checking

From the repository root run these with Python, NumPy and SciPy. No external catalogue is needed.

```bash
cd explorations/galactic-inference
python check_limits.py
python optics_check.py
python obs_check.py
cd kinetic
python checks.py
python forward.py
python spectrum.py
python perturbed.py
```

The parent replay recovered the tenfold-cap fraction 0.00002225316, the optical normalisation error below $1.24\times10^{-11}$ at order 128 and a negative pressure at tenfold amplitude. We reran the catalogue script's synthetic controls, without repeating the P19 data fit or D171. [Search register](SEARCH.md) · [Failures](DEAD-ENDS.md).

A question-only calculation obtained a second pressure inverse and the depth bound. Independent readers checked the actual density moment, energy signs, limiting projection, amplitude scaling, pressure ceiling, sign counts, moment counterexample, analytic taper and numerical constants. A further reader independently reduced the absolute-delay refinement to a zero at the origin under $t=1/(x+c)$ and reran the perturbed energy check. The negative derivative on an unfiltered grid is retained. These checks do not constitute peer review.

## What travels to other observer problems?

The [observer programme](../../joining-up/OBSERVER-GOAL.md) asks for a quantitative transfer test. A bound on stability does not by itself bound the number of recoverable parameters. With the same lower energy margin and any $n$ extra adaptive continuous scalars we can still choose $2^n$ independent optical changes and find equal transcripts. [The proof](BOUNDS.md) gives the residual error in terms of a smallest singular value. No dimension-independent positive error follows. This is stronger than a comparison of terminology.

* [G10](../../horizon-information/records/G10.md) assumes a perfect fluid and particular phase conversion. We replayed the certificate with the documented checker, including 419 successful main cells and the three expected failures in 42, 899 and 441 cells. The two archived tilings were checked for coverage only. A perfect-fluid sound-speed bound cannot be applied to these angular momentum distributions.
* [The horizon replay](../../horizon-information/records/README.md) again gave zero to numerical precision at one length and 0.5 at double length. Any fixed aperture enlargement can still miss a kinetic difference if the star extends far enough. [G39 and G40](../../finite-ads/README.md) distinguish a specific two-length recovery from a radial trial-geometry test. Neither supplies a particle stability law.
* In [the delayed-index experiment](../../observer-budgets/README.md) a reread can restore access. Here even perfect storage and arbitrary repeated computation have zero advantage for the shared records. The [gravity-from-information examples](../../gravity-from-information/README.md) also require a physical response map. We assumed Einstein gravity throughout. We did not derive its dynamics or any dark component from information.

## Readiness and open work

**Worth a focused specialist paper** combining the kinetic construction, radial estimate, local ceiling and matching weak-field powers with N212. The methods have close predecessors. In particular the 1996 contour inversion was accessible only as an abstract and the closest 2026 stability comparison is a recent preprint. Check both again before a manuscript and referee that text separately. This is an exploration, so the paper-only readiness table has no new paper. No claim of priority, breakthrough, submission or external release.

1. [D179](../../../DIRECTIONS.md#d179) asks for certified lower and upper coefficients at a fixed aperture, with the same phase-space and energy margins.
2. [D180](../../../DIRECTIONS.md#d180) now [bounds the linear quadrupole evolution](../quadrupole/README.md), including disturbances that change orbital planes. [D187](../../../DIRECTIONS.md#d187) asks whether opposite energy signs at higher degrees lead to actual growth.
3. [Q0002](../../open-problems/areas/mathematical-physics.md#q0002) remains open. Can a nonlinear estimate control changes of support through the flat cutoff and keep a perturbed cloud close for all time?
