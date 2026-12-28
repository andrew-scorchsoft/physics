# Can falling into a black hole look like cosmic expansion?

**[What can an observer learn from a finite record?](records/README.md)** · Why one horizon length can miss a signal, what two lengths recover and what it costs to sample them.

**[Could gravity come from information?](laws/README.md)** · What local horizon tests can establish, with new bounds for finite pulses and missing labels.

**[Short pulses and the cost of measuring trapping](tests/README.md)** · Gravity 34 and Gravity 31 supplement

**[Plain-language guide](observers/START-HERE.md)** · [Final absorption, falling particles and causal order](observers/README.md) · [Fixed-energy and fixed-matter results](follow-up/README.md)

**D60, D63, D64, D70, D74–D76 and D79 · 27 December 2026 · Classical gravity and an ideal quantum probe**

Suppose two people falling through a black hole exchange light signals. Could their clocks, the redshift and even how large they appear to each other tell exactly the same story as two people moving apart in an expanding universe?

**Yes, with one important restriction.** In a model built for this question we can reproduce any chosen finite experiment along a single radial line in a universe expanding at a constant fractional rate. Both observers can already be inside the hole. In that first construction a third clock placed just to one side reveals the difference. In the expanding universe the sideways separation grows too. In our black hole it shrinks.

[Read the construction](radial.md) · [Check the converse](rigidity.md) · [Follow the fading clock](redshift.md)

[Andrew’s original thought experiments and the six follow-up questions](ORIGINS.md)

**[Read the papers](manuscripts/README.md)** · [Independent AI review](independent-review/README.md) · [What the review changed](independent-review/REPAIRS.md) · [Original publication plan](PAPER-PLAN.md)

> [!IMPORTANT]
> The model requires a specially chosen distribution of matter with radial tension. It describes neither an ordinary Schwarzschild hole nor an evaporating one. The work includes explicit matter models, linear estimates and a nonlinear interior collision. Formation by collapse and nonlinear stability remain open. No specialist has checked this work.

## Which observations can distinguish the two stories?

There are two ways to get the same readings. We can describe expansion in different units, with shorter atomic rulers and shorter clock periods in a static description. If every physical law transforms consistently, **all dimensionless measurements agree**. Alternatively, two physically different geometries can fool a particular set of instruments. In that case we can ask which extra measurement breaks the tie.

| Experiment | What can agree | A test that can separate the cases |
| --- | --- | --- |
| [A trapped laboratory and an expanding universe](equivalence.md) | Radial clocks, light focusing in both directions, the reduced spherical wave equation and all tides measured by radial observers | Give the observer a sideways velocity. In the examples with different angular curvature, the observer measures a different transverse tide. |
| [Two scalar pulses with their own gravity](collision.md) | Change the sign of one pulse. The limiting spherical mass increase and sideways focusing stay the same. | Measure [radial relative velocity](tides.md). One choice stretches the laboratory and the other squeezes it. |
| [A quantum detector in those two pulse histories](quantum.md) | Every joint probability for the three bare oscillator energies agrees in the impulse limit. | Measure a mixture of radial position and momentum across repeated preparations. At one setting the variance is 0.5 or 2.5 in the same dimensionless units. |

The stronger radial experiment puts a sharp condition on the **final width** of a laboratory with fixed comoving ends. It must be less than $2c/H$ for exponential expansion at rate $H$. That is the width of the region one observer can ever hear from in such a universe. We can extend the duration by starting with a smaller laboratory. Neither this width nor the factor of three below limits how fast the Universe can expand. [Expansion and binding](expansion.md) compares galaxies, atoms and black-hole horizons.

A second horizon can change the causal role of the radius again in some exact solutions. This leaves one local time direction throughout. A regular horizon can also mark the beginning of a cosmological clock. The [reversal test](reversal.md) asks for something more demanding. If the spheres encountered by one ray repeatedly shrink and grow, how much defocusing did that require?

## The original radial experiment

Set the expansion rate to one in the chosen time units. The receiver and emitter have fixed radial labels 1.2 and 1.8. The emitter sends light at time zero. In both geometries it arrives at about 0.9163. The receiver measures 40% of the emitted frequency and an angular diameter distance of 0.6. The [numerical check](radial_check.py) obtains these by intersecting worldlines in a separate coordinate system.

Follow the same clocks from time zero to two. Their separation along the chosen line increases by a factor of 7.39. In one example the deeper clock's sphere meanwhile falls from a radius of 0.444 to 0.084. Both measurements are meaningful. Radial distance between neighbours and the radius inferred from the area of a surrounding sphere are different quantities.

Now ask about eternity. In this example every falling clock has a finite lifetime. For longer and longer records we must choose different black-hole solutions. The same matter law can supply them. Even in ordinary Schwarzschild geometry a receiver outside can spend forever watching light emitted over a finite stretch of the falling clock's life.

## What would happen if we dropped more matter in?

In the [magnetic example](matter.md) a black-hole horizon and a cosmological horizon surround a narrow region where observers can hover. Send in a spherical pulse. The black-hole horizon of the final static solution moves outwards and the cosmological one moves inwards until they coincide. Someone already falling inside has a different experience.

* Two falling observers side by side see their separation contract faster as the pulse crosses. Two aligned along the radius feel no instantaneous jump in their radial stretching rate in the thin-pulse limit. Their stretching acceleration changes.
* The longer the original imitation, the easier it is to erase the static region. A tenfold gain in the maximum separation factor costs about a hundredfold reduction in the mass margin, measured in the specified mass parameter.
* Yet even at that threshold the loss of time for the interior clock can be small. Start twice as far from the midpoint in areal radius as the original black-hole horizon is. In the long-experiment limit the most time the specified clock loses is $\log(25/24)/H$, about **0.041 expansion times**. [The pulse calculation](infall.md) includes a smooth example where even the peak dust tide tends to zero.

The distinction matters. A large change in which static observers are possible can accompany a small change in a freely falling clock. We are comparing classical solutions with specified sources. No microscopic pressure from information storage is assumed.

## Which matter can do this?

| Matter choice | What passes | Where it fails or remains open |
| --- | --- | --- |
| [One real scalar and a Maxwell field](scalar.md), the class in [PR 48](https://github.com/andrew-scorchsoft/physics/pull/48) | A curvature inequality tests even fields that do not share the metric's symmetries. | The exact quadratic clock geometry is impossible on any open strip. The planar AdS result in that PR remains a different problem. |
| [Nonlinear magnetic field](matter.md) | With $\Lambda/H^2>1$, one can choose a single causal law admitting arbitrarily long finite radial experiments. [Two radiative sectors](perturbations.md) pass a static mode test and an interior decay test for one such law. | At zero vacuum energy, expansion by a factor of three is the sharp supremum for the chosen clocks in the original quadratic geometry. The positive-vacuum example has different asymptotics. The mode tests use [a separate dipole derivation](dipole.md). |
| [Angular fields and one more scalar](hedgehog.md) | One fixed action works for arbitrarily long radial experiments with a flat asymptotic end and one simple horizon. Its radial patch uses a different integration constant. | [Two incoming pulses](incoming.md) can produce an arbitrarily large invariant gradient across the family in linear theory. Incoming energy stays bounded but the delay grows. The action degenerates in the limit of zero angular gradient. |

For the last example, part of the early pulse scatters into the opposite direction. A late pulse meets it where a radial length scale is very small. A single observer's motion cannot explain away the large scalar contraction. The estimate compares different holes. It does not show an instability growing forever in any one hole. The [nonlinear experiment](collision.md) starts with both pulses already inside. It gives a range in which the peak curvature becomes arbitrarily large across the family while the mass change and accumulated relative speed both tend to zero. Increasing the amplitude reaches a second regime with a finite kick. Even a [small change to the intervening mass](timing.md) can stop the original signals meeting. The [one-exterior estimate](manuscripts/delay/early-pulse-and-delay.pdf) now rules out the original long delay for sufficiently strong early reflection in this model. A retimed meeting remains open.

## What changes when information enters?

In Einstein gravity the equilibrium entropy in bits is $A/(4\ell_P^2\ln 2)$. This is a thermodynamic count of states compatible with macroscopic conditions. A quantum system in one pure state can still have an enormous number of possible states. There is no instruction here to fill up cells on a material surface before gravity can respond.

For a nonrotating uncharged hole, $A=16\pi G^2 M^2/c^4$. Add 1% to its settled mass and the new area is larger by 2.01%. The same change in mass from two different objects need not leave two distinguishable settled areas. A dynamical record can contain much more information than one number. Even that record has limits.

| What is measured | What the calculation establishes | What it cannot decide |
| --- | --- | --- |
| [An event horizon's full sequence of round cuts over a finite interval](events.md) | Even with affine labels and matter stress along the surface, an expanding cosmology and a growing black hole can agree below a sharp size limit. [The peak rate needed to complete the match](events_optimum.md) can be calculated. | Which way the other light rays are travelling. Their expansion has opposite signs. |
| [Nested marginal spheres on a spatial slice](nesting.md) | A fixed vacuum exterior can coexist with infinitely many strictly stable spheres at an exceptional instant. The sum of areas weighted by dimensionless stability is at most half the outer area for non-increasing density. | Separate black holes, separately countable entropies or a quantum map of the interior. |
| [How unevenly a round surface starts growing](angular.md) | A positive effective source influences the whole solution. In this model the smallest local fractional rate is at least 41.18% of the mean. | The direction of infall unless one also knows how the neighbouring surfaces were selected. |
| [A fading clock](redshift.md) | Ordinary Schwarzschild infall and cosmic expansion can agree to leading order. The next shape of the frequency curve separates those restricted models. | Evaporation or destruction of information. The constructed example defeats general identification. |

A **global event horizon** is a causal boundary defined using the future. An outgoing **marginal surface** is a sphere on which an outward light front has zero instantaneous expansion. The latter can fold through a time slice more than once. They answer different questions.

## Density, computation and evaporation

* For a spherical isolated mass the nominal mean density inside its Schwarzschild radius goes as $1/M^2$. It uses Euclidean volume as a comparison. There is no unique interior volume in relativity. For a flat expanding universe including the total density, $2Gm/(Rc^2)=H^2R^2/c^2$. The equality at $R=c/H$ follows from the Friedmann equation. Farther out both radial future light fronts grow in areal radius. Inside a future trapped sphere both shrink. The Hubble radius, the particle horizon delimiting what we have seen and the future event horizon delimiting what we can ever receive need not agree.
* There is a serious precedent for deriving gravity from horizon thermodynamics. [Jacobson](https://arxiv.org/abs/gr-qc/9504004) recovered Einstein's equation by imposing an entropy and heat relation on local causal horizons. An area law alone does not supply a universal computational rate or a rule that slows clocks when more information enters. A [covariant entropy bound](https://arxiv.org/abs/hep-th/9905177) concerns particular light sheets. A quantum holographic boundary need not sit on the horizon. [Outer entropy](https://arxiv.org/abs/1806.01281) gives a precise but restricted interpretation in terms of holding an exterior fixed.
* For quantum radiation, a large hole can lose mass while an observer in exact de Sitter space can register a temperature with constant horizon area. Losing causal access, missing an ever dimmer source and erasing a distinction in the global quantum state are three separate claims. See the [evaporation and time discussion](redshift.md). This project studies the first two. It supplies no microscopic theory of the third.

## Reproduction and review

From the repository root, with Python 3, NumPy, SciPy 1.12 or later, mpmath and SymPy installed, run

```bash
export OPENBLAS_NUM_THREADS=1
for check in explorations/horizon-information/*_check.py explorations/horizon-information/manuscripts/*/*_check.py
do
    (cd "$(dirname "$check")" && python "$(basename "$check")") || exit 1
done
```

[Prior work](PRIOR.md) · [Failed interpretations](DEAD-ENDS.md) · [What was checked](LOG.md) · [D60 in the register](../../DIRECTIONS.md#d60) · [D63 in the register](../../DIRECTIONS.md#d63)

## What remains open

* [D81](../../DIRECTIONS.md#d81) asks whether the sharp [absorption constants](manuscripts/pulses/black-hole-pulse-absorption.pdf) persist at fixed positive energy.
* [D82](../../DIRECTIONS.md#d82) asks whether one exterior can supply both [calibrated wave probes](manuscripts/signals/measuring-trapping.pdf). The [noisy clock estimate](precision.md) controls accumulated focusing in a static model. Recovering the entire radial metric from uncertain clocks remains open.
* [D83](../../DIRECTIONS.md#d83) asks if a retimed pulse can still produce a large gradient after the early signal changes the mass.
* Can a detector with spatial extent and finite bandwidth retain the [phase distinction](quantum.md)? In the magnetic model, can we control tidal forces reconstructed from the radiative variables?
