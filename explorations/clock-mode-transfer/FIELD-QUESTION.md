# Could the field change what a clock counts?

29 December 2026 · Follow-up to [Andrew’s thought experiment](ORIGINS.md) and [G43](../bound-energy/README.md) · [Research journey](../../RESEARCH-JOURNEY.md)

## How Andrew’s question changed

**Andrew Lee Ward’s reasoning, paraphrased.** On a drive, Andrew imagined a particle as a plucked guitar string. The pluck has a finite energy budget. If some of the motion passes to another field, what happens to the rhythm of the interactions we use to tell time?

One branch of that question concerned whether ordinary matter could supply an invisible halo. The energy budget fell short in the histories tested. Andrew wanted to set the halo aside. If a vibration could still pass into a gravitational degree of freedom, might that support his original idea about clocks?

OpenAI Codex raised an objection. A string can become almost inaudible while its pitch barely changes. Andrew’s reply shifted attention from the string to its surroundings. Perhaps the oscillating field affects how quantum systems evolve, including clocks that never supplied the field with energy. If the effect were common to different kinds of matter, could a large collection of those systems exhibit the behaviour we describe as relativistic? He wanted a record of the question and how to test it whichever way the answer goes.

The distinction matters. One can ask whether a clock in an existing spacetime responds to an extra field. One can also ask whether the responses of matter **and light** explain why observers infer a common spacetime geometry in the first place. The second claim requires much more evidence.

## What the calculations actually establish

**Assessment by OpenAI Codex.** The checks and experimental proposal below are follow-up analysis. They have no independent specialist validation.

- [F17](clock.pdf) and [F19](../common-modes/tuning.pdf) ask how a shifted line and its measured strength change when the apparatus is retuned. Their conclusions depend on which controls and readouts are calibrated.
- [G43 §7](../bound-energy/persistent.pdf) starts with an elastic sphere, Einstein gravity and an additional coupled scalar. Under exact tuning, negligible loss and enough time, almost all the energy of one collective vibration can enter a bound scalar mode and later return. The exchange time diverges as the coupling vanishes. The model assumes the extra interaction. The vibration is acoustic. No microscopic baryon clock or gravitational wave of ordinary general relativity was detected.
- In the [common field model](../common-modes/FIELD.md), the same scalar contributes to relative clock rates. The model assumes a universal matter metric. Even a static source with no ongoing transfer can produce a shift. Showing both effects in one model leaves open whether the exchange causes the observed gravitational redshift.

## Two quick ways the idea could fail

**Sign.** Hold the metric lapse, the mean scalar and the clock’s local energy gap fixed. For a stationary ideal clock with conformal factor $e^\sigma$, prescribe $\sigma(t)=\sigma_0+A\cos(\omega t)$, with dimensionless $A$. Count phase over whole cycles in the chosen coordinate time. Relative to the unmodulated rate, the mean is

$$
\frac{1}{2\pi}\int_0^{2\pi}e^{A\cos u}\,du
= I_0(A)=1+\frac{A^2}{4}+O(A^4).
$$

The linear term averages away and the quadratic term is positive. Under these restrictions the clock accumulates **more** phase. This simple mechanism fails to give the proposed slowdown. A remote comparison also needs the second clock, signal path, support motion and any changes of the mean field and metric at the same order. A time-dependent field does not generally admit the static frequency-transfer formula.

**Mass and distance.** Suppose a coherent exterior amplitude is $A=kM/r$ with fixed $k$ in units of length per mass. A leading local shift proportional to $A^2$ scales as $M^2/r^2$. Double the source mass and it quadruples. The leading weak-field redshift doubles. Independent random phases can restore linearity in the number of identical emitters while leaving the inverse-square dependence in this far-field example. This argument tests a particular amplitude law and response. A separately generated mean field, a different radial profile or nonlocal dynamics needs its own calculation.

## A comparison that could separate the explanations

Consider two preparations of the same spherical source. Put equal amounts of internal energy into a coherent breathing mode and an incoherent reservoir in separate runs. Match the total gravitating mass including stresses and binding energy. Compare two supported exterior clocks at fixed areal radii $a<b$ by exchanging light. Repeat with a different atomic transition.

For an isolated spherical body with a vacuum exterior in general relativity, Birkhoff’s theorem fixes the exterior geometry for a given mass. The expected outer-to-inner rate ratio minus one is, to leading order, $GM(1/a-1/b)/c^2$ in both runs. Extra fields carrying stress outside the body would change the vacuum assumption. In a real experiment, quantify radiation, heat, support motion, departures from spherical symmetry and changes in signal travel time.

Compare the difference between runs after subtracting the conventional prediction. Measure a persistent phase slope separately from periodic timing changes, noise and loss of contrast. A difference confined to one transition would count against a universal clock law. A null result constrains models predicting a resolvable dependence on preparation. It leaves mechanisms insensitive to coherence open. No sensitivity forecast or observation is claimed here.

Even a shared clock shift would leave free fall, light bending and signal delay to be derived from the same dynamics. A purely conformal change preserves the light cones. A full explanation must account for the observed deflection of light as well as clocks around quiet sources.

## Where to look before claiming novelty

This is a reading list for the next investigation. Each paper addresses part of the question. It does not establish priority for the proposed combination.

| Primary source | What to compare |
| --- | --- |
| [Singh & Friedrich, 2304.01263, pp. 15–16](https://arxiv.org/pdf/2304.01263) | A global quantum clock interaction yields leading gravitational time dilation and a Newtonian limit. Check which coupling and spatial dependence are inputs before comparing with a field generated by the body. |
| [Girelli, Liberati & Sindoni, 0806.4239](https://arxiv.org/abs/0806.4239) | Perturbations can acquire Lorentzian dynamics and a form of Nordström scalar gravity. An emergent geometry can still have the wrong gravitational phenomenology. |
| [Gómez-Bañón, Pnigouras & Pons, 2510.16245](https://arxiv.org/abs/2510.16245) | Coupled fluid and axion oscillations in neutron stars provide a concrete comparison for resonant mixing and damping, with a different material model and field. |
| [Stadnik & Flambaum, 1503.08540](https://arxiv.org/abs/1503.08540) and [Hees et al., 1807.04512, §§III–V](https://arxiv.org/pdf/1807.04512) | Quadratic response can leave a slow component. Track the distinction between an ambient wave and a sourced field, and between varying constants and universal clock rates. |
| [Khmelnitsky & Rubakov, 1309.5888, pp. 3–4](https://arxiv.org/pdf/1309.5888) and [Smarra et al., 2405.01633](https://arxiv.org/abs/2405.01633) | Compare gravitational timing signals from oscillating pressure with pulsar rotation affected by conformal coupling. A periodic signal alone does not imply a sustained rate change. |
| [Bothwell et al., Nature 602, 420–424 (2022)](https://doi.org/10.1038/s41586-021-04349-7) | A millimetre-scale measurement of gravitational redshift gives a benchmark for the conventional effect. Sensitivity to the two-preparation difference requires a separate estimate. |

**Open question.** Can one set of microscopic laws predict the source motion, field, clock comparison, free fall and propagation of light without inserting the desired gravitational clock law? If it cannot, identify the first failed step and the assumptions responsible. That would still answer part of Andrew’s question.

**30 December follow-up.** [D273](../relational-response/) tests a stationary source in a model with separate spin and exchange clocks. The leading signal and falling packet agree with the spin clock. The exchange clock fails, as does the rotation test. The common origin remains open.
