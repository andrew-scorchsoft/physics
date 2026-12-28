# Could gravity come from information?

28 December 2026 · [The question that started this](../ORIGINS.md) · [Earlier results](../tests/README.md) · [Search and assumptions](prior.md)

**We can test particular explanations. We have no demonstration that information generates gravity in our universe.**

Imagine recording which events can send a signal to which others. The resulting pattern tells you something about spacetime. Add enough other measurements and you can infer whether a ball of light expands or contracts. That is the direction studied in Gravity 31. Running the explanation backwards requires a rule telling us why changing a physical state should change the paths of light.

## What already works

[Jacobson's 1995 argument](https://arxiv.org/abs/gr-qc/9504004) starts with a spacetime and assigns an entropy to a small patch of horizon in proportion to its area. It assumes heat, temperature and the change in that entropy balance for every local horizon in equilibrium. This leads to Einstein's equation with a free cosmological constant. The entropy assigned per unit area sets the strength of gravity. [Entanglement equilibrium](https://arxiv.org/abs/1505.04753) gives another conditional route, with a particularly clean result for conformal matter and first variations. [Other entropy terms can give different equations](https://arxiv.org/abs/1612.04374).

We would still need to explain the area response and why nature chooses that particular relation. The distinction matters even if a model reproduces the entropy of an undisturbed horizon perfectly.

## D138 · How far can a nearly correct law be trusted?

Imagine checking the proposed law in every light direction at every point. Each check passes within a tiny tolerance. We constructed a geometry where Einstein's equation still fails by a substantial amount somewhere, however one chooses the cosmological constant.

A light ray is insensitive to a particular part of the equation, called the trace. Exact conservation forces the missing part to be constant when all the directional tests are exact. With small errors, changes can accumulate across many length scales. In our example the region hiding the error becomes exponentially small as the tests improve. The geometry is a counterexample offered to a proposed test. It is not presented as a solution to the vacuum equation.

The good news is that a fixed resolution controls the error. In a regular coordinate patch, each halving of the averaging radius adds at most a constant times the local tolerance to the worst-case bound. Two derivations also give a sharp coefficient for stationary conserved sources in flat spacetime. Similar mathematical estimates occur in fluid pressure and the strength of hollow spheres.

[Full calculation](balance.md) · [Independent derivation](refemerge.md) · [Referee and earlier work](balancecheck.md)

[Follow-up on finite affine segments](../records/README.md) · How a second length and an explicit sampling budget change the inference.

## A simple discriminator

A natural candidate for the information that matters is how distinguishable a state is from a reference state. A random mixture of two distinguishable states can itself equal the reference. A fixed device measuring an average area change has to average the two responses when the choice is hidden. Distinguishability does not have to average that way.

[The mixture calculation](mixtures.md) uses a known identity to exclude one universal rule. It leaves open restricted states, extra entropy terms and nonlinear measurements on several copies. This is an algebraic check, not a physical experiment on a horizon.

## D135 and D136 · What the other tests taught us

* **[A finite pulse reverses absorption](d135.md).** Gravity 34 used a limit. Here one smooth pulse of duration 0.1 in initial-radius units guarantees that the black hole absorbs a smaller fraction with self-gravity. The fraction difference exceeds $4.4\times10^{-12}$. This lower bound is tiny. We also enclose the limiting coefficient between 0.00410 and 0.0058. [First check and polynomial proof](ref135.md) · [Separate verification](constantcheck.md).
* **[Causal records can tolerate missing labels](d136.md).** Some points tell us which side of a horizon they occupy. The other points still tell us which events can influence each other. In the spherical experiment with three bounded derivatives, to distinguish a small expansion from contraction at margin $m$ we previously had a sufficient labelled density proportional to $m^{-4}$. Keeping the whole order and combining two independent samples of labels reduces that sufficient power to $m^{-8/3}$. The required total density still has power four. The best label exponent lies between one and $8/3$. [Independent check](ref136.md).

## Handover and limits

The [Gravity 34](../tests/short-pulses.pdf) and [Gravity 31 supplement](../tests/sample-size.pdf) PDFs remain as reviewed. These are follow-up notes. Run the following in this directory with Python 3.

    python bound135.py
    python polynomial.py
    python pilots.py

The first two check arithmetic in the estimates. The third checks score identities, not real-world performance. AI checks only. No external peer review or direct observational prediction. The earlier G34 and G31 additions entered the main registers as R322–325 and N178–180. D117 and D131 were active on other branches and were left alone.

[D139](../../../DIRECTIONS.md#d139) is to fix a microscopic model, state and cutoff before looking at any area response. Compare an independently measured change of area with a prediction for a previously unseen energy perturbation. Include a blinded mixture and a control that randomises the microscopic eigenvectors while retaining the spectrum. If the coefficient is fitted to each pulse or the metric is updated with Einstein's equation, that experiment cannot establish the desired emergence.
