# If it can't entangle, and its effect looks the same to everyone, there's no limit to what empty space makes

**27 December 2026. AI work. No specialist has checked it.** [One AI referee](REFEREE.md) passed the core and found two headlines false as worded. This version repairs them. Proof: [PROOF.md](PROOF.md).

## The answer

> **Theorem (PROVED).** Species 1 is a free field in d space dimensions, massive, or massless with d >= 2. It starts in its vacuum. L_T takes the starting state of species 2 to the state of species 1 after a time T. Suppose that
>
> 1. L_T is linear, a legal quantum map, and can't entangle species 1 with a qubit that starts entangled with species 2
> 2. it's unchanged by shifts in space, and so is species 2's vacuum
> 3. for one state of species 2 and one or two packets of species 1 with bounded momenta, the response is at least r > 0 and the extra heat at most d, at every boost and turn that fits in the run.
>
> Then the particles of species 1 made from empty space, per unit volume, number at least **C(T² - t₀²)^{d/2}**, with C > 0. For d >= 2 the number per unit time has no limit as T grows. *The count includes particles made by switching the interaction on and off.*

That's T³ in three dimensions. Assumption 3 needn't mention heat for fermion pairs or single bosons.

> **Proposition (PROVED).** For bosons, suppose that a one-point response isn't zero, and is the same at every boost and turn that fits and every time in half of the run. Let species 2's state have a bounded density in energy and momentum. Then each mode of energy E holds at least a constant times T/E particles. So **no finite steady rate is possible in any dimension.** Switching can't fake this.

The vacuum's own noise can have a rest frame, and nothing is assumed about the kicks or the strength.

## Why it's true

- If the law can't entangle, a response costs particles in empty space: **response² <= n₁(1 + n₂ + extra heat)**. n₁ and n₂ count what the vacuum makes in two packets. *This is KNOWN: a case of [Verch and Werner's](https://arxiv.org/abs/quant-ph/0403089) condition.*
- The same response at every speed means the same price, and there's no end to the speeds.

## What was wrong

- **"The steady rate is infinite in every dimension" was FALSE as worded.** Modes can fill up and stop. If the bosons leak away, the number per unit time stays at 0.026 in one dimension, with all three assumptions true.
- **T³ doesn't prove a steady glow.** Switching alone can make it.
- **For pairs, a steady rate isn't proved.** Even if the pair response holds throughout the run, a model of separate modes fills only as the square root of T. *Unrefereed.*

## What sits just outside

- **Dark:** an ordinary quantum force (it entangles), swapping the species (only the helper qubit catches it), pushing by the average (not linear).
- **Finite:** drag with a rest frame, and rare, violent flashes, whose extra heat grows with speed.

## It isn't the known "nothing or infinitely much"

That argument, known since at least 1999, assumes that the glow itself looks the same to everyone, and allows "nothing". Ours lets the glow have any frame, and the response rules out "nothing".

## What it says about gravity

If gravity obeys the three assumptions, then in three dimensions the number made per unit time has no limit, switching included. To avoid that, a law that keeps 1 and 2 needs a rest frame in the response or in the extra heat, or no such response at all.

**"Classical" doesn't mean "can't entangle".** A classical field that watches the *total* stress of two species can entangle them. Memoryless classical laws obey assumption 1 if the species share no loss of coherence, have no direct link and start uncorrelated with the field. If a law breaks assumption 1, this theorem says nothing about it. This is flat space with free outgoing particles.

## Who could use it

People who build relativistic models of classical gravity. **It doesn't meet the project's bar.** We found no earlier example of joining the known pieces this way, after [a full search](../paper/SEARCH.md) of the older wording and only eight arXiv searches of this one.

## Weakest steps

1. Assumption 3 is about the exact response, at every speed. It doesn't follow from "the pull is Einstein's".
2. We have no example with ordinary interacting particles.

## What it leaves open

If a law runs the same way at all times, must boson pair modes fill in proportion to T?

Failed ideas: [DEAD-ENDS.md](DEAD-ENDS.md).
