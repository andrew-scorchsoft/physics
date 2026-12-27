# If it can't entangle, and its effect looks the same to everyone, the vacuum glows without limit

**27 December 2026. AI work, not yet refereed. No specialist has checked it.** The full proof is in [PROOF.md](PROOF.md).

## The answer

*Two kinds of matter interact through any agent that's linear in the quantum state, in flat space, for a time T. Species 1 starts empty. Suppose that*

1. *the agent can't entangle species 1 with "species 2 plus one qubit"*
2. *it's unchanged by shifts in space*
3. *what species 2's starting state **changes** in species 1's particles looks the same to every inertial observer, for every packet that has time to respond, and isn't zero. For pairs of bosons that includes the extra heat.*

*Then the particles of species 1 made from empty space, per unit volume, number at least a constant times T³ (T² in two space dimensions, T in one).*

*If each mode also fills steadily, with switching on and off adding little, **the steady rate is infinite in every dimension.***

**PROVED**, given those assumptions. Nothing is assumed about the noise, the kicks, the strength or the mass. The noise can have a rest frame.

## Why it's true

- If the agent can't entangle, every response of species 1 costs particles in empty space: **response² <= n₁(1 + n₂ + extra heat)**. n₁ and n₂ count the particles made from the vacuum in two packets. *This inequality is KNOWN: it's a case of [Verch and Werner's](https://arxiv.org/abs/quant-ph/0403089).*
- If the response is the same at every speed, so is the price, and there's no end to the speeds.

## Numbers

| Case | Result |
| --- | --- |
| Known only up to boost Γ, one-point response r, three dimensions | At least r² (Γ² - 1)^{3/2}/(6 pi² <E^{-3}>) particles per unit volume |
| How badly relativity must fail | The sum over boosts of **response²/(1 + extra heat)** must be finite. In three dimensions it must fall faster than 1/boost² |

## What we corrected

- **"Local and not zero" isn't enough for a steady glow.** The response has to reach real particles. If species 2 has a single, different mass, the steady glow is zero.
- **T³ on its own doesn't prove a steady glow.** In that same example, switching on and off gives T³ too. So "no steady, finite rate" on the joint-kicks page needs one more assumption.
- **Mass isn't needed.** This count covers massless particles in two or more dimensions.
- **The blind solver's extra assumption (H5) can go here.** Their stronger bound on each mode still needs it, for boson pairs.

## What sits just outside

- **Dark:** an ordinary quantum force (it entangles), swapping the two species (it needs the helper to be caught), pushing by the average (not linear).
- **Finite:** drag with a rest frame (the response isn't the same for everyone), and rare, violent flashes (for bosons, the extra heat isn't).

Species 2's drag is included, because the response runs from its *starting* state to the end.

## It isn't the known "nothing or infinitely much"

That argument assumes the glow itself looks the same to everyone, and allows "nothing". Ours lets the glow have any frame, the response rules out "nothing", and it needs "can't entangle". They share the endless range of boosts, known since 1990.

## What it says about gravity

If gravity is linear, unchanged by shifts, can't entangle and reaches real pairs, then either its exact effect on empty space has a rest frame, in the response or the heat, or the vacuum glows without limit. *It doesn't say which.* This is flat space with free outgoing particles. Orbits and lab tests don't probe this response.

## Who could use it

People who build relativistic models of classical gravity or collapse. **It doesn't meet the project's bar.** We found no earlier example of joining the two known pieces this way, after [a full search](../paper/SEARCH.md) of the older wording and only eight narrow arXiv searches of this one.

## Weakest steps

1. Assumption 3 is about the exact response, at every speed. We can't derive it from "the pull is Einstein's".
2. Going from a run to a steady rate assumes steady filling.
3. We have no example with ordinary interacting particles.

## What it leaves open

- Can a local, causal law with an exactly relativistic response hide in the heat alone, beyond first order?
- For boson pairs in one space dimension, can the rate stay finite if modes don't fill steadily?
- How much entangling must an agent do to keep the vacuum dark, for a given response?

Failed ideas: [DEAD-ENDS.md](DEAD-ENDS.md). Scripts and output: `scripts/`.
