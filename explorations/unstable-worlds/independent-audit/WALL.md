# The bubble's wall doesn't save the flag-space vacua, if the wall is healthy

**30 December 2026. AI-assisted, no specialist has checked it. This is separate from the theorem in [Gravity 36](../../../papers/gravity/gravity-36/README.md), which is about the empty solution.**

**CONDITIONAL.** The proof is below. It rests on three assumptions, and one of them hasn't been derived for the real wall.

## The question

Every solution in the October 2026 family ([2610.08939](https://arxiv.org/abs/2610.08939)) has a scalar with m²L² = −4 − ν², below the stability bound. In a dark bubble, our universe is a wall between two of these solutions. Can the wall stop the scalar growing?

## The statement

Write the wall's Hubble rate as H and the AdS radius inside as L. Slice the inside as L²(dρ² + sinh²ρ dS₄), so the wall sits at sinh ρ_w = 1/(HL).

**Assume**

1. **Vacuum behind the wall.** Out to some depth behind the wall, the solution is one of the family.
2. **A closed problem.** The small fluctuations of bulk and wall together have a conserved, self-adjoint evolution with de Sitter symmetry.
3. **A healthy wall.** The kinetic energy is positive.

**Then** the bubble has a growing mode if ρ_w > ρ\*, where ρ\* solves

ν ρ\* = π + arctan(ν tanh ρ\*).

For a large bubble, a slab of vacuum deeper than π/ν behind the wall is enough. The growth rate, in proper time on the wall, is then at least about x_ν/L, where x_ν is the largest zero of the Bessel function K_iν. It doesn't matter what else the wall does: its tension, mass terms, extra fields and breaking of SU(3) drop out.

## Why

1. A scalar χ(ρ) times a de Sitter mode of mass² μ²H² obeys −(sinh⁴ρ χ′)′ + m²L² sinh⁴ρ χ = μ² sinh²ρ χ. It grows if μ² < 0.
2. Take a trial fluctuation that is zero at the wall and beyond. No wall term can see it. So the lowest μ² of the full problem is no higher than the lowest μ² with the field held at zero on the wall. This is where assumptions 2 and 3 are used.
3. At μ² = 0 the regular solution is sin(θ)/sinh³ρ times a constant, with θ = νρ − arctan(ν tanh ρ). It first vanishes when θ = π, which is the condition above. Past that point the rigid-wall problem has μ² < 0.
4. For a large bubble the rigid-wall mode becomes z²K_iν, and its first zero gives the rate. ∎

The steps are written out in [D2-survival-blind.md](D2-survival-blind.md) and [D1-background-blind.md](D1-background-blind.md). The full mode needn't sit near the wall. What's proved is that its overlap with a profile just behind the wall grows ([D4-hostile.md](D4-hostile.md)).

## Numbers

| m²L² | Where | ρ\* | Largest H L that isn't excluded | Rate × L |
| --- | --- | --- | --- | --- |
| −4.4528 | weakest member of the family | 5.55 | 0.0078 | 0.012 |
| −5.955 | the 8 at p1 | 2.92 | 0.108 | 0.183 |
| −6.251 | the 27 at p1 | 2.75 | 0.129 | 0.222 |
| −6.774 | the 8 at p2 | 2.50 | 0.165 | 0.290 |
| −7.200 | the 27 at p2 | 2.35 | 0.193 | 0.346 |

The authors' example has L ≈ 37 µm and today's dark energy, so HL ≈ 2.5 × 10⁻³¹ and ρ_w ≈ 71. That's far past every threshold. The mode grows by a factor e in about 10⁻¹² seconds or less near p1 and p2. Expansion takes 10¹⁰ years.

**The parent has the same problem before any bubble forms.** It grows in a time of about L/x_ν, times a logarithm of the starting size. By the authors' own probe formula a bubble has exponent B = 24π²/(ℓ₄²Λ₄) ≈ 3 × 10¹²². That value is KNOWN ([2105.03253](https://arxiv.org/abs/2105.03253)). And e^−B isn't a decay rate here, because the parent isn't a local minimum: its Euclidean version already has infinitely many negative modes.

## What isn't shown

- **The wall's kinetic energy.** Nobody has derived it for this M5-brane with the special boundary conditions that dark bubble gravity uses. Two things soften this. Part of the 8, a triplet under the wall's leftover U(2), can't mix with the massless graviton or with uniform bending of the wall. And it would take at least as many wrong-sign fields as there are trapped growing modes, 15 or more in the example if the inside is vacuum right to its centre.
- **The vacuum behind the wall.** The brane itself pushes on the unstable mode. A probe M5 on the two-sphere S₁ gives it a kick of order 1/N, where N is the number of flux units: about 1.1/N at p1 and 0.86/N at p2, in natural units, on at least one side of the wall ([T3-wall-source.md](T3-wall-source.md), NUMERICAL). Going inwards the disturbance grows. In the authors' example it becomes large about 36 AdS radii behind the wall, unless the conditions outside are tuned. So the inside isn't vacuum down to its centre, and nobody knows what is there. The argument above still works, because it needs only the first few AdS radii.
- **Starting size.** Because of that kick, growth doesn't have to wait for quantum jitters, which we estimate are smaller, about N^(−3/2). How big the mode really is when a bubble forms is a CONJECTURE.
- **Where it ends.** A growing mode in linear theory says nothing about the final state. It could settle somewhere harmless.
- **Early times.** If HL is above the value in the table, this argument says nothing.
- **A cut-off.** Dark bubble papers put a cut-off outside the wall. It would have to sit within a few L of the centre to save the parent, and then the bubble wouldn't fit inside.

## What it means for the model

- **It doesn't rule the model out.** It removes one escape: the wall can't be what makes the vacua safe, unless it's unhealthy or the vacuum behind it is gone.
- **What the model needs** is a reason why the growth ends in a state that still has a barely unstable brane. The tuning is about 1 part in 10⁶².

## What's already known

- **Delgado and Redi, [hep-th/0301151](https://arxiv.org/abs/hep-th/0301151) (2003)** have the core of this for flat branes: below the bound there are always modes with m² of order −1/L², and a mass term on the brane doesn't cure them.
- **Kaplan, Lee, Son and Stephanov, [0905.4752](https://arxiv.org/abs/0905.4752)** have the π/ν condition between two walls.
- **Ghoroku and Yahiro, [hep-th/0211112](https://arxiv.org/abs/hep-th/0211112)** solved a scalar ending on a de Sitter brane, and stopped at the bound.
- **[1807.01570](https://arxiv.org/abs/1807.01570) and [2612.31519](https://arxiv.org/abs/2612.31519)** already say that an unstable parent is a worry for dark bubbles.

What we add is a de Sitter wall with an explicit limit on HL, and the use on this model. We found no earlier example of either on 30 December 2026 ([search](C2-prior-work.md)). A specialist may well call it a straightforward extension.

## How it was checked

The lead froze [a prediction](START.md) first. Two agents who weren't told it got the same threshold and rate. One evolved the scalar directly behind a moving mirror and matched the rates to about 1.5%. A fourth agent, told to break it, couldn't, but narrowed the wording. The brane's push was computed from one agent's formula by a second agent, with two independent codes for the mode. Nobody has checked the repaired "overlap grows" step except the agent who wrote it.
