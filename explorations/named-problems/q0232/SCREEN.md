# Q0232 screen: do black holes make two-point functions as small as possible at fixed energy?

**Verdict: DROP.** The careful version is already proved in the source paper, in four lines. The general version is false for simple reasons. Screened 26 December 2026.

## What the authors mean

Source: [arXiv:2601.22077](https://arxiv.org/abs/2601.22077), section "Two-point functions" and the Discussion.

- **Fixed energy** means the same total (ADM) mass.
- **Smallest** compares three backgrounds only: a neutral black hole spread over the internal space, a small black hole localised on it, and a ball of thermal gas.
- **Two-point function** means equal times and a heavy probe, so G ≈ exp(−m_φ L), with L the shortest geodesic on a static slice.
- "Is there a more general principle?" is one sentence in the Discussion. There is no precise conjecture.

## The careful version is already settled

Write the slice as dr²/f + r²dΩ², with f = 1 + r² − m(r)/r^(d−2) and m(∞) = μ.

1. Energy density is proportional to m′(r). If it is never negative, then m(r) ≤ μ.
2. So f ≥ f_BH, and every curve outside the horizon is no longer than it is in the black hole.
3. The shortest curve can only be shorter still. So L ≤ L_BH and G ≥ G_BH.

The paper says this about thermal gas, but the argument uses only spherical symmetry, a static slice and non-negative energy density. **That is the principle in the heavy-probe limit.** It covers any such matter, charged black holes included.

[arXiv:2211.07654](https://arxiv.org/abs/2211.07654) proves the companion bound. For homogeneous states obeying the dominant energy condition, in two boundary dimensions, heavy-probe correlators never exceed the vacuum value (its section on spatial derivatives). [arXiv:1612.04373](https://arxiv.org/abs/1612.04373) bounds renormalised entanglement entropy from above by a weighted local energy density, with three-dimensional boundaries. That is the nearest thing to a general principle we found.

## The general version is false

Each of these breaks one assumption. They are kill tests at leading order, not refereed results.

| Drop this | What happens |
| --- | --- |
| Heavy probe unrelated to the state | Fill every m of one angular level ℓ with k quanta of the probe field. This is a rotation-invariant energy eigenstate. Its correlator gains 2k × a positive number × the zonal harmonic of ℓ, which is negative at some angles. G then passes through **exactly zero** at some angle, while the black hole's G is positive. For Δ = 2, ℓ = 1 on S³, one quantum in each m is over 100 times what the antipode needs |
| No direct coupling to the probe | A coupling g\|χ\|²φ² with g > 0 raises the probe's mass inside a ball of χ. It lowers G in proportion to g, which gravity doesn't fix. A large enough g beats the black hole |
| Rotational symmetry | At short distance the change in log G follows the local stress. Put more of it between the two points and G drops below the uniform black hole's |

We [checked](check.py) the last one in AdS₃, using an exact boundary-graviton state and a BTZ black hole of equal energy. At separation π, L ranges from 1.30 to 2.11 around the circle. BTZ has 1.74.

So the claim rests on the word "generic", which the paper doesn't define.

## What survives

**1. An averaged statement in AdS₃.** Averaged round the circle, L in the test above is 1.687, below BTZ's 1.740. We expanded to second order in the size of the boundary graviton, for modes 1 to 11, horizon radii 0.05 to 6 and separations up to π. BTZ was longer every time (NUMERICAL on that grid). A precise question would be:

> In AdS₃, among time-symmetric states of the same energy with non-negative matter energy density, is the circle-averaged geodesic length largest for BTZ?

It is clean and probably provable, at least without matter. But it only repackages the fact that stress-energy fixes vacuum AdS₃, so we expect few people to care.

**2. The localised black hole.** The paper *assumes* that its effective mass function exceeds the gas's at every radius ("Let us assume that it holds for all r"). It argues only for small and large r. For small mass, a linearised point source in AdS₅×S⁵ would test it.

## Traps for anyone who picks it up

- Averaging matters: pointwise claims fail as soon as the boundary stress isn't uniform.
- Scalars with negative mass-squared can have negative energy density, so m(r) ≤ μ isn't automatic. The choice of boundary condition also changes what "energy" means.
- [arXiv:2508.02895](https://arxiv.org/abs/2508.02895), which the open-problems list calls related, is about something else. It studies how the off-diagonal function in eigenstate thermalisation changes with energy.

## Correction for the open-problems list

Reword it: "settled for static, spherical states with non-negative energy density and heavy probes; false without those limits; no precise general conjecture exists".

## What we searched

On 26 December 2026: INSPIRE citations of 2601.22077 (4) and 2211.07654, arXiv abstract searches, and web searches for correlator, geodesic-length and entanglement bounds at fixed energy. We opened 2601.22077, 2211.07654 and 2508.02895, and read the abstracts of 1612.04373, [2611.41674](https://arxiv.org/abs/2611.41674) and [2605.25481](https://arxiv.org/abs/2605.25481). We found no earlier statement of the averaged question or of these counterexamples, but we searched for them only lightly.
