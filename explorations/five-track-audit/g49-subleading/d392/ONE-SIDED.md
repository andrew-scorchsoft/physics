# The one-sided remainder in the axion test: what it is

Task `onesided`, 1 January 2027. Claude (Opus 5.6). Check: `check_one_sided.py` (54 s, all asserts pass).
Takes up section 3 of [AXION-ROW](AXION-ROW.md). Equation numbers are from Agmon's thesis unless marked. No specialist has checked this.

## Verdict: (c), the test was not a legal one. S = 15π / 16π is not touched

Moving the changer on one side only is legal. **Moving it by an arbitrary f(u) is not.** The closed-open-open vertex must treat its two open legs alike, and that requires

**f(π − u) = −f(u).**

With that, the sum vanishes on one side alone, for the axion and for both dilaton vertices, at u = 0.7, 1.2 and 1.9. No wall, exchange or corner is missing from this test.

Labels: the remainder's form is NUMERICAL. That it can't contribute is an argument from two symmetries (section 3), with each symmetry also checked numerically.

## Criteria

Stated after I had reproduced the remainder and seen that it is even about u = π/2, but before the finite-displacement, leg-exchange, dilaton and κ¹ runs.

- **(c)** if the remainder multiplies only displacements that break a symmetry the vertex must have. The symmetry must be stated in the thesis or the literature, not invented here. The one-sided sum must then vanish for every legal f, including at finite size.
- **(a)** if some legal one-sided f still leaves a remainder, and a computed missing term cancels it, with an even part that vanishes by symmetry.
- **(b)** if that missing term, or the remainder itself, survives the side average for a legal displacement.

## 1. The remainder, exactly

Per unit f, upper sign for the left side (holomorphic changer moved), c = cot u:

| entry | side-even part (as before) | side-odd part |
|---|---|---|
| Ramond wall | 8c³ + 4c | 0 |
| κ¹ | c³ − 3c | 0 |
| Y | c³ + c | ±3i(1 + c²) |
| ten φ | −10c³ − 10c | 0 |
| sixteen θ, axion | 8c | ∓i(4 + 16c²) |
| **axion sum** | **0** | **∓i(1 + 13c²)** |
| θ, dilaton l vertex | 16c | ∓16i c² |
| θ, dilaton (A.27) | 16c | ∓i(18c² + 8/3) |

- At u = 0.7 and 1.9 the axion sum is 19.32i and 2.52i, as AXION-ROW found.
- For the dilaton, "side" means which side keeps the single changer when the open legs are Ramond. Only θ depends on it.
- **Second method for θ.** The dilaton rows come out the same from the other correlator engine. The axion rows come out the same from an amplitude with a real dilatino, one of each half, with no trace over states. Y has one engine only.

**Is it d/du of something?** Any function of u is, here −13 cot u − 12u. That doesn't help, because f is arbitrary and can be zero near both ends. So no end or corner piece could cancel it.

**The pattern.** Every side-even part is odd under u → π − u. Every side-odd part is even.

## 2. Why f must be odd

- β = tan(u/2), so u → π − u is β → 1/β. That is the rotation z → −1/z, which fixes the closed string and swaps the two open strings.
- The thesis imposes the same condition on its coordinates: f(−β) = f(1/β) = −f(β), (2.87). [2606.06596](https://arxiv.org/abs/2606.06596) has it in (4.9), and says after (4.28) that a choice without the symmetry needs "an explicit average" over permutations of the legs.
- For changers, [1508.02481](https://arxiv.org/abs/1508.02481) says the same in its four-point calculation: "we have to make the prescription symmetric under the permutation of the four punctures by taking averages".
- The rotation also reverses the direction across the strip. So a changer at u + f goes to (π − u) − f, which gives the condition above.

**Direct test.** I swapped θ and the propagator end and left the changer where it was. The entry becomes minus its value at π − u (four cases, to 10⁻⁵). So for an even f the vertex with legs (θ, propagator) and the one with (propagator, θ) differ, by twice the side-odd number. That isn't one vertex.

**Why only θ and Y show it.** They tell the two legs apart: the Ramond propagator's changer sits on one leg, and the gauge parameter's ghosts on one leg. The φ trace, κ¹ loop and wall sum over both legs equally, so they can't see the illegal part.

## 3. The one-sided sum redone

At **finite** displacement F, not only first order, one side only. "Legal" adds u with F and π − u with −F. Values are per F.

| u, side, F | sum at u alone | legal sum |
|---|---|---|
| 0.7, left, 0.01 | −19.64i | 0.0007 |
| 1.2, left, 0.02 | −3.05i | 0.0007 |
| 1.9, left, 0.02 | −2.38i | −0.0005 |
| 1.9, right, 0.02 | +2.38i | −0.0007 |
| 1.2, left, 0.01 + 0.01i | | 0.0001 + 0.0004i |

This could have failed. Single entries move by up to 0.9 per F at second order, and the sum still cancels. The real part also vanishes at each u separately, so AXION-ROW's averaged test holds beyond first order.
For the dilaton the same holds at first order, one side alone: 16c cancels against the other entries, as in [REVIEW-BOTH-VERTICES](REVIEW-BOTH-VERTICES.md), and the side-odd part is even in u.

**Why the remainder can't contribute, for any legal f.** Reflection z → −z̄ swaps the sides and sends u to π − u, without swapping the legs' roles. Reality makes the two sides complex conjugates. Together they force the real part to be odd and the imaginary part even in u. A legal f is odd, so the imaginary part integrates to zero. This doesn't use the numbers.

## 4. The other candidates

| candidate | result |
|---|---|
| κ¹ exchange, dilaton | ⟨dilaton, κ¹⟩ = ∓2√2, odd in the side. The dilaton appears once, so it drops out of the average. It isn't changed by f. |
| κ¹ exchange, axion | Zero with the changer on the vertex. A displaced changer gives 2√2 i f for either side. It enters only if the closed-open vertex itself is displaced, or f is not zero at the end u = 1/L. Neither happens here. |
| separated-changer κ¹ tadpole | Needs the same disc at u = 1/L, so it is absent for f zero there. |
| Y with a one-sided changer | Is the ±3i(1 + c²) above. |
| θ with no displacement, left minus right | 32i cot u for the dilaton l vertex. Odd in u, so zero with symmetric cut-offs. An asymmetric cut-off would leave a logarithm, as [BLIND-THETA](BLIND-THETA.md) warned. |
| corners | Out of reach of an f that vanishes near the ends. |
| shift h along the strip's length | See below. |

**A warning.** Averaging over sides is not enough in general. For a shift h(u) along the strip's length, the averaged axion sum is (1 + 13c²)h: real, and it would change S. The same leg symmetry, h(π − u) = −h(u), removes it.

## 5. Why the ledger is safe

- The circles used there, flat in D or flat in the strip, are symmetric under both the rotation and the reflection. So they have f = h = 0, and there is nothing to remove.
- Any legal displacement, on one side or both, leaves the sum unchanged.
- So the remainder gives no reason to change 15π, 16π or 1/8. It also adds no new evidence for the constants, such as the axion's 8π, which this kind of test can't see.

**What should change in AXION-ROW:** "A missing wall is possible" can go. The sum failed because f was not required to be odd.

## Strongest objection

I reuse the earlier engines' list of entries and their normalisations. The side-odd sum −i(1 + 13c²) is not itself zero, so this test can't check the relative size of Y and θ in that channel: any combination that is even in u would pass. A missing entry whose side-odd part is also even in u would go unnoticed. But it would be harmless for the same reason.
A missing entry with a side-even part would have to vanish by itself, because the real parts already cancel at each u.

## What failed on the way

- I tried to show the broken leg symmetry on the vertex with two φ. That test left out the term from the changer's own motion and didn't close. I dropped it for the leg-swap test.
- The first finite-displacement runs had F too large for the averaging circles and missed by up to 0.25 per F. Smaller F fixed it.

## Leaves open

- Does the one-sided sum vanish when the closed-open vertex is displaced too, so that 2√2 i f, the κ¹ tadpole and the wall at u = 1/L all enter?
- Can the real cancellation at each u, which holds at finite F, be derived as one identity?
