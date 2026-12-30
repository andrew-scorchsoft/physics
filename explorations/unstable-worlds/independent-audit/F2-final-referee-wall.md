# F2: final referee on the wall

30 December 2026. AI referee (Claude), no part in the work. Scripts and output: [checks/f2](checks/f2).

**Overall: PASS WITH REQUIRED CHANGES.** The threshold, the numbers and the "overlap grows" step hold. But WALL.md's statement doesn't follow from its assumptions as written, and some sentences oversell. Wording fixes all of it.

## 1. The conditional statement: HOLDS AFTER REPAIR

**Threshold: right.** I rederived it and found ρ\* by shooting, without the closed form. All five rows and rates agree. μ² < 0 does mean growth, and the continuum above 9/4 is harmless.

**"Overlap grows": right, for a suitable start.** Start at rest at the narrowest moment, in the trial profile u₀. Pick any negative μ² above u₀'s mean, and call its growth c(t). Then ⟨u₀,u(t)⟩ ≥ w c(t) − (1 − w), where w > 0 is u₀'s spectral weight at or below it. It needs a cut-off outside. NUMERICAL: no violations with 12 random healthy walls.

**What's wrong:**

- **(a)** The first threshold needs vacuum right to the centre. Assumption 1 gives only "some depth".
- **(b)** The rate is too strong for a slab. It's zero at depth π/ν, 54–60% of x_ν/L at π/ν + 0.1, and over 99.5% at π/ν + 1.
- **(c)** "Healthy" must cover the core and the outside, not just the wall.
- **(d)** A cut-off at fixed position in AdS, discussed in [2511.21362](https://arxiv.org/abs/2511.21362), breaks de Sitter symmetry. That's harmless while the mode grows, because the wall barely moves.
- **(e)** Step 3's "constant" is really √(cosh²ρ + ν² sinh²ρ). The zeros don't move.
- **(f)** None of the three assumptions has been fully derived, not just one.

**Header, last sentence:** "It rests on three assumptions. None has been fully derived for the real wall, and the third is the most open."

**Assumptions and conclusion:**

> 1. **Vacuum behind the wall.** From the wall down to a depth D, the background is one of the family, up to small corrections.
> 2. **A closed problem.** The small fluctuations of everything (bulk, wall, core and whatever lies outside) have a conserved, self-adjoint evolution. It has de Sitter symmetry, at least while the mode grows.
> 3. **No wrong-sign fields.** The kinetic energy of all of these is positive, once the gravity constraints are solved.
>
> **Then** there is a growing disturbance if θ(ρ_w) − θ(ρ_w − D) > π, where θ(ρ) = νρ − arctan(ν tanh ρ). If the vacuum reaches the centre, that means ρ_w > ρ\*, where ν ρ\* = π + arctan(ν tanh ρ\*). For a large bubble it means D > π/ν. The growth rate, in proper time on the wall, is at least that of a slab with rigid ends. That's zero at D = π/ν and within 1% of x_ν/L by D = π/ν + 1.

**Step 3:** "At μ² = 0 the regular solution is √(cosh²ρ + ν² sinh²ρ) sin θ/sinh³ρ, up to a constant."

**Last two sentences of "Why":**

> The growing mode itself needn't sit near the wall. What's shown is this: if there's a cut-off outside, a disturbance that starts at rest just behind the wall keeps an overlap with its starting shape that grows at least this fast.

## 2. The numbers: PASS, one change

HL, ρ_w, B, the 10⁻⁶² tuning, the e-folds and the 36 AdS radii all hold. T3's code, rerun, gives 1.111/N and 0.860/N, and I redid its last step.

"15 or more" wrong-sign fields assumes vacuum to the centre, which WALL.md itself doubts. **Use:**

> And it would take at least as many wrong-sign fields as there are trapped growing modes. If only the outer 30 AdS radii are vacuum, that's 6 for the weakest member and 13 or more near p1 and p2.

## 3. The brane's push: DOESN'T UNDERMINE IT, but the reason is incomplete

"Only the first few AdS radii" isn't enough, because assumptions 2 and 3 cover the unknown core. Causality fills the gap: the mode is large within about 10⁴ L/c, and a signal from depth s takes about e^s L/c. NUMERICAL: changing the core at depth 3.4 to 3.7 moved the growth at a rigid wall by a part in a million.

**Replace that bullet's last sentence:**

> The argument should still work. The disturbance is tiny in the outer 9 or so AdS radii, and nothing deeper can send a signal to the wall before the mode is large. This is an argument, not a proof.

In README, the far space "isn't one of these solutions" needs "unless the conditions outside are tuned". "Doesn't have to start" should be "may not have to start", since T3 calls the starting size a CONJECTURE.

## 4. The side finding: FAIR, two changes

D1 and D5 found the same shifts separately, and 5 × 10²⁹ follows. But "would come out" is too firm, and D5 says even the sign isn't established.

**Literature.** I searched INSPIRE, arXiv and the web, then the source text of 2211.10191, 2310.15032, 2311.14589, 2212.14004, 2511.21362, 2606.20942, 2612.31519, 2507.03748, 2105.03253 and 1807.01570. I found no classical back-reaction shift of ε. But [2211.10191](https://arxiv.org/abs/2211.10191) and [2311.14589](https://arxiv.org/abs/2311.14589) already get dark energy from 1/N quantum and string corrections to the brane's tension. [2612.31519](https://arxiv.org/abs/2612.31519), section 8, says the size of corrections to the smeared picture "is not known".

**Replace "The flux choice … isn't known":**

> In this averaged estimate, the October paper's example would get a dark energy about 5 × 10²⁹ times too large. A different flux choice might restore it. Modes that we left out enter at the same size, so we don't know the true shift, or even its sign. A quick search found no earlier calculation of it, though 1/N shifts from quantum and string corrections are already discussed for string dark bubbles (2211.10191, 2311.14589).

## 5. The verdicts: RIGHT, but three places oversell

INCONCLUSIVE is right for both.

- **README table:** "If the whole system is closed, has no wrong-sign fields, and is close to one of these solutions for a few AdS radii behind the wall, the vibration survives any large bubble. That's proved under those conditions. Nobody has derived them for this wall."
- **README, "The wall":** begin "If those conditions hold, the vibration survives when the bubble is larger than a few AdS radii."
- **Gravity 36, section 6:** "It finds that the mode survives if the bubble is large, the space just behind the wall is close to one of these solutions, and the whole system is closed with no wrong-sign fields. Nobody has derived these conditions for this wall." Also: "As an empty solution, it has a growing mode too."

## 6. Sharing: YES TO THE THEOREM; REWRITE QUESTION 1

The triplet is the right sector: it avoids the massless graviton and uniform bending, and the brane doesn't push on it. But:

- **"Your mixed boundary conditions" aren't given for this field.** The October paper cites others for them, and those I opened state them for the metric, not for massive scalars.
- **"If it does, the wall can't remove the growing mode"** is false without the other two assumptions.

**Use:**

> The mixed boundary conditions at the cut-off are given for the metric. What should the massive Kaluza–Klein scalars obey there? The unstable adjoint contains a triplet of the U(2) that an M5-brane on S₁ leaves unbroken, and it doesn't mix with 4D gravity. If the brane and the cut-off add no wrong-sign fields to that triplet, and the space just behind the wall is close to your vacuum, we find that the wall can't remove the growing mode. Do you see a way round that?

Question 2 is well posed and matters more. Ask it first, or on its own.

## Not checked

The masses, the constrained M5 and bulk action, T3's source formula and D5's shift from scratch, the localised brane, and most earlier-work claims in WALL.md. No specialist has checked this report.
