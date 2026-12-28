# Trying to break the chain

**28 December 2026. Adversarial AI referee (Claude). No specialist has checked this. Nobody has refereed what's marked "here".**

**Corrected the same day**, after a [referee's report](../dark-means-quantum/referee/REPORT.md) on step 3. Changes are marked *(corrected)*.

**Verdict: KEEP AS A MAP.** As one argument it's circular: step 5 uses Einstein's equation to second order, and step 6 returns it to first order. Nothing here meets the bar.

| Step | Verdict |
| --- | --- |
| 1. Assumptions | **Too weak as worded, too strong as used** |
| 2. So gravity can entangle | **Holds only with extra hypotheses:** linearity, and a source that links vacuum to pairs |
| 3. Noise is the minimum | **Holds after two repairs.** Mostly KNOWN. It doesn't need step 2 |
| 4. Thermal in a ball | **KNOWN**, for massless fields only |
| 5. Only 1/4G works | **Holds given G37's assumptions.** Not a definition, but it's Jacobson's argument run backwards |
| 6. Einstein's equation follows | **Circular here.** It also holds a different volume fixed |
| 7. The web can't supply the entropy | **Fails.** G33 isn't about entropy |

## Step 1

- *Too weak.* A scalar gravity is causal, looks the same to everyone and gives Newton's law for slow matter. Spin 2 isn't an output.
- *Too strong.* Later steps use Einstein's response at every momentum, even for light. G23 calls that a leap.

## Step 2

**FALSE as worded.** Semiclassical gravity meets step 1, stays dark and doesn't entangle. The missing word is *linear*.

With linearity, exact darkness closes more exits than G23's "finite glow":

- *A rest frame in the drag:* the glow is sqrt(D² + F²) - D, above zero whenever F isn't.
- *Joint flashes:* put zero glow into the inequality behind G23's Proposition 2. With finite heat and damage, the pull is zero. This covers only its class: product kicks in bounded regions, at first order.
- *Cosmic clock and slow sound:* step 1 excludes them. Their pull has a rest frame.
- *The agent that first asks "is anything there?":* **survives**, unless the source is a local field and causality is exact below a Compton wavelength.

It does cover gravity, at first order: Theorem 2 needs one spin part of a pull between stress tensors, and spin 2 will do. Theorem 1's response can't be derived from Einstein's average law, as G23 says. Theorem 3 excludes a classical record, which isn't the same as "can entangle". The entangling involves real pairs, not slow masses in a laboratory.

## Step 3, derived

Use G23's first-order setting: kicks of strength M_ij(P) that act on one species at a time through T_i. Absorption minus emission is 2D, where D = Im F.

1. Dark means that emission, M_ii(-P), vanishes for every future P. If single particles aren't kicked either, it vanishes at spacelike P.
2. Positivity then kills M_12 there too, since |M_12|² <= M_11 M_22.
3. So M lives on the forward cone and M_ii = 2 Im F_ii. Write M_12 = n + iq as in the no-entangling proof. Vanishing at -P gives n(P) = iq(P), if n and q are defined for flipped P. In the no-entangling proof's own convention it's n(P) = -iq(P) *(corrected)*. The pulls fix q and the direct force.

**So the average law fixes every kick and the force between the species: PROVED at first order in that setting, if some dark state sees every part of T. Refereed once by an AI agent, whose repairs nobody has refereed** *(corrected)*. We first said that it fixes the whole map. That's FALSE. A term acting on one species alone, such as Gλ∫φ₁⁴, is left over. It's the spectrum condition plus the zero-temperature fluctuation-dissipation relation, both KNOWN. With a Wightman function W it's one line: W(P) - W(-P) = 2 Im χ(P), and W(-P) = 0. But that assumes a quantum mediator.

Two repairs:

- **A gap at the light cone. FALSE as worded.** Add covariant noise c·δ(P²) at both signs of energy, a bath with equally many gravitons in every mode. A lone *free or neutral* particle can't absorb a lightlike kick at lowest order, and nor can the vacuum. A charged one can, by shining *(corrected)*. So free particles and the vacuum stay dark at first order, though the noise isn't minimal. Atoms in their ground states must stay dark too, at every velocity and in superpositions, with fixed mass shifts allowed *(corrected)*.
- **"Least noise" means two things:** |F| for G23's classical record, but |Im F| here, which is zero for Einstein's response off the light cone.

*What it does rule out.* Darkness forces Im F >= 0. The ghost in curvature-squared gravity, 1/P² - 1/(P² + m²), has Im F < 0 at s = m², so emission there is at least 2|Im F|. This is the KNOWN ghost instability, if the ghost responds causally. Healthy extra scalars and massive spin 2 pass.

## Step 5, the algebra

Let G be the constant in the field equation. Then G37 gives δA = -4G ΔK. With S = ηA + S_out,

  ΔS = (1 - 4Gη) ΔK - S_rel.

S_rel is second order in the change of state and ΔK is first order. Heating or cooling a mode gives ΔK either sign. So for any other η some state wins. **PROVED, given G37's assumptions.** For one thermal mode the best gain is 0.0050, 0 and 0.0043 at 4Gη = 0.9, 1 and 1.1 (NUMERICAL).

It's a real constraint, since η and G are defined separately. But traceless matter gives the same equation at first order. That's Jacobson's relation read backwards.

## Step 6: is the output in the input?

**Yes.** G37 assumes metrics that solve Einstein's vacuum equation to second order.

The volumes clash too. Step 5 needs fixed V_4, and Jacobson fixes V_3. At fixed V_4, with one flat reference, a small ball gives G_00 - G/6 on the left and T_00 on the right. For every observer that means G_ab = 8πG(T_ab - T g_ab/10), which conserves energy only if T is constant. So the steps join only for traceless matter, or if a cosmological constant is adjusted ball by ball.

**The weakest input that returns something new.** Take *linear* gravitons, S = ηA + S_out, and a maximum at fixed V_4 for every small ball and observer. Let 𝒯 be the amount by which the second-order equation fails. By G37's equation (matter), every ball needs 𝒯_00 - 𝒯/6 = 0 at its centre. So 𝒯_ab = -(𝒯/6)g_ab, and its trace gives 𝒯 = 0. **The maximum then fixes how gravity feeds on itself, at second order.** SKETCH, not refereed. But Weinberg and Deser got self-coupling from linear spin 2 without entropy (from memory, unchecked). Using A and V_4 of a metric also puts general covariance in.

## Does a maximum rule out other responses?

**A free massless scalar with a term ½ξφ²R, by hand.** Use G37's equation (matter), the improved stress tensor, Wald's entropy term and the known scalar K. Then

  -ΔS_gravity = K + (2π/R²)(6ξ - 1) ∫ φ² d⁴x, over the diamond.

**PROVED here, given those inputs.** The two sides agree to 13 digits on random spherical waves at ξ = 0, 0.1, 1/6 and 0.4. Only ξ = 1/6 passes.

This isn't a selection rule. At this order redefining the metric shifts ξ, and changes only *whose* V_4 is fixed (checked). **The principle picks a ruler, not a theory**, unless matter's own metric must define V_4.

**A scalar that pulls on matter.** Let matter see (1 + 2αφ)η_ab, with φ a free wave, and use matter's area and V_4 with constant η. For φ = cos(ωt) sin(ωr)/ωr and a small ball, δA = -(8π/15)αω²R⁴. It has either sign, so the vacuum isn't even level. **PROVED here,** and direct areas and volumes agree (NUMERICAL). So this scalar is excluded, but only because the entropy was fixed as constant × area.

**Massive fields.** The ball's K isn't local, so this rule can't match it at finite size (ARGUMENT). That counts against an electron as much as a massive graviton.

G37 already says that the V_4 rule fails for matter with a trace, and for some waves above four dimensions.

## Step 7

G33 is about a free field on an endless flat sprinkling, and computes no entropy. A ball is finite, and G33 finds finite states with a beginning or with expansion.

## The one statement to try

> **Only one dark completion (CONJECTURE).** Gravity acts linearly on quantum matter, at first order in G. Its average effect on every local observable is that of linearised Einstein gravity. The vacuum, single particles and atoms in their ground states stay exactly dark. Then the whole map, *joint kicks included*, is the one given by exchanging and emitting quantum gravitons.

- **Why it matters.** It assumes nothing quantum about gravity. Without joint kicks, the kicks and the force between species are proved above. **This conjecture is now FALSE as worded.** See [dark-means-quantum](../dark-means-quantum/README.md).
- **What kills it.** A causal law with joint kicks that is exactly dark and has the same average but different noise. Try this first, with kicks spread over all spacetime.
- **What we'd see.** If F couples only to stress, Im F >= 0 makes extra Yukawa terms attractive between bodies of the same make-up, or if the extra force couples equally to all matter *(corrected: "every" was FALSE)*. It also needs F to grow no faster than a power. KNOWN, for example Dvali and others ([1006.0984](https://arxiv.org/abs/1006.0984), section III).
- **Does it meet the bar?** No, not alone. It would help people testing whether gravity is quantum, but it isn't unification.
