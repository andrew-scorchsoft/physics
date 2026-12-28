# Referee 7: is "almost all points are loud, in every dimension from 3 up" right?

**28 December 2026. One AI referee, no specialist.** I read [referee-6's proof](../referee-6/PROOF.md) and, for set-up, [referee-2's](../referee-2/PROOF.md). I didn't read any other referee's report. I re-derived every step by hand and ran three numerical checks. I didn't search the literature.

## Verdict

**The theorem and the vector version are true as stated, and the proof is complete. PROVED.** I found no wrong step. The four consequences for states also hold. The fourth needs two lines of repair about measurability. The rest of my list is wording, or steps worth writing out.

One sentence in the closing section is too broad: "Webs that aren't Poisson. ½ stays best". That's right for lattices only (repair 2).

## Step by step

| Step | Holds? | What I checked |
|---|---|---|
| Local version g_r | Yes | g_r is the conditional chance of 𝒟 given the points in a growing ball, so it converges in mean for each s. The ball is unchanged by rotations in the pair's rest frame, so g_r is covariant and the error depends only on s. The factor in front of H(s) ds is bounded, so (1) is uniform in large R. |
| Added points versus the box's own | Yes | By Mecke's formula, a sum over distinct points of ω is an integral with those points added. g_r then sees the other corners too. On good walks no other corner is in the ball. On bad walks only 0 ≤ g_r ≤ 1 is used. |
| 1, decay (2) | Yes, for R ≥ R₀ | The measure is ½ds dτ ρ^{D−3} dn, as claimed. For \|p⁰\| ≤ 2\|**p**\| the sphere's transform is enough, and this covers the transition region \|p⁰\| ≈ \|**p**\|. Outside it the phase's derivative is at least \|p⁰\|/3. All later derivatives of ρ in τ are bounded uniformly in s and R. H is only integrated over, so it needn't be smooth. |
| 1, Hölder | Yes | m₂ ≤ CR², m₈ ≤ C, so m_k ≤ CR^{(8−k)/3}. Q does better than A. Mixed words follow by Hölder. |
| 2, weak limit with mass | Yes | The transform of μ_R is ∫∏ν̂(p+ξ_i)dp, dominated because 8κ = 4(D−2) > D. In D = 3 that's 4 > 3. |
| 2, f₂ in L^p | Yes | D = 3: the arc has length at most C(\|z²\|/\|z\|)^{1/2}, which gives (\|z²\|\|z\|)^{−1/2}. That's in L^p near the cone for p < 2 and near 0 for p < 2. D = 4: the band's area is proportional to its width. If \|**z**\| is small compared with \|z⁰\|, f₂ is bounded. |
| 2, zero mass of bad walks | Yes | The pairs (4/3, 4), (8/5, 8/3), (2, 2) are right, and 4/3 and 8/5 are below 2. The masses do agree (repair 3). Q-links have bounded densities, so words with Q are easier. |
| 2, overlaps | Yes | For null directions l₁, l₂ at least η apart, each region fixes p·l_i to within C/R. The part of p orthogonal to both is bounded, because l₁ and l₂ drop out. So the volume is at most C(η,r)R^{−2}. This includes links that share a corner. |
| 2, passage to the limit | Yes | Bad sets are closed and shrink to a null set, so limsup μ_R(bad) ≤ μ(bad) → 0. The order is R → ∞, then η → 0, with r and b fixed. |
| 3, repeated points | Yes | A(x,x) = 0, and Q(x,x) = Q(0) costs no more than any other bounded link. Double edges are counted. My own program covers all 4,139 patterns and finds the worst exponent 8/3 − D, so −1/3 in D = 3 ([count7.txt](count7.txt)). |
| 4, trace on the box | Yes | All words are cut to Λ, and the Q's are exact, so the main term is tr(1_ΛK1_Λ)⁸. The bound by tr(1_ΛK⁸1_Λ) is the Berezin–Peierls inequality. No boundary term is lost. L is fixed throughout. |
| 5, back to F | Yes | The diagonal matches: Q = A − E holds there with A = 0. Using 𝒟 in place of g_r costs δ_r. The second term needs E[‖E_Λ‖N] ≤ (E‖E_Λ‖⁸)^{1/8}(E N^{8/7})^{7/8}, which is right. Q_∞ ≥ 0, and its total c₀ depends on neither b nor r, because g_r has mean exactly q. So the limits R, b, r can be taken in that order. |
| 5, ergodic theorem | Yes | It's applied to sections of the field H_ω, with translations acting unitarily (repair 5). F has density 0 in almost every configuration, so F is empty. |
| Consequence 1 | Yes | Averages of boosted laws leave the law of W(0,0) alone. {W ≤ M} is a closed set, so Lemma 3 gives 0 for the law we began with. Every timelike pair lies in Q ∪ −Q, so Corollary 1 covers all of 𝒟 = {Δ ≠ 0}. |
| Consequence 2 | Yes | It's the cube argument of Theorem 3(a) with 0 in place of ½. |
| Consequence 3 | Yes | K(x,y) = 0 is exactly ⟨v_x,v_y⟩ = 0, and the bordered matrix supplies Ω. "Almost every s" follows from Fubini: for a given Δ ≠ 0, only countably many s are bad. |
| Consequence 4 | Yes, after repair 1 | |

## Attempts to break it

- **A rule that looks at the whole web.** To defeat the proof, 𝒟 would have to give each point a hidden type, so that F could be one type. A covariant recipe can't: the web seen from a point is ergodic under boosts, so any such type is the same for all points. For pairs, g_r removes the rest.
- **A rule that rarely holds.** Only ∫Hq > 0 is used. The size of q affects how large R must be, not the conclusion.
- **Extra randomness: a real counterexample if it were allowed.** Give each point an independent coin with P(1) = p. Let 𝒟 mean "linked, and both coins are 1". This is Poincaré-invariant in law, but it isn't a recipe from ω. The points with coin 0 have density 1 − p and no related pair. So "a recipe from ω" can't be dropped.
- **No Lorentz covariance: also a counterexample.** Let 𝒟 relate pairs less than 1 apart in one frame. Each point then has finitely many partners, and a homogeneous unrelated set of positive density exists.
- **D ≥ 3** is needed by this method. I found no counterexample in D = 2.

The hypotheses are therefore right. I'd call them natural rather than minimal: the Poisson law could probably be weakened to one with fast decay of correlations, which nobody has tried.

## Numbers

Webs in D = 3, in a box of side 3R, up to 74,133 points ([norm7.py](norm7.py), [norm7.txt](norm7.txt)). The table gives ‖A − Ā‖, with a scaled so that ‖Ā‖ tends to a constant. "Odd" means that an odd number of points lies between the pair.

| R | link | odd | marked by coins (control) |
|---|---|---|---|
| 4.5 | 0.518 | 0.509 | 0.583 |
| 8 | 0.365 | 0.366 | 0.442 |
| 14 | 0.255 | 0.253 | 0.388 |

The first two fall roughly like R^{−0.6}, as the proof needs. The control levels off. A two-colour calculation gives it a floor of (1+√5)/8 ≈ 0.405 times ‖Ā_link‖, which is 0.345 at R = 14. So the test can tell a true case from a false one. These runs support steps 2 to 4 and don't prove anything. The decay estimate (2) in D = 3 was also checked for |p| up to 1,000 ([decay7.txt](decay7.txt)).

## Repairs

1. **Consequence 4.** (a) m_x(s) needn't be measurable in s at a point where φ_x has no distribution. Sum only over the points that have one, and bound their share of {|m_x(s)| ≥ ε} by the maximum over all states. (b) "Upper semicontinuous in s, so Fubini applies" isn't enough by itself, because that doesn't give joint measurability in (ω,s). Say instead: for n points, the largest share is upper semicontinuous *jointly* in s and the n×n matrix Δ, since the constraints form a closed set with compact fibres. Composing with ω ↦ Δ makes it jointly measurable.
2. **"Webs that aren't Poisson. ½ stays best, by the ℤ³ example."** Change it to: "For lattices ½ is best, by the ℤ³ example. For Poisson webs with extra independent marks even ½ fails: with the coin rule above, a share 1 − p can stay quiet." Theorem 2 of the main proof is safe, as it takes Δ to be a function of ω.
3. **Lemma, part (ii).** Write out why the masses agree: ∫ν(dw)f_{7−m}(−w−u) = f_{8−m}(−u) for almost every u, so the total is ∫f_m(u)f_{8−m}(−u)du = f₈(0). Part (i) is the same with f₂ and f₆. Add that a corner one Q-link away is off the line because Q has a density.
4. **(2)** holds for R ≥ R₀(H). Say so.
5. **Step 5.** Say that translations act unitarily on the square-integrable sections of H_ω, taken as the closed span of the v_x. The mean ergodic theorem applies there. For Weyl states include Ω in the span.
6. **Statement.** Add: "𝒟 is a function of ω alone. With extra randomness the theorem is false."
7. **Consequence 1.** "States" here means states allowed the value ∞ on the diagonal.

Repairs 1 to 7 are my wording, and nobody has checked them.

## What I didn't check

- Whether this is already published.
- The theorem number in the D = 2 citation. I checked only the abstract of [Jin, Kwan and Lichev](https://arxiv.org/abs/2501.12373). It gives an independence number of order n log log n/log n for two-dimensional random orders, which supports the claim.
- Theorem 1, Corollary 1 and Lemma 3 of the main proof line by line. I read them, used them as stated and saw no error.
