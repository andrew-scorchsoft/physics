# Referee 1: "An endless random web has no quiet state"

*28 December 2026. A fresh AI referee, not a specialist. I read only the paper until I had a verdict on each proof. Then I opened the notes and the earlier referees' reports.*

## Verdict

**Minor revision. Every numbered theorem, lemma and proposition is PROVED as stated.** The condensing broke no theorem. One appendix claim is stated for more functions than its proof covers (repair 6), but Theorem 8 doesn't need the extra ones.

The trouble is in the text around the proofs. **Four side statements are FALSE as written** (repairs 1 to 4). **A figure in a caption doesn't belong to its table** (repair 5). The title, the abstract and Table 1 each say slightly more than is proved (repairs 7 and 8).

Nothing here was checked by a specialist. My replacement wording hasn't been refereed.

## Table of steps

| Step | Verdict | What I checked |
| --- | --- | --- |
| Floor (2) | PROVED | W + Wᵀ ± A is 2W or 2Wᵀ |
| Theorem 1, steps 1 to 5 | PROVED | T* = T′ on sections. J commutes with S, U and 𝒫. Both directions of average have one limit. The point z = 0 is harmless |
| States to kernels | PROVED | κ and κᵀ are both positive, so −k ≤ a ≤ k. That gives the Cauchy bound |
| Lemma 1 | PROVED | The law of ω is Poisson throughout, which gives compactness and domination. Two words to add (repair 9) |
| Lemma 2 | PROVED | The counts depend on ω only, so ergodicity of the web is enough, whatever F is |
| Theorem 2 | PROVED | The origin's r isn't changed by boosts. {r ≥ c} is closed |
| Theorem 3, cubes | PROVED | See below |
| Theorem 3, "Theorem 2's proof covers any translation-invariant law of normalised states" | PROVED | It uses positivity, κ(x,x) = 1, (5) and covariance of the rule. It never uses where κ came from |
| Theorem 3, states on ω ∩ λR | PROVED | q_M(C) depends on all of ω, not only on ω ∩ C. That's fine: it's covariant, subadditive and at most N(C) |
| Remark (i), coins | GAP | True of quiet points, but it misses that the headline survives (repair 3) |
| Remark (ii), one-frame rule | PROVED | State (9), or a large diagonal, does it |
| Remark (iii), lattices | "Three links" is FALSE under the paper's own definition | Repair 4. The rest is right |
| Remark (iv), averaged rule | **FALSE** as written | Repair 2 |
| Theorem 4 and its numbers | PROVED | Below |
| Theorem 5, formula, c_h, 0.0081, "every integer T" | PROVED | One sentence to add in the fourth moment (repair 10) |
| "Why smoothing fails", σ³ | **FALSE** | Repair 1 |
| "Quiet in any place or list of places" | **FALSE** as written | Repair 4a |
| Table 2 | Matches [t1.txt](../../../../explorations/no-shared-vacuum/referee-5/t1.txt) and `t1.py` | All 15 figures, the web counts, and random vectors at the two largest sizes only |
| Table 3 | Figures match [spacelike.txt](../../../../explorations/no-shared-vacuum/referee-8/spacelike.txt) and [predict.txt](../../../../explorations/no-shared-vacuum/referee-8/predict.txt). The caption's 0.015 doesn't fit them | Repair 5 |
| Proposition 6 | PROVED | The sums of ε_j converge, for E and for each g_j |
| State (9) | PROVED | |
| Theorem 7 | PROVED | V(Z) = (4π/3)[ln((Z+1)/2) − (Z−1)/(Z+1)]. The volume element is 4πR dg dZ, and g ≤ 1/Z |
| Full de Sitter statement | PROVED | The pattern is a two-dimensional order, so it fits in D = 4. The singular values give at least ln(2n+1)/2π |
| Real part zero for timelike pairs | PROVED | |
| Theorem 8 and Appendix B | PROVED for smooth f, g | "Bounded f" is a GAP (repair 6) |
| Theorem A and Appendix A | PROVED | Below. The renaming of Q to Y is clean: no stray Q is left |

Equation numbers are those of the PDF, where (5) is the commutator of a normalised state.

### Theorem 3, the cube step

- The states in the cubes are chosen from the whole web, seen from the cube's centre. So the law is translation-invariant once the grid is shifted at random.
- (5) fails only for pairs in different cubes. Two fixed labels sit at a fixed distance, so that has probability of order 1/L.
- Lemma 1 then gives (5) exactly in the limit, and p ≤ ν°(r₀ ≥ (1+M)^(−1/2)).
- Boost averages of ν are again normalised states for the same rule. Theorems 1 and A finish it.
- The ergodic step works for real λ, and for R that doesn't contain 0.

### Theorem 4

I re-derived each number my own way ([referee-1-numbers.txt](referee-1-numbers.txt)).

| Quantity | Paper | Mine |
| --- | --- | --- |
| Second moment | 5.13 | 5.1302 |
| Retraced walks | 55.3 | 55.27 |
| Two below, two above | 148.8 | 148.83 (random sampling 147.7) |
| One lowest, one highest | 74.4 | 74.42 (random sampling 73.9) |
| Lower and upper, times κT | 0.348, 1.133 | 0.3481, 1.1325 |
| With the published κ | 0.0226, 0.0736 | 0.02262, 0.07358 |
| Wide blobs | 0.0081 T/σ⁴ | 0.00808 T/σ⁴ |

"For every integer T" is right. Each T has its own set of good webs, and countably many can be combined.

### Theorem 5

- The long-wave filter has norm at most 1, and the order of limits (T first, then ε) is right.
- I looked for missed terms of order T⁴. Short links, two adjacent corners close together, and two opposite corners close together all give O(T³) or less.
- Two degrees at nearby points decouple, so case (b) is right.

### Appendix A

- **Step 1.** 8γ = 4(D−2) > D for every D ≥ 3. M₂ ≤ CR², because the rescaled density is at most CR².
- **Lemma.** The bound on f₂ holds for D = 3 and D ≥ 4, also where the space part of z is small. The dual pairs are (4/3, 4), (8/5, 8/3) and (2, 2), and 4/3 and 8/5 are below 2. Both masses equal f₈(0).
- **Overlaps.** Each sliver fixes one null coordinate to within C/R. Together they fix the plane of the two directions, so the volume is C/(ηR²).
- **Step 3.** I re-derived all the exponents. The worst is 8/3 − D.
- **Step 5.** The order R → ∞, b → 0, r → ∞ is allowed, because c₀ depends on neither b nor r.

### Outside citation

I opened [Jin, Kwan and Lichev](https://arxiv.org/abs/2501.12373). Theorem 1.1 covers Hasse diagrams of random points in the unit square, with independence number at most C n ln ln n/ln n. That gives the D = 2 statement for links.

## Did the earlier repairs go in?

| Source | State |
| --- | --- |
| Referee 7 (Theorem A) | In: R large, equal masses in (ii), "a recipe from ω alone", the coin example. The coin remark needs repair 3 |
| Referee 4 | In, except "if the rule is worked out on the region alone" (repair 9) |
| Referee 5 | In: fixed blob, orthonormal basis, average web by web |
| Referee 8 | In: average instead of supremum, blocked pairs, shell width, tail C/M, one *a* for every f, wording on interactions. **Not in:** that most of the noise comes from the points, not the links (repair 2) |
| Referee 3 | In: jointly measurable, "on the patch", "only an existence proof". **Not in:** growth with age in big-bang universes (repair 8) |

## Repairs, most serious first

**1. "Once t passes σ³ most pairs of blobs share one link or none, and nothing averages." FALSE.** The sentence before it says the pairs share about σ⁷/t links. That falls to one at t = σ⁷, not σ³. My count gives 13.8 σ⁷/t for balls of radius σ, so at σ = 3, t = σ³ a pair shares about 1,100 links ([referee-1-blobs.txt](referee-1-blobs.txt)). The slip is in the notes too. What does happen at σ³ is that each *point* of one blob has at most about one link to the other blob, since a point has about σ³/t of them. Replace from "But two blobs" to the end of the paragraph with:

> But two blobs a time t apart along the light cone share only about σ⁷/t links. Once t passes σ³, each point of one blob has at most about one link to the other. The links then behave like separate random events, and their number scatters by about its square root. A blob has about T³/σ³ such partners, and the uncertainty relation with all of them adds up.

**2. Remark (iv): "Averaging the rule over many webs isn't covered". FALSE as written.** Take Δ(x,y) = ±κe^(−V) on the points of the web. It's real, antisymmetric, covariant and zero unless timelike. So it's a rule by the paper's own definition, and Theorems 2 and 3 cover it. Referee 8's prediction gives it 86 to 88% of the links' noise. Replace with:

> (iv) *The links aren't essential.* Put the average of the link rule, ±κe^(−V), on the points of one web. That's a rule too, so Theorems 2 and 3 hold for it, and in our runs it makes nearly as much noise as the links. So most of the noise comes from the scatter of the points. What isn't covered is a field on smooth spacetime, with no web left.

Add to Table 3's caption: "The averaged rule on the same points gives between 0.83 and 0.95 of the measured values."

**3. Remark (i), coins.** It reads as if the headline fails without this assumption. It doesn't. Theorem 1 and Lemma 1 still apply with the coins counted as part of the web. So no homogeneous state is finite at *every* point. Only "almost every point is loud" fails. Replace the last sentence with:

> This is relativistic in law. Points marked 0 can stay quiet, so Theorem A and the "almost every point" in Theorem 3 fail. There's still no homogeneous state that's finite at every point, by Theorem 1.

**4. Two more false statements.**

(a) "Some state can be quiet in any place or list of places you choose." The list of all blobs in a long slab is a list, and Theorem 5 applies to it. Proposition 6 only reaches ½|iΔ_E| + δ. Replace with:

> For any one blob, some state makes it as quiet as you like. For any finite list, some state brings the noise down to what the list's own commutators demand.

Later, "Δ_E depends only on the points in and between the supports" holds for links, not for every rule in Proposition 6. Start it "For the link rule,". Then change "the noise in Theorem 5 can always be moved elsewhere" to "can always be moved away from any one blob".

(b) The square lattice. The paper's link needs a *timelike* pair. Then each lattice point has one future link if "in between" includes null relations, and endlessly many if it doesn't. "Three" counts null pairs as related. Replace with: "if null pairs count as related, each of its points has three links to the future".

**5. Table 3's caption: "about 0.015 T/σ⁴ for large T".** That's the value for a *slab*. The table is for *diamonds*. A reader who tests it gets 0.33 at T = 22.2, where the table says 0.103. For a diamond the same count tends to about 0.005 T/σ⁴ (mine, from the mean number of links, 0.64 T² against 5.13 T²). The table's own ratios are 0.0040, 0.0044 and 0.0046. Replace with:

> The prediction treats the links as a random matrix. It isn't proved, and it has no free number. In these diamonds it's still climbing towards about 0.005 T/σ⁴. In a slab, the case of Theorem 5, it's about 0.015 T/σ⁴ for large T.

**6. Appendix B, "Claim: ε_f → 0 for each bounded f".** The proof needs Δ̄f(y) and Δ_s f(y) to have the same limit at almost every y. That's clear for continuous f. For a merely bounded f it needs another argument, which isn't given. Continuous f is all the proof uses, as the sup-norm closure of the C¹ balls holds only continuous functions. Replace with "for each continuous f of compact support K". Also:

- Say "for real f" at "Its value at f is".
- Take s = min(1, ρ^(−1/8)), as the bounds assume s ≤ 1 and the theorem is for every ρ.
- Replace "e^(−ρV) ≤ CZ^(−cρ)" by "V ≥ 2 ln Z for large Z, so e^(−ρV) ≤ Z^(−2ρ) there". Then the tail bound is clearly uniform for ρ ≥ 1.

**7. Title, abstract and Table 1.**

- *Title.* The web in the expanding patch is endless and random too, and Theorem 7 gives it a finite state. Use "**An endless flat random web has no quiet state**".
- *Abstract, (3).* "Also grows in proportion to the duration in every state" isn't proved. Some states grow faster. It's also only for the link rule. Use: "(3) For the same rule, averaging over a smooth blob of any fixed size doesn't cure this: in every state the variance of the blob, averaged over its position, also grows at least in proportion to the duration."
- *Table 1.* Theorem 4: "in every state that average grows at least in proportion to the duration, and the least possible one grows just like that". Theorem 5: "so does the variance of a smooth blob, averaged over position".

**8. "What it means" goes past de Sitter space.** "The natural home for the theory is a universe that expands" rests on one expanding universe and one rule. The notes also show that after a big bang, if expansion slows and space flattens, finite states exist but their noise must grow with age. Replace the last sentence of the first paragraph with:

> On this evidence the theory is more at home in a universe that has a beginning, or that expands as de Sitter space does. A beginning alone keeps the noise finite but doesn't stop it growing.

In the last paragraph write "fast enough expansion, or a beginning, is what cuts it off". In the first paragraph, "its answers for ⟨φ²⟩" should be "its average answers for ⟨φ²⟩".

**9. Small gaps in statements.**

- *Theorem 3.* Add: "The rule is worked out on the whole web. If it's worked out on the region's own points, take the link rule and a region such as a diamond, which holds everything between its points. Then the two agree."
- *Theorem 3, proof.* Say how the state is chosen: "take the first set of points that attains q_M, and on it the state with the least sum of |W(x,y)|²". The least one is unique, so the choice is measurable and covariant.
- *Lemma 1.* Say "with ω a Poisson sprinkling".
- *Theorem 1, step 1.* ℋ and s depend on (ω,k,a), not on ω alone. Say "for each (ω,k,a)".

**10. Theorem 5, loops.** α′ changes sign, so an upper bound on the number of loops isn't enough. The count must have the *same limit* for every offset. It does. Add after "don't matter at scale T": "The count tends to the same limit for every choice of offsets, since overlaps and blocked links vanish. So the weights can be summed first."

**11. Notation.** κ is both the link strength and the normalised kernel. Rename the kernel, say to N.

## Is anything else too strong?

- The status box, "Known", "Ours" and "What Theorem 5 doesn't say" are fair, apart from repair 4(a).
- The first two results in the abstract match the theorems.
- The paper doesn't claim a breakthrough, and it isn't one. It's a clean no-go result that people who work on fields on causal sets could use.

## What I didn't check

The literature beyond the one paper above, the quotations, the √T and √(ln T) rates for D = 3 and 2 (I read that proof but didn't redo it), and the simulations themselves. I compared the tables with the stored output and didn't rerun the code.

Code: [referee-1-numbers.py](referee-1-numbers.py), [referee-1-blobs.py](referee-1-blobs.py).
