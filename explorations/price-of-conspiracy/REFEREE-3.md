# Referee 3: independent settings (sections 8 and 9)

Written by AI on 26 December 2026 by an agent new to this work. No specialist has checked it. I read sections 0-2, 4, 8 and 9 of `PROOF.md`, wrote my own code in `referee-3/`, and only opened the authors' scripts after reaching a verdict. I haven't read the other referee reports.

## Verdicts

| Statement | Verdict |
|---|---|
| Theorem I, E ≤ ½ min(S(A), S(B)) | **Holds.** |
| Theorem I, E ≤ ½ E_x χ_x | **True, but one sentence of the proof breaks it.** Delete that sentence (error 1). |
| Direct proof for maximally entangled states | **Holds.** |
| Theorem J part 1, perfect quantum play | **Holds.** Proof rederived, and simulated for q = 2, 4, 8. |
| Theorem J part 2, classical bound | **Holds.** |
| Small cases 8/9, 20/25, 52/81, 0.1065 | **Correct.** 52/81 isn't tight: the exact value is 46/81 (computer proof). |
| Corollary, between S/6 and S/2 | **Holds.** |
| Closing remark, "what's missing is a better classical bound, or a better game" | **Misleading.** For even k, this game can never give more than n/4 bits, which is a quarter of S. Proof below. |

## Errors and fixes

**1. Section 8, first sentence of the proof. Moderate, easy to fix.** "We may split each measurement into rank-one pieces, because forgetting the extra detail can't raise the evidence." That's true of the evidence, but splitting Alice's measurement can raise χ_x. So the argument as written bounds E by half the χ of the *split* measurements, not the χ_x in the statement. Example: if Alice's measurement has one outcome, χ_x = 0, but splitting it gives χ_x > 0.
*Fix:* delete the sentence. Nothing in the main proof uses rank one, on either side. Put it in the direct proof instead, which does use it (β_a must be pure), and where it's harmless because the bound there is log d.

**2. Section 9, last paragraph. Moderate, since it points later work the wrong way.** For even k no classical bound can lift Q(q) above S/4, so reaching S/2 needs a different game. Suggested text: "For even k the classical value is at least 2^{-n/4}, so this game's own exponent lies between 1/6 and 1/4. Getting past S/4 needs another game."

**3. Section 9, small cases. Minor, improvements.**
- Six pairs: "the best we found is 46/81" can become "exactly 46/81, by exhaustive computer search". That's 0.1360 bits per pair, not 0.1065.
- Without any search, the known Zarankiewicz numbers beat the counting bound. OEIS [A001198](https://oeis.org/A001198) gives at most 49 good pairs for N = 9 (0.1208 bits per pair) and at most 138 for N = 17. So eight pairs lie between 136/289 and 138/289, at least 0.1333 bits per pair. I read those numbers from OEIS and didn't recompute them, though my search does confirm that 50 is impossible in this game at N = 9.

**4. Section 8, recovery map. Minor, wording.** Say two things. When p(c) = 0, τ_c is undefined, but that c never occurs. And Bob's setting y0 may be any measurement, not just a projective one.

**5. `README.md`.** It still says "Independent settings are open" and "we only have the upper bound". Those lines are out of date.

## Theorem I: what I checked

- **The source.** I opened the LaTeX of [1604.03023](https://arxiv.org/abs/1604.03023). Corollary 4.2 needs ρ ≪ σ, tr ρ = 1 and a trace-preserving completely positive map. The map is the rotated Petz map, and it depends only on σ and 𝒩. D_M is a supremum over all measurements, so it covers y. All the conditions hold: p(a)β_a ≤ ρ_B gives the support condition, and measuring then recording is trace preserving.
- **When 𝒩(ρ_B) isn't full rank.** Here τ_c works out as an average over t of ρ_B^{(1+it)/2} M_c ρ_B^{(1-it)/2} / p(c), because the phases on the classical side cancel. Its trace is exactly 1 whenever p(c) > 0, and 𝒩β_a only has weight on those c. So nothing unnormalised is ever used.
- **The second model.** It's local, Alice's marginal is exactly right, and Bob's state given a is ℛ𝒩(β_a). So the cost is Σ p(a) D(y on β_a ‖ y on ℛ𝒩β_a), as stated.
- **Averaging.** Product μ is used in exactly one place: the average of I_{x,y0} over μ_A × μ_B equals the average of I_xy. Then min(Ī, χ̄ - Ī) ≤ χ̄/2. The step to S(A) by swapping the players is fine.
- **Price.** Theorem A turns this into the statement about conspiracies directly.
- **Numbers.** `recovery.py` ran 500 random cases: mixed and pure states up to 4×4, general measurements, marginals without full rank, outcomes of zero probability and random product μ. The cost never exceeded χ_x - I_{x,y0}.
- **Hunt for a violation.** `evidence.py` climbs over states, measurements and product μ, with a certified lower bound on E. Nothing came close to the cap.

| Search | Best E ÷ cap found |
|---|---|
| Qubits, 3 or 4 settings each | 0.11 |
| Qubits, three-outcome measurements | 0.11 |
| Mixed two-qubit states | 0.11 |
| Qutrits | 0.10 |
| Ququarts, started at the magic square | 0.17 |

The ququart searches from random starts never left E = 0, so that row only covers the neighbourhood of the magic square. The cap also fits the known values: magic square 0.170 against a cap of 1, uniform CHSH 0.046 against 0.5, and Q(8) 0.816 against 3.

## Theorem J: what I checked

- **Algebra.** a·b = 0, so T is real, symmetric and squares to 1. T(cu,w) = T(u,cw). For fixed u the sign Tr(u1u2w1w2) makes A_u additive, and for fixed w the operators need no sign. The last step, using Tr(z²) = Tr(z), gives the rule. All correct.
- **Representatives don't matter.** Scaling u by s scales the right side by s, and α → sα absorbs it with β unchanged. The same goes for w. `PROOF.md` should say this in a line.
- **Simulation.** `quantum.py` builds the projectors for q = 2 and 4 from the matrices, for every pair of nonzero vectors: the losing probability is 0, and the outcomes share exactly 1 and 2 bits. Stim sampling for q = 2, 4 and 8 over every pair of questions had no loss in 2,415 rounds.
- **3×3 blocks.** The argument uses only that three distinct points are pairwise independent vectors, so the point at infinity needs no special care. Characteristic 2 is used correctly.
- **Counting.** The convexity step and the constants are right. The bound says nothing for q = 2 and 4, where it's above 1.
- **Evidence equals log(1/ω) here**, where ω is the classical value. The game's symmetries act transitively on question pairs, and the shifts α_u += Mᵀu, β_w += Mw act transitively on winning answers. So averaging a best classical strategy gives p_L ≥ ω p everywhere. This means every classical strategy caps the game's evidence.

### The exact value for six pairs is 46/81

PROVED BY COMPUTER, with one program. `exact8.cpp` fixes the α's row by row. Each column then scores the greatest number of rows that one β can satisfy. The best j rows of a strategy with 47 wins must score at least 47j/9, and the symmetry group (order 1,512) lets us fix the row order. No strategy reaches 47, and 46 is reached. A second run with weaker pruning, which doesn't use the row-order symmetry beyond pairs, agrees. It's the same program, so a separate check would still be worth having.

### A classical strategy worth 2^{-n/4} when k is even

**Claim.** *If q = r² (so n = 2k is a multiple of 4), the classical value of Q(q) is at least (r+1)/(q+1) > 2^{-n/4}.*

**Proof.** Let L = F_{q²}, seen as K². Every projective point has exactly one representative of norm 1, so take u, w in the group U of norm-1 elements, which has q+1 members. The norm is a quadratic form e u1² + b u1u2 + d u2² with b ≠ 0. Taking roots, √b √(u1u2) = 1 + ℓ(u) with ℓ linear over K. So b√(u1u2w1w2) = 1 + ℓ(u) + ℓ(w) + ℓ(u)ℓ(w). Multiply the rule by b. The last three terms are each linear in u or in w once the other is fixed, so α and β can absorb them. The rule becomes: (a K-linear form in w chosen by Alice) + (a K-linear form in u chosen by Bob) = 1.

Fix c in L. Alice uses w → Tr_{L/K}(c u^{-r} w) and Bob uses u → Tr_{L/K}(c^r w^r u). Put y = u^{-r}w. Since u^{r²} = u^q = u^{-1}, we get y^r = u w^r. So the sum is Tr_{L/K}(cy + (cy)^r) = Tr_{L/F_r}(cy). For fixed u, y runs once over U as w does. Averaged over all c in L, the number of y with Tr_{L/F_r}(cy) = 1 is (q+1)/r > r. So some c gives at least r+1 good questions in every row. ∎

`subfield.py` checks this against the original rule. It does better than the guarantee:

| q | Wins | Value | 2^{-n/4} |
|---|---|---|---|
| 4 | 20/25 (optimal) | 0.800 | 0.500 |
| 16 | 136/289 (at most 2 short of optimal) | 0.471 | 0.250 |
| 64 | 910/4225 | 0.215 | 0.125 |
| 256 | 6168/66049 | 0.093 | 0.063 |

**Is 1/3 tight?** I couldn't show it. That would need about q^{2/3} good questions per row. I tried strategies with the same cyclic symmetry for q up to 1,024, including q = 8, 64 and 512, where a cube-root subfield might have helped. The best had between 0.7√q and 2√q per row, with nothing on the q^{2/3} scale. For odd k, plain search reached 320/1089 at q = 32, above the authors' 294/1089. I have no proof of a lower bound like 2^{-n/4} for odd k.

**Is there an easy better bound?** I don't see one. Matrices with no 3×3 block can have on the order of N^{5/3} entries, so any improvement must use more of the algebra than the 3×3 fact. The numbers suggest, but don't prove, that the true exponent is nearer 1/4 than 1/6 (CONJECTURE).

## Corollary: what I checked

Concentration happens before the settings are looked at, so it doesn't disturb the product distribution. Both players get the same type and the same block, and the leftover is at most 2^{-δN}. With winning chance w → 1, E ≥ w log(1/ω) - 1 with log(1/ω) = D_N/6 - O(1), so the lower limit is at least (S-2δ)/6 for every δ. An odd D_N wastes one pair. The upper bound is Theorem I with S(ψ^{⊗N}) = NS.

## What I didn't check

- The proof of Corollary 4.2 in 1604.03023, beyond reading its statement and derivation.
- Sections 3, 5, 6 and 7, and the rest of section 4.
- Whether anyone has published these results. I did no literature search, including for the 2^{-n/4} strategy and the Zarankiewicz link.
- States larger than 4×4 in the hunt for a violation, and any ququart states far from the magic square.
