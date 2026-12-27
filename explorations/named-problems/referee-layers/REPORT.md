# Referee report: Q0059, layered causal sets

26 December 2026. One fresh AI agent, told to break the claims. Phase 1 (`PHASE1.md`) was written before opening `q0059/`.
No specialist has checked this. I checked the written proofs of Theorems 1 and 2 and the two-layer proposition.
I did not check the "fixed a = c, b → ∞" proposition (a sketch by its own account), the natural-labelling run, or the 1:2:1 table.

## Verdicts

| Claim | Verdict |
| --- | --- |
| 1. Two layers, each causal set once: rate ¼ log max(g₂,g₃), at least ¼ log 1.2148 | **SURVIVES**. One missing line in the tie case, which I can fill |
| 2. Labelled two-layer sum is only e^{O(n)} | **SURVIVES**. The excluded points aren't needed |
| 3. Three layers, full 4D action, W = [b!/(s!)^c] z^b h(s)^{ac}(1+o(1)) | **SURVIVES** |
| 4. 1/\|Aut\| weighting keeps claim 3's growth | **SURVIVES** (immediate) |
| "Contradicts the published papers" | **SURVIVES WITH CHANGE**: narrower than the solver's section 6 says. See below |
| Prior art as listed | **SURVIVES WITH CHANGE**: one closely related preprint is missing |

None of this meets the bar for a real step forward in physics.

## Claim 1

I had the same proof before reading theirs, so agreement on the method is not fully independent. The numbers are.

- Steps 1 to 5 are right. H_n = V_n − V_{n−1}. Each pair of elements contributes g_lcm. y runs over [1,2], and 2y³ − 3y − 2 = 0 at y = 1.4757. G is at least 1.21478, against 2^{1/4} = 1.18921 for r ≥ 4.
- Step 6, away from the tie: right. The recurrence gives a_R(k−1) ≤ k·a_R(k), and the loss ρ^{(μk+νm)/2} beats n^{μ+ν}.
- **Step 6, at the tie g₂ = g₃: incomplete.** The line is: "If not, some side has at least of order n elements in cycles of length 1 or 2 where the main term has 3-cycles." Those elements could be in cycles of length 4 or more, whose weights are larger, not smaller.
  *Repair:* remove lengths of 4 or more first. Each such element has lcm ≥ 4 with everything on the other side, so it loses ρ^{k}, against a gain of at most n. Then only lengths 1, 2, 3 remain and the sentence is true. This affects two values of β only.
- Step 7 is right, including parity. The theta sum can vanish only if a power of A equals −1. |A| > 1 forces that power to be 0, where the factor is 2.
- Steps 5 and 7 should say that sizes with neither m nor k divisible by R have no p = 0 or q = 0 terms, and are small compared with neighbouring sizes. This is wording, not a gap.

Checks: exact H_n matches brute force for n ≤ 5. Exact H_n to n = 41 over the leading term is 0.996 at β = π/2, and 1.03 (n = 40) and 0.81 (n = 41) at β = 1.3, where the reduced model reaches 1.00 by n = 300.
For R = 3 it still swings between about 0.4 and 1.9 in size, with a wandering phase. In a reduced model (cycle lengths 1 and R only) it reaches 0.99 to 1.03 by n = 12,000 at β = 1.1.
So for R = 3 the limit rests on the proof, not on data. At n = 41, n⁻² log|H_n| is still well below its limit everywhere.

## Claim 2

|labelled sum| ≤ 3^n whenever |1+z| ≤ 1, in one line. That includes β = π/2 and both ends. The solver's sharper proposition is also right; its remainder bound needs a constant |w|^{−M²}, which is harmless.
"e^{O(n)}" is an upper bound only. The matching lower bound needs z ≠ −1.

## Claim 3

I went through the lemma line by line, looking first where the solver said to look.

- D(B) ≤ σ + D(B∖y) and D(B) ≤ γX + D(B'): both true. The second works because rows outside B_y never touch y. Tested on 24,000 random patterns, no failure.
- Induction order: P1 at c uses only c−1. P0 at c uses P0 and P1 at c−1, plus b−1 for empty rows. Not circular.
- P1: the first term is O(1/s) of the target. The second is C''/C', using |T| ≤ 2, which is right because o_y ≥ 1. C' is fixed before s, so the order of constants is fine.
- P0, T avoiding wrong middles: exact cancellation is kept, as it must be. Bounding term by term would fail.
- P0, T hitting a wrong middle: every wrong middle below which y lies has another bottom, so an offset really is created. X(1+u)²e^{−μu+γX} is at most C·min(X,s)·s². Dividing by λ ~ s³ and multiplying by κ' = C'/s gives C·min(X,s)/s². Correct.
- The gain c·min(X/s,1) beats all of these for s ≥ s0(β), and s0 does not depend on b or c. This uniformity is the crux, and it holds.
- Final count: c^b/N* ≤ (C√s)^c and the bracketed sum are both right. K of order s² log s is enough.
- Strict layers and all three choices of f(0): fine, since |f(0)| ≤ 1.
- The ends |1+z| = 1 are fine: w^u stays bounded while h grows like u³.

Checks (mine): W summed over *all* graphs at c = 2, s = 8 tends to the formula for five couplings and three conventions, equal to three decimals by a = 800.
P0 held in every random test for c ≤ 4 and s = 12 to 48. The constant C' that P1 needs settles near 3.9 as s grows, which is what κ' = C'/s predicts.
Small s fails, as the solver says: at β = 1.7, c = 3, s = 8 the unequal grouping (3,10,11) beats (8,8,8) by 1.28.

**z⁸ ≠ 1.** The proof needs it. The result may not: at β = 3π/8 and π/2 the equal grouping still won my c = 2 scan for s = 4 to 16 under all three conventions. NUMERICAL only.

**Scope to keep in every summary.** Fixed layer sizes, a huge top layer, and s0, K0 not computed. It says nothing about 1:2:1, and nothing about the total over all shapes, where phases could still cancel.

## Do the claims contradict the papers?

Sources opened 26 December 2026.

| Paper | What it says | Contradicted? |
| --- | --- | --- |
| 1709.00064 | "we shall simply sum over causal sets"; a symmetry weight "will not affect our conclusions" | Yes, by claim 1, if each causal set counts once. But only where they claim suppression. They say that when tan β < 0 the remaining pieces "are *not* suppressed", so they claim nothing for π/2 < β < 2π/3. They also flag labelled/unlabelled "subtleties … that require careful attention" |
| 2209.00327 | KR orders "are superexponentially suppressed" | No. Claim 3's shapes aren't KR orders. 1:2:1 stays open |
| 2311.18238 | "a typical K-layered causal set reduces to the simple link action"; results "also hold for unlabelled causal sets"; three-layer sets are suppressed "except possibly a set of measure zero" | The typical-set theorem stands, in both counts. Claim 1 breaks the *further* step from labelled to unlabelled for the two-layer path sum. Claim 3 falls inside their own caveat: its lower linking fraction is 1/c → 0, and they say of sparse layered sets that "our analysis does not apply" |
| 2405.14059 | Z[two-layer] "∼ e^{−bn²}", b > 0 "as long as" ℓ ≳ 1.136 ℓp | Yes, as an absolute size. The labelled failure was already known. Claim 1 adds growth for the each-once count, though the paper never says which count it uses |

**Changes the solver's report should make**
1. Section 3 calls π/3 < β < 2π/3 "the first window". The papers' stated sufficient condition, tan β > 1.759, covers only 1.054 < β < π/2. Say that the rest is the solver's window, not theirs. (The later papers' wording "whenever ℓ > ℓ0" does sweep it in.)
2. Section 6 marks "our results also hold for unlabelled causal sets" FALSE. Limit that to the two-layer path sum. For the paper's own theorem, about typical sets, the n! argument is fine.

## Who got there first

- **zenodo.24751936** (Anonymous, 2 December): has claim 2, the claim 1 rate at β = π/2 only, and growth for infinitely many n on a positive-measure set of couplings. Its Conjecture 7 is exactly the open part of claim 1. It does not have claim 1.
- **zenodo.23128024** (Kaneko, 7 October): Theorem 2 has the same mechanism and the same product formula for the full action, but with a bottom layer of *fixed* size and top layer at least Am ln m. For proportional layers it says "we have no such argument for the full class". It does not have claim 3, but claim 3 is a direct extension of it and should say so first.
- **Missing from the solver's report: He, 10 December 2026, zenodo.25042708**, "A phase-sensitive failure of leading-entropy estimates for three-layer causal orders". Zenodo deleted the record on 18 December (its tombstone says "User was blocked", reason "spam"); the abstract survives at DataCite under 10.5281/zenodo.25042706. It claims that for 1:2:1, labelled, full 4D action, the limsup rate is at least −g on a positive-measure set of couplings near z = −1, while the published rate is below −2g. That is a failure of the published rate, not growth, so it doesn't have claim 3. I couldn't open the full text. It should be cited with that caveat.
- Rozhkov (24890587), Vi (25191827) and the two Canli READMEs I read don't have claims 1 or 3.

We found no earlier example of claim 1 for every coupling, or of claim 3 for proportional layers. Searched 26 December 2026: arXiv, Zenodo, DataCite titles, GitHub and the web, for layered/bilayer/three-layer causal set sums, Benincasa–Dowker, Kleitman–Rothschild and isomorphism classes. Two GitHub searches were rate-limited or returned little, and there was no citation index, so this is not exhaustive.

## Would anyone working on causal sets change anything?

A little, mostly in how things are stated.
- Claim 1 shows that the choice of counting decides the sign of the n² rate for two layers. Someone writing a path sum should now state the counting and not pass from labelled to unlabelled by the n! argument. The December preprint already made that point at one coupling and on a set of others; claim 1 makes it hold everywhere in the window.
- Claim 3 shows that "typical sets have the link action" can't by itself bound a full three-layer sum. Kaneko made that point for a thin bottom layer. Its shapes are very lopsided, and the authors had set such sparse sets aside.
- Neither changes the case people care about most, 1:2:1 or the sum over everything. A proof either way there would change what people do.

## What I would still want

1. A second fresh referee for the tie-case repair. I wrote it, so nobody has checked it.
2. An explicit s0 and K0 for one coupling, so claim 3 has an actual number for κ.
3. The total over all three-layer shapes at one coupling.

## Files

`PHASE1.md`; `p1_bilayer.py`, `p1_threelayer.py`, `p1_more.py`, `p1_climb.py` (before opening the solver's work); `p2_checks.py`, `p2_checks.out`, `p1_climb_core.py` (tests of the lemma).
