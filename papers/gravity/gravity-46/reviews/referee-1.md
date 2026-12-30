# Referee 1 on Gravity 46

30 December 2026. Claude, a fresh agent. I read the paper alone and reached my verdict before looking at the project's notes, and then opened only PRIOR-WORK.md, plus search hits in the others. Code: `ref_*.py`. Output: `ref_results.txt`.

## Verdict

**The theorems are right. Publish after the fixes below.** I checked every line of Lemmas 1 and 2, Theorems 1 to 3 and the corollaries, and found no wrong step. One proof has a gap, which I close (fix 1). The other serious problems are what "no CTCs" means in the 2017 conjecture (fix 2), an unsafe recipe (fix 3), and missing work by Lucietti's group (fix 4).

## The four unchecked parts

| Part | Finding |
|---|---|
| Theorem 3, e=(0,1) in 5D | **Correct.** S¹¹ near x_a has no term from centre a, and the other centres carry all the D6 charge. It holds with several such centres, and for (w,w)>0. Numerically, 1,613 positive cases, all causal with S¹¹>0, and 7,473 indefinite, all irregular |
| Lemma 2 under (N) | **Correct for every Q**, including (w,w)>0. I integrated identity (5) for two centres, signatures (2,2) to (2,5), three planes Q each: relative errors below 2×10⁻¹³ |
| Corollary 3 | **Correct.** Bounded h and d/r→0 are what's needed. Numerically thin: in 3,689 scaling families of three black holes only 9 had 𝓜>0, and none of those broke the inequality. In 3,650 of the others the inequality failed or the total charge wasn't a BPS black hole's |
| "Closed timelike only" | **True, but incomplete.** See fix 1 |

## Required

**1. Borderline case (section 7).** Step 1 of Theorem 2 uses the 4D metric, which is undefined where I4=0, and so does the lift in the "only if" proof. The paper only says Lemma 2 "still gives 𝓜≥0". Replace "So H₊ is still invertible there … I4(p₀)>0" and the bold sentence with:

> So H₊ is still invertible there. Step 1 of Theorem 2 needs a new lift, as the 4D metric is undefined at p₀. Suppose a loop avoiding the centres had ∮F<0. Put ṫ=F+ε with ∮ṫ=0, so τ:=ṫ+ω·ẋ=√I4|ẋ|+ε. Let m=μV², which is finite where V=0, and choose ψ̇+a·ẋ=mτ/(I4+δ) with 0<δ<2ε²/max|ẋ|². As m²=(ZV)³−I4V²,
> ds²/dλ² = −τ²/(ZV)²·[m²(I4+2δ)/(I4+δ)²+V²]+ZV|ẋ|² ≤ −ZV[τ²(I4+2δ)/(I4+δ)²−|ẋ|²] < 0,
> because τ²(I4+2δ) ≥ (I4|ẋ|²+ε²)(I4+2δ) > |ẋ|²(I4+δ)². Closing ψ as before gives a closed timelike curve. So f exists. Step 2 holds for S≥0 by continuity, Lemma 2 gives 𝓜≥0, and Theorem 1 gives I4(p₀)>0.

Then change "no closed causal curves" to "no closed timelike curves" in the second bullet of Corollary 2. I checked the lift at 2×10⁷ random points. This text is mine, so someone else should read it.

**2. Say what "CTC" means in the conjecture.** The 2017 paper (§3.2) says the problem "is translated to the positivity of a function, the quartic invariant", I4≥0, and leaves out ω. In that sense the "only if" half is the paper's own open conjecture (I4>0 alone). A specialist will object at once. Add after Corollary 2, and shorten into the abstract and README:

> Avila, Ramírez and Ruipérez test for CTCs by I4≥0, without ω. We prove the conjecture for closed timelike curves in the literal sense. Whether I4≥0 alone forces 𝓜²>0 is still open for three or more centres.

**3. The recipe can pass a bad solution.** It never tells the user to check T(Γ_a,Γ_a)≥0. Take h=1−s₂ and one charge with rows (0,1), (1,0), (−3,0), (0,3). Denef's equation holds and 𝓜=2·𝟙, but T(Γ,Γ)=−3·𝟙 and S=0 at r=1. Replace "Check that Denef's equations hold for your positions" with:

> Check that Denef's equations hold, that each T(Γ_a,Γ_a) has no negative eigenvalue, and that h is of one of the two kinds in section 2.

Add "each T(Γ_a,Γ_a)≥0 and h of either kind" to Theorem 1, to "(i) by itself implies" in the Summary, and in words to the abstract and README.

**4. Missing: Lucietti's group asked for this, with horizons.** Breunhölder and Lucietti (1712.07092, §6) call it "an important technical problem which we were unable to solve" whether their parameter constraints suffice "for smoothness and stably causality everywhere". Katona and Lucietti (2206.11782, Discussion) say it "would significantly advance our understanding" to have "an equivalent condition … on the parameters of harmonic functions". The paper cites only their appendix. Quote both in section 1, and add to section 7:

> **Corollary (5D, horizons allowed).** Take 5D infinity, any centres with T(Γ_a,Γ_a)≥0, and Denef's equations. If 𝓜≥0, then Z_IV>0 and −g^tt>0 away from the centres. Conversely, if Z_IV>0 and −g^tt>0 there and (N) holds, then 𝓜≥0.
> *Proof.* The first part is the "if" proof of Corollary 2 up to (7). For the second, (7) gives I4>|ω|², so S>0, and Lemma 2 with f=0 gives 𝓜≥0. ∎

In minimal supergravity Z_IV=K²+HL, so these are their two conditions. Say that the matrix uses the positions too, and doesn't show that their constraints suffice. I ran it on their nine tabulated black holes (all positive, all causal where sampled) and 12,852 random ones (1,937 positive, no mismatches).

**5. Abstract, entropy.** "When centres can be brought together" drops the key hypothesis. Write "When centres can be brought together through causal solutions".

**6. Kang's dates.** Zenodo shows four versions, the first on 24 December. "Three days before" is only the latest. Find which version first has the ω bound, and date the credit from that. I read only the record, not the PDFs.

**7. Update section 12, README and the "Nobody has checked" remarks** to say what this report checked: the four parts above, by the same AI model family.

## Optional

1. **Weaken (N) to "w_a and y_a=H_aê_a are linearly independent", for every Q.** Proof: S>0 near x_a gives (y,y)≥0, and (w,y)=0. So if (αw+βy)₊=0, then −|(αw+βy)₋|²=α²(w,w)+β²(y,y)≥0. The vector vanishes and α=β=0. That's all step (d) uses, so it can replace the "generic Q" remark in section 10. The identity held to 2×10⁻¹³ in three cases with (y,y)=0.
2. (N) isn't needed for (i)⇒(ii): Theorem 3's proof derives it. So a zero eigenvalue beyond the trivial ones means 𝓜 also has a negative one. Say so in the recipe.
3. Denef and Moore also require the moduli to stay physical. Add: "As Im z_I=√I4/S¹¹ in the frame of x_I, and I4>0, each Im z_I stays positive."
4. List as not covered: AdS₃×S² (de Boer et al.'s setting) and h=0. Section 8 uses 𝓜 at h=0, outside Theorem 2. Say directly that Gaasbeek's H vanishes somewhere.
5. Any positive total D6 charge works in the 5D case, not only 1.

## Quotes and the rest

I checked quotes against arXiv sources for Denef–Moore, Manschot–Pioline–Sen, the 2017 paper, Rawash–Turton, Sen, de Boer et al., Warner, Gaasbeek, Bena–Warner and Katona–Lucietti. All are accurate and fairly used, apart from the omissions in fixes 2 and 4. The recipe, typed from the paper alone, reproduces the example's matrix, eigenvalues and bound. The conventions (the factor 2, curl ω and I4) agree. `check.py` runs clean.
