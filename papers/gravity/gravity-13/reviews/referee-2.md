# Referee report 2: summary, Sections 2 and 6 to 8, Appendices D and E

Read cold on 27 December 2026 from `noise.tex`. An AI agent wrote this report. It isn't a specialist's check. I read nothing else in the repo on this topic. I opened one outside source, arXiv:2604.24812, to check its equation 46.

## Overall

No theorem in this half is false. The proof of Theorem 6(b), which is the riskiest part, survives. It has one wrong range for a constant (it needs δ < 1/5, not δ < 1/4), and that's easy to mend. One claim in Section 7 is false as worded: "A potential strong enough to bind anything has S > 1". It fails for wells narrower than about ℓ, and its proof uses an equality that is really a strict inequality. I give a full replacement below. The summary claims a little more than the theorems in four places.

## Verdicts

| Item | Verdict |
|---|---|
| Section 2, formulas (1) to (3) | CORRECT |
| Proposition 5 | CORRECT |
| Lemma B1 (as used in Appendix D) | CORRECT |
| Lemma B2 (as used in Appendix D) | CORRECT |
| Theorem 6(a) | CORRECT |
| Theorem 6(b) | CORRECT AFTER A SMALL FIX (range of δ) |
| Theorem 7 | CORRECT AFTER A SMALL FIX (say which U) |
| Theorem 8 | CORRECT AFTER A SMALL FIX (factor ρ; limit the sentence after it) |
| Theorem 9(a) | CORRECT |
| Theorem 9(b) | CORRECT |
| D = 4 numbers after Theorem 9: bounds on S and Q | CORRECT |
| D = 4: "a potential strong enough to bind has S > 1" | FALSE as worded; repaired below |

## What I proved or checked line by line

### Theorem 6(a), D1
- The (0, x) entry has no constant term, because x ≠ 0. So F₀ plays no part and |F(U)(0,x)| ≤ C_ε S_a holds.
- S_a, and so ḡ and M_a, increase when x moves to its future. The bound f(τ) ≤ e^{λτ}λ^D f̂(λ)/C_D follows.
- With aC_Dλ^{-D} = 2^{-D}: ḡ̂ = 1/(2^D − 1), then ḡ ≤ 2^D a e^{λτ}/(2^D − 1) ≤ (4/3)a e^{λτ}, and the transform of ḡ² at 4λ is at most 4a/4^D ≤ a/4. All as stated or better.

### Theorem 6(b), D2
- (cs) is right. The change from (z₁,…,z_n,x) to the steps has unit Jacobian. The n! labelled orderings are disjoint and cancel 1/n!. So the left side is at least ∫(E DⁿF)² over the product of cones, and Cauchy–Schwarz gives Wⁿ⁺¹|a_n|². No density of the sum is needed. For complex F, apply it to the series with coefficients Re F_k and Im F_k (U is real) and add.
- The volume of X_n is at most a constant (depending on E) times n^D.

### D3
- The formula is right if 0 and x both count as stops. Then Φ_n is a sum over compositions of n + 1, and the last stretch is treated like all the others. Each stretch uses its own independent steps, so the average factorises. β_j doesn't depend on which cone comes first, because averages depend only on order and volume, which a reflection preserves.
- The bound on β_j is right, including a last link that lands exactly on the next stop, which is the unit mass in μ_i. That is where 1 + Γ ≤ 2Γ comes from.
- Uniformity in t holds, because K_A is linear in t, and g for the weight tU is bounded on regions of volume at most β.

### D4
- A = A_{r₁} for small w, then for |w| < (1 − 2δ)R/|u|, since (1 − 2δ)(1 + δ) = 1 − δ − 2δ².
- Rouché on |t| = 2/R compares 1 − B with 1 − uwt, whose size there is at least δ. The zero isn't at t = 0, since B(w,0) = 0. So s = 1/τ is analytic.
- The residue at the zero is F(s)·1/(−∂_tB)·1/τ, so Ã − A = −F(s)/(τ∂_tB). The sign and the 1/t factor in (transfer) are right.
- s is one-to-one. Any two points of a ring can be joined inside it by a path at most π/2 times their distance, so a small derivative of s − uw is enough.
- F and its continuation agree on an open part of a connected ring, so F extends to a larger disc.
- **The error.** The two regions overlap only if (1 + δ)/2 < 1 − 2δ, that is δ < 1/5. For δ in [1/5, 1/4) the ring in the third bullet is empty and the argument says nothing.
  **Fix:** replace "Fix δ∈(0,1/4)" by "Fix δ∈(0,1/10)". Nothing else changes, because a single δ is enough.
- **A missing half-sentence at the end.** The limsup needs τ → ∞ on X_n. By the reversed triangle inequality, τ(x) is at least (n + 1) times the shortest step, so a bound that holds only for large τ is enough. Add: "On X_n, τ is also at least a constant times n, so only large τ matters."

### An optional strengthening of Theorem 6(b)
The condition "U ≠ 0 when nothing lies between" can be weakened to the condition of Theorem 2, that Ū isn't zero at every τ.

*Proof.* Ū(V) = e^{-V}Σ c_nVⁿ/n!, where c_n is the mean of U over n sprinkled elements, so Ū is entire in V. Let c_p be the first non-zero coefficient. For small β, Ū has one sign on volumes in [β/2, β] and |Ū| ≥ cβ^p there. For volumes up to β, |Ū| ≤ Cβ^p, so |Ū^{*k}| ≤ C^kβ^{pk+k−1}. Let ū be the average of Ū over S₊. Then β₁(t) = ūt[1 + O(β^{p+1})], uniformly for |t| ≤ 2/R. So β₁(t) = ūt(1 + o(1)). ū is bounded away from 0 for all E at fixed β. Now run D4 with ū in place of u. R/|ū| may be large, but it's bounded once β is fixed. Lemma B2 holds for every b, so taking E large afterwards still makes ε₂ small. The last step needs W((1 − 2δ)ū/R)² > 4, which again holds for large E. ∎

If this is adopted it counts as a new part of the proof, and a fresh referee should read it.

### Theorem 7
- λf(0) ≠ 1 makes 1 − λK invertible and F analytic at 0. It also means s₀ ≠ 0. The diagonal causes no trouble. f(0) = 0 is fine. If f never takes the value 0, there is no finite exception. Every polynomial that isn't constant takes the value 1/λ.
- **Fix:** the statement never says what U is. Write: "Let U be as in Theorem 6 and K = f(U) with f entire and not constant."
- Note the value λ = 1/f(0) is *undefined*, not safe. It can't be a positive mass in the examples, since C > 0.

### Theorem 8
- p^{1−D/2}K_{D/2−1}(pτ) grows at most like e^{|p|τ} times powers on every sheet, with constants that depend on the sheet. In D = 2 (a logarithm) and D = 4 there are infinitely many sheets. In odd D the combination is single-valued. In every case e^{−ρc_Dτ^D} wins, also in D = 2, and the integrand near τ = 0 is integrable. So L̄ is analytic on the whole covering of p ≠ 0. The argument is right.
- **Fix 1:** each matrix product brings a factor ρ, so the average of F(L) has transform F(ρL̄)/ρ, apart from F₀. The statement is right only at ρ = 1. Write "let L̄(p) be ρ times the Laplace transform of its average".
- **Fix 2:** "So no function of the link matrix can both be quiet and have an exact mass shell" is too wide. F(L) is also defined when R = 0, because it's a finite sum, and the theorem excludes that case. Write "So no power series in the link matrix with a non-zero radius of convergence can both be quiet and have an exact mass shell."

### Theorem 9
- (a) Right. The induction holds, φ(0) = 0 because K is strictly retarded, and x itself never enters its own sum.
- (b) Right. Shared elements are ordered in time, blocks use disjoint intervals, dropping the other chain's points lowers n and so raises k_*, and Cauchy–Schwarz then leaves independent links along each chain. The weights |P| and P²/ρ are right. Both sup H ≤ sup h/(1 − S) and the Minkowski step need only the supremum over the later point, which is how S and Q are defined. S + Q < 1 gives Q/(1 − S) < 1. The final sum is sup h²/[(1 − S)² − Q²].
- Clarity: "H = h + h|P|H (as kernels)" is a composition, but H² and P² in the next formula are ordinary squares of values. Say so.

### The false sentence about binding
Text: "The average of the link kernel integrates over time to 1/4πr, and h is at least that average, so S ≥ 1", and in Section 7, "A potential strong enough to bind anything has S > 1."

The average of the link kernel integrates to *strictly less* than 1/4πr. With s = t² − r² and a = πρ/24 the integral is (c/2)∫₀^∞ e^{−as²}(s + r²)^{−1/2}ds < 1/4πr, where c = √ρ/2π√6. The ratio to 1/4πr is 0.67 at r = ℓ, 0.86 at 2ℓ and 0.99 at 10ℓ. For h the ratio is 0.87 at r = ℓ and passes 1 near r = 1.3ℓ.

*Counterexample.* For a well of radius b much less than ℓ that just binds, |P| is about (π²/4)/b². Since ∫h dt stays bounded as r → 0, S is of order b/ℓ, which tends to 0.

*Repair, with proof.* Let w(r) = 4πr∫h dt = 2πc∫₀^∞ e^{−as²/2}(1 + s/r²)^{−1/2}ds. It increases with r, and w(2ℓ) = 1.163 (computed). Suppose |P| ≤ p₀. The part of ∫|P|/4πr from r < 2ℓ is at most 2p₀ℓ². Binding gives sup_x∫|P|/4π|x − y| ≥ 1. So S ≥ 1.163(1 − 2p₀ℓ²), which exceeds 1 if p₀ ≤ 0.07/ℓ². ∎

*Replacement in Section 7:* "Any potential that binds has S > 1, as long as it is nowhere stronger than 0.07/ℓ². If ℓ is the Planck length, that covers any smooth potential met in a laboratory."
*Replacement in Appendix E:* the proof above.

### A closed form for the 0.61
Near p = 0 the averaged link kernel in D = 4 has transform 1/p² + 12cℓ² ln p + const, with c = 1/2π√6. Solving 1 + m²(…) = 0 gives Re p = 3πc m³ℓ² = (√6/4) m³ℓ² = 0.612 m³ℓ². So "about 0.61" can be replaced by the leading value √6/4. My numerical roots give 0.647, 0.626 and 0.613 at mℓ = 0.2, 0.1 and 0.02.

## What I tested numerically (not proofs)

All with my own programs.

| Claim | Paper | Mine |
|---|---|---|
| ρ/C and its square root | 1.1229, 1.0597 | 1.12292, 1.05968 |
| K_m error at mℓ = 0.3 and 1 | 0.009, 0.09 | 0.0085, 0.094 |
| √6/48π² | 0.0052 | 0.00517 |
| S for m_e² in a ball of radius 1 m | 5×10²⁴ | 4.7×10²⁴ (1.2×10²⁴ if 1 m is the diameter) |
| Bound state ω² | 0.247 | 0.2466 |
| Bound state's average alone | near 0.07 | 0.069 |
| Theorem 1 at τ = 24 | 0.00395, 3.91 | 0.003952, 3.9100 |
| Table 1, τ = 230 (6 sprinklings, values from many boosts) | 0.031, 0.019, 1.0×10³ | 0.034, 0.0195, 1.0×10³ |
| Table 1, τ = 490 (3 sprinklings) | 0.038, 0.0099, 1.3×10⁷ | 0.035, 0.0088, 0.9×10⁷ |
| Well, ρ = 1, t near 230 (two runs of 3000 sprinklings) | 12.8 ± 4.4 | 13.9 ± 3.1 and 15.7 ± 3.5 |
| Well, growth rate × ρ | 0.025 (ρ = 1), 0.024 (ρ = 2) | about 0.023 at both |
| Leading-order rate, stops only | half of 0.029 | 0.0148 |
| Leading-order rate, with kernel noise | 0.029 | 0.019, 0.022, 0.0245 at damping 0.04, 0.02, 0.01; the trend points to about 0.03 |

I also ran a toy version of D4 with B = t(w + 0.05w²) + 0.05t²w² and four kinds of F with R = 1: a pole, an algebraic-type singularity, gaps in the series, and coefficients e^{−√k}cos k. The largest |a_n|^{1/n} over n from 280 to 300 was 1.09, 0.94 (still rising), 1.05 and 1.01. That fits the proof's lower bound of about 1. The series with gaps swings, as it should (0.70 near n = 200), because the bound is a limsup.

Equation 46 of arXiv:2604.24812 is as quoted: a massive propagator built from ½e^{γ_E}exp(L) by repeated scattering.

## Overclaims

1. **Summary, item 1 heading.** "Noise always wins if the field steps forward." The paper has its own counterexample: K = C(e^L − 1) with m² = 1.1229ρ is stepped forward and stays quiet. *Replace with:* "For a wide class of rules, noise always wins if the field steps forward."
2. **Summary, item 1.** It leaves out that the average mustn't vanish, and "die off exponentially" doesn't say in what. *Replace with:* "…or die off exponentially with the length of the longest chain in between, or be a sum of the two. Then, unless the average weight is zero, the mean square…"
3. **Summary, item 2.** "grows at a rate close to m³/4ρ" holds only for small m²/ρ. *Add:* "when m² is much smaller than ρ".
4. **Summary, item 3.** "its noise grows exponentially exactly when the series has a finite radius of convergence." R = 0 isn't covered, nor are weights that vanish on links, and the growth is the weaker kind. *Replace with:* "If the response is a power series in one such weight, with a non-zero radius of convergence, its noise outgrows some exponential again and again if that radius is finite, and stays below every exponential if it's infinite. (The weight mustn't vanish when nothing lies between.)"
5. **Summary, opening paragraph.** "There is a way out, at least for a free wave with mass." The average is exact only in D = 2. *Add:* "In 1+1 dimensions this gives exactly the right average, in 3+1 only approximately."
6. **Section 6.** "Order alone isn't the problem. Stepping forward is." Same counterexample as point 1. *Replace with:* "Order alone isn't the problem. Stepping forward with weights like these is."
7. **Section 6.** "So the noise can't grow exponentially, whatever K is." *Add* "as long as it's bounded".
8. **Section 7.** "If P is uniform, Theorems 2 and 7 say that it's unsafe." K here need not be in either class, and Theorem 7 allows one exception. *Replace with:* "If P is uniform, Theorem 2 says that it's unsafe for the kernels it covers, and Theorem 7 says the same with at most one exception."
9. **Section 7 heading.** "A well that binds makes the noise grow." This is one simulated well. *Replace with:* "A well that binds can make the noise grow", and label the first two bullets NUMERICAL.
10. **Section 8.** "The numbers in Table 1 and the binding well come from two programs written separately." The caption of Table 1 says the numbers are from one program and the other gives "the same pattern". *Replace with:* "The numbers in Table 1 and the binding well come from one program. A second, written separately, agrees with the pattern."
11. **Section 8.** "A rule in the class of Section 2 whose mean square stays bounded in long runs would refute Theorem 2." No finite run can do that, because σ has no useful lower bound, and Table 1 itself warns about short runs. *Replace with:* "A rule in the class of Section 2, with an average that isn't zero, whose mean square can be shown to stay bounded would refute Theorem 2."
12. **Section 8.** "Known elementary masses come from a uniform Higgs field." The origin of neutrino masses isn't known. *Replace with* "Most known elementary masses".

## Unclear passages and small points

- Section 7: "If it is confined, two things can be proved." Part (b) doesn't need P to be confined. *Replace with:* "Two things can be proved for other potentials."
- Section 7: "one the size of the electron's mass squared over a metre". *Replace with:* "one equal to the electron's mass squared throughout a ball of radius one metre".
- Section 7 and Theorem 9: "decreasing function k_*" should be "non-increasing", since a bounded kernel may use a constant.
- Theorem 7's proof: say that λ = 1/f(0) is excluded because the rule isn't defined there.
- D2: add "The n! orderings cancel the 1/n!, and the steps are a change of variables with unit Jacobian."
- D3: "from one stop to the next" should add "counting 0 and x as stops".
- D2 and D3: β is a volume here and a proper time in Appendix B, and β_j is a third use. *Replace* the volume by another letter, such as ν.
- D4: "W((1−2δ)u/R)²" is fine, but |u| would match the lines before it.
- F is used for the mean square (Section 2), a general function of the process (3) and the power series (Section 6). Rename the first, for example E φ² throughout.
- Section 6: "The largest error in the second term, compared with m²/8π" could say that this is the size of the term at τ = 0.

## The physics

It's stated fairly on the whole. The paper says it covers flat spacetime, classical fields and mean squares, credits the effect to Kaneko, says no specialist has checked it, and says outright that Theorem 9(b) has nothing to say about atoms. The remark that a massless pole sits at p = 0, where L̄ is infinite, is right. In D = 2 I checked that C e^{ρL̄}/ρ tends to 1/p² with exactly C = ½e^{γ_E}.

## What I didn't check

- Sections 1 and 3 to 5, Appendices A and C, B4 to B6, and Figure 1 (the other referee's half), apart from the two numbers at τ = 24.
- Table 1 at τ = 990 and 1470, and the well at ρ = 4 and 8.
- The claim that all ten simulated numbers for Theorem 1 agree, the search records and the code in the repo.
- Every cited source except arXiv:2604.24812. I took the Last–Penrose formula and Picard's theorem as known.
- Theorem 9(b) and the renewal formula by simulation. I checked them by hand only.
- Whether Theorem 6(b) extends to R = 0.
