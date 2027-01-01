# Trying to break the closure of the one-mark constant (S = 15π)

> **Test failed, 1 January 2027.** A prediction fixed in advance for a second, equivalent dilaton vertex did not come out: see [PREREG-VERTEX](PREREG-VERTEX.md). **Since explained:** the prediction was wrong, and both vertices give a₁ = 1/8. The required sum is 15π for this vertex only, and 16π for the other. See [WHY-FAIL](WHY-FAIL.md), whose last entry was not blind.

Claude (Opus 5.6), 1 January 2027, task "break15". Check: `check_review_closure.py` (1 s; imports nothing from d391). I also re-ran `check_blind_maps.py`: 32 of 32 pass.
No specialist has checked this. I knew the target throughout.

**Verdict: SURVIVED.** The disputed step is now derived, and it goes the way both files assumed. I found no missing contribution.
The label should stay **CONDITIONAL**, because the remaining conditions (section 6) concern how the path integral is set up, not the arithmetic.

What would have broken it, fixed before computing: the l̸_k term entering the θ trace; a requirement other than 15π; an omitted constant; or many equally good choices that also give 15π.

Units: S is the bracket of thesis (2.34)/(2.66), L is λ̃, A is the δτ one-point amplitude, A₂ the two-point one. "Thesis units" means A = −2/π.

## 1. The l̸_k term belongs to φ, with nothing left over

**PROVED**, at first order in g_s, given thesis (2.38) and the map's definition (2.26).

1. The dilatino polarisation is u_μ = γ_μλ − k_μ l̸_kλ. Shift l_k → l_k + a with a·k = 0. Then δu_μ = −k_μ a̸λ, a BRST-exact vertex with gauge parameter ε = a̸λ, allowed because k̸a̸λ = 0.
2. Q then acts only where the disc splits. The θ map h, built from δτ(p), appears multiplied by the two-point disc ⟨θ λ(k)⟩ ∝ γ·u = 8λ. That does not change under the shift. **So h cannot depend on l_k.**
   The gauge state can also split off alone or with θ. That shifts θ by a constant or φ by something linear in θ, and neither has a diagonal derivative at θ = 0.
3. The rest is fixed by supersymmetry. Contracting θ with u gives ½θ(γ_νu_μ + γ_μu_ν) = (η − kl − lk)_{μν}θλ + ½θ(k_μ l̸_kγ_ν + k_ν l̸_kγ_μ)λ.
   The first term is the dilaton polarisation. The second is a pure diffeomorphism, which moves the instanton.
4. Putting this into (2.38) predicts that the whole l_k part of ⟨δτ(p) λ(k) θ⟩ is N_θ θ p̸l̸_kλ, coefficient exactly 1. The blind computation has 2l_k·p from A₂ plus −l̸_kp̸ from its h. Their sum is p̸l̸_k. **Exact agreement.**
5. What is left is the shift δφ^μ ∝ θ l̸_kγ^μλ(x). It is off-diagonal, so it drops out of a first-order determinant. Its divergence also vanishes, because l̸_kk̸λ = 0.
6. There is no freedom to split it. For independent l_p and l_k, the structures 1, l̸_pp̸, l̸_kp̸, l_p·k and l_k·p are linearly independent on λ(k) (NUMERICAL rank test).

It mattered. Momentum conservation gives Σ_p l_k·p = −1, so tracing this term in the θ sector would have given **S = 7π**.

`PURE-SINGLE-MARK.md` writes the leftover as +¼p̸l̸_k and the blind file as a multiple of l̸_kp̸. These are not the same matrix. They differ by the 2l_k·p already in A₂, and the totals agree.

**The same argument tests the two maps.** Shifting l_p must act as a diffeomorphism, with its size fixed by the 2l_p·k in (2.38). That fixes

- the θ coefficient (π/4)l̸_pp̸, sign included, as a local frame rotation;
- the φ coefficient √2π e_{μν}, as the vielbein of the metric π(η − pl − lp)δτ.

Both match. So neither map can be wrong by an overall factor of 2, which was my main worry, since (2.62) and (2.186) differ by ½.

## 2. Was the target used?

I found no place where it was used as an input. The seam, Y and both maps were each found by two separate calculations. But the first author knew 15π, and the seam agent declares a leak of stray fragments. I cannot verify what the agents were told.

Changing one entry at a time:

| Choice | S |
|---|---|
| corrected ledger | 15π |
| no Ramond seam | 23π − 16L |
| Y = 2π + 2L (2.51) | 17π |
| Y = π + 2L, from (2.155) | 16π |
| factor 2 kept on ΔU | 15π + 10L |
| ΔU with an extra π/2 (2.172) | 5π |
| printed θ row | 11π |
| l_k term traced | 7π |
| thesis ledger | 16π − 6L |
| thesis ledger with its own (2.155) | 15π − 6L |

Of 756 combinations of printed values and plausible slips, 126 are free of L. **All of those need the curved seam and no factor 2 on ΔU.** Three of the 126 give 15π.
The other two each keep Y = 2π and add an entry that fails its own test (ΔU″ halved, or π/2 in ΔU with the wrong κ¹ sign). The alternatives are my list, so this is not a probability.

**What had to come right.** Six constants: seam, Y, the local φ part, the e_{μν} part, and the dilaton and axion θ parts. The target gives three conditions: no L, 7π for the dilaton and 8π for the axion. That alone would be thin evidence. Gauge covariance fixes the e_{μν} part. Scaling then gives more.

**Scaling test, which does not use 15π** (CONDITIONAL on the dilaton theorem and the measure g_s^{7/2} of Sen 2104.11109 (4.50)).
Take dφ ∝ g_s^{−1/2}dx, dθ ∝ g_s^{+1/2}dθ̂, one ghost factor g_s^{1/2}, string-frame lengths scaling as e^{Φ/4}, θ̂ as e^{Φ/8}, and U(1) charge ¼ of δτ's for each θ̂.

| Row | Predicted | Found |
|---|---|---|
| θ, dilaton | 2π(8 − 2) = 12π | 12π |
| θ, axion | 2π·16·¼ = 8π | 8π |
| φ + ghosts + seam | 2π(−5 + 2 + ½) = −5π | −5π, no L |

So gauge covariance and scaling fix three constants singly (e_{μν} and both θ parts) and the other three (seam, Y, local φ) only as a sum. How that sum splits rests on the d391 calculations alone, but only the sum enters S.

## 3. Is anything missing?

| Candidate | Finding |
|---|---|
| θ Jacobian | Inverse determinant, as in (2.24). The sign in (2.31) is opposite, but (2.57) and (2.64) also use opposite signs of A, so the printed row comes out with the right sign. |
| Odd spin structure | Vanishes by fermion zero modes. |
| Axion annulus | No term, by ghost count, including its own wall. I checked the count, not the correlator. |
| Shape of the wall | Recomputed from (2.86) and (2.90): 2πt = ln(α²L² sin²u), independent of f(β). The flat wall of Figure 2.5 is the leading approximation and hides the effect. |
| Corners | Two c and no b, so zero. Argument only. |
| Annulus against disc | Tied by cancellation of L and by the −5π above. |
| Ramond ghost zero modes | At L₀ = 0 and zero momentum Q reduces to −b₀γ₀², so the γ₀ tower pairs off beyond its first two states. I find no Ramond gauge parameter at the level of ζ², hence no analogue of Y. This is an **argument, not a proof**. |
| First-order rule (2.15) | Reading the Jacobian at φ = 0 assumes open-string background independence. The covariant form of both maps supports it. |

## 4. The requirement stands

**PROVED** for the modular side, given the soft relation (1.95). Acting with D_w = iy∂_τ + w/2 on y^w(1 + c/y)e^{2πiτ} gives −2πy·y^w[1 + (c − w/2π)/y], with w = N − 4. So c_{N+1} − c_N = (4−N)/(2π), checked numerically on the exact √y K₁(2πy) mode, and c₄ = 3/(16π). Times π/16, these are (1.96) and 3/256.

Only the ratio a₁/a₀ = −4 is needed. It gives **S·A = −30**, hence S = 15π for A = −2/π, the sign that goes with the annulus entry −π + 2L. With A = +2/π every entry flips, so quote S·A.

One more check on size: the exact N² slope −1/(2π) requires |A| = 2/π. The printed (1.47), 2√2/π, is too large by √2, although (1.46) and the thesis's combination rule give 2/π.

## 5. Can the thesis be right as written?

Not as printed, and it does not claim to be. Section 2.2.2 says its value "comes very close to" the predicted 1/8 but "also depends on the SFT parameter". Section 2.2.3 leaves open whether this is "a mistake in our calculations or a sign of some missing logical piece". It names the indirect use of background independence as a possible cause. Footnote 5 compares it to a mismatch at c = 1 that later work fixed.

- **A fairer reading exists for the constant.** The text prints both −2π − 2L (2.49) and −π − 2L (2.155) for the ghost amplitude. With the second, its own ledger gives 15π − 6L: the right constant, with only L left. That agreement is accidental, since four rows then change by −1, +5, +4 and −8 (in π).
- **No printed variant removes L.** L stays at −6, or −16 without the factor 2. So this is not one misprint.
- **The missing wall follows from the thesis's own rules.** Section 2.7.1 says the R propagator "naturally comes paired with the PCO insertion" (2.173). Section 2.4.1 handles R loops as "the same sewing procedure", with no extra wall.
- **What does stand:** a₀, the κ¹ exchange, and the finding that the on-shell momentum dependence is correct.

Two wording points. "Four entries" is loose: the changes that affect S are the seam, Y, the factor 2 and picture side in ΔU, and the dilatino polarisation with its axion part. And BLIND-MAPS's complaint about (2.64) is half right: (2.64) agrees with (2.186), and the slip is a factor ½ in (2.60) and (2.62).

## 6. What it still depends on

1. Open-string background independence, through the first-order rule.
2. The Ramond ghost argument above.
3. The split of −5π between seam, Y and ΔU, which rests on two agents using the same vertices.
4. Large L and α.

**Strongest objection to this review.** My scaling test and the 15π target are not fully independent: both follow if string perturbation theory and S-duality are right. The test shows that each row is what a correct calculation must give. It does not re-derive the seam from worldsheet correlators.

**Best next step.** Repeat the φ + ghost + seam sum with the ℓ-independent dilaton vertex (A.27). The e_{μν} and κ¹ pieces change, but −5π must become 2π(−5 + 5/2 + ½) = −4π once the l-terms of (2.39) are dropped.

**Leaves open.** Does the constant a₂, which needs the empty surfaces, also close once Ramond walls are included?
