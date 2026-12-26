# Q0059 screen: is the 1.136 Planck length threshold sharp?

**Verdict: GO, reworded.** The question as asked is an easy exact sum, and 1.136 isn't sharp. The sum shows something bigger: the published suppression depends on how symmetric causal sets are counted. These are screening calculations and nobody has refereed them.

## What is open

[2405.14059](https://arxiv.org/abs/2405.14059) gives suppression e^(−bn²) of two-layer sets when tan β > (27e^(−1/2)/4 − 1)^(1/2) ≈ 1.759, and says b is positive "as long as" ℓ ≳ 1.136 ℓ_p. It adds: "We do not know whether these limits are sharp."

**Action in 4D** ([2209.00327](https://arxiv.org/abs/2209.00327), eq. b1): I/ħ = 2√(2/3) (ℓ/ℓ_p)² (n − N₀ + 9N₁ − 16N₂ + 8N₃). Here N_J counts related pairs with J elements between them. Two-layer sets only have N₀, the number of links. Write β = √(2/3)(ℓ/ℓ_p)², so each link contributes z = e^(−2iβ).

## What the source shows

[1709.00064](https://arxiv.org/abs/1709.00064) replaces the sum by an integral over the fraction of links and uses steepest descent. Its saddle point already gives |cos β| < 1/2, or tan β > √3. The 1.759 comes only from a crude error bound in its appendix. It prints ℓ ≈ 1.452 ℓ_p, which [2311.18238](https://arxiv.org/abs/2311.18238) corrects to 1.136.

## The exact sum

**Labelled, with layers of m and k elements.** Each possible link is present or absent, so the sum is exactly (1+z)^(mk), of size |2cos β|^(mk).

- The threshold is β = π/3, or **ℓ = 1.1325 ℓ_p**. Below it the sum grows like |2cos β|^(n²/4).
- Links are whole numbers, so the sum repeats when β shifts by π. Suppression holds only in windows. The first is 1.1325 < ℓ/ℓ_p < 1.6016, and growth returns from 1.6016 to 2.265. So "whenever ℓ > ℓ₀" in 2311.18238 is wrong for this sum.

**Unlabelled, each causal set counted once.** Burnside's lemma gives an average over permutations of the two layers. Permutations made entirely of r-cycles contribute (1+z^r)^(mk/r), which can be far larger than the identity's (1+z)^(mk). The predicted growth is

log₂|Z| ≈ (n²/4) · max over r of (1/r) log₂|2cos(rβ)|.

This is positive for every β. Its minimum is about 0.0702 n². So **the once-each sum is never suppressed at any ℓ**. It is still smaller than the count of sets, 2^(n²/4).

| β/π | Weighted by 1/symmetries, rate per mk | Once each, predicted rate | Once each, exact log₂ of the sum's size, m=k=6, 10, 14, 18 |
| --- | --- | --- | --- |
| 0.36 | −0.232 | 0.318 | 5.5, 16.5, 36.7, 68.0 |
| 0.40 | −0.694 | 0.347 | 5.0, 15.3, 34.7, 63.5 |
| 0.45 | −1.676 | 0.464 | 8.9, 26.8, 57.4, 101.2 |
| 0.50 | sum is zero | 0.5 | 10.3, 30.5, 64.5, 112.9 |

The Burnside code matches a brute-force count at 3+3 elements. At these sizes the n log n corrections are still large.

This contradicts two published remarks:

- 1709.00064 says a symmetry weight "will not affect our conclusions".
- 2311.18238 says its results "also hold for unlabelled causal sets", because labels overcount by at most n!. That bounds how many sets there are. It doesn't bound a sum with cancelling phases, where a tiny symmetric minority can win.

## Prior work

| Paper | What it has |
| --- | --- |
| [2009.07623](https://arxiv.org/abs/2009.07623) | Extends the result to more layers with the link action, using labelled sets. Finds one subset, "KR + dust", that isn't suppressed. The same n! remark appears in a footnote |
| 2209.00327, 2311.18238 | Full action for three and then K layers. Same threshold |
| [2406.14533](https://arxiv.org/abs/2406.14533) | Symmetries of partial orders. A text search found no path sum calculation |

Searched 26 December 2026: INSPIRE citations of 2405.14059 (6), 2209.00327 (17) and 2311.18238 (9) by title, plus arXiv and the web. We found no earlier example of the exact threshold or the symmetry effect. The solver should also search combinatorics: signed counts of unlabelled graphs, and Pólya counting at roots of unity.

## Smallest decisive calculation

1. Prove the once-each asymptotics: permutations with other cycle types are smaller, and different layer sizes don't cancel.
2. Do the same for three-layer Kleitman–Rothschild sets with the full action. Symmetric sets might have non-negligible N₁, N₂, N₃, so this is the real work.
3. Compare with spacetime-like sets. If they number only e^(O(n log n)), which needs a source, two-layer sets still win when counted once each.

**Check values:** (1+z)^(mk); the 3+3 brute force; the real saddle at tan β = √3. Minutes of computing, then a proof.

## Traps

- Two-layer sets include the antichain (no links), which contributes size 1. So even the labelled total isn't literally e^(−bn²). With the strict definition, log₂|Z|/n² tends to 0 from above in the first window. State the class exactly.
- Which count is right is a physical choice. Weighting by 1/symmetries is standard in triangulations. The result is that the choice matters, not that suppression is dead.
- The phase may cancel at isolated β. State the claim for generic β.

**Chance of a clean finish:** 85% for two layers, 50% for three. **Payoff:** 3 of 5 if three layers behave the same way, 2 for two layers alone, 1 for "1.1325, not 1.136".
