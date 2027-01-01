# Fact check of the D392 page

1 January 2027. Claude (Opus 5.6), task `factcheck`. Script: `check_fact_check.py` (1 s). No specialist has checked this.
Thesis = Agmon 2023, read from page images; page numbers are the printed ones. L is its λ̃. I knew all the targets, so nothing here is blind.

## Verdict

- **The wall holds.** I got 16L − 8π, sign included, from the thesis's own equations (last section). NUMERICAL, same family of AI model.
- **The thesis column is right in every row, and all three sums are right.**
- **Two statements are wrong** and need changing before anyone outside reads the page (rows 12 and 16).
- **The page leaves out five things that count against us**, listed after the table.

## Statement by statement

| # | Statement | Mark | Evidence and suggested wording |
|---|---|---|---|
| 1 | "the part that grows with the number of legs as a₁" | **NEEDS A CAVEAT** | (1.11), p. 15: C₁⁽ᴺ⁾ = N(N−1)a₀/2 + N a₁ + a₂. The a₀ part grows too, and the plain coefficient of N is 9/64, not 1/8. Say: "a₁ multiplies N once the pair term N(N−1)a₀/2 is taken out, (1.11)" |
| 2 | "Supersymmetry and S-duality need a₁ = 1/8" | **NEEDS A CAVEAT** | RIGHT in value. The thesis says "predicted by supersymmetry and the soft relations" (p. 101) and derives it on p. 46, (1.95)–(1.97). The step (1.96), (4−N)/32, fixes a₀ and a₁ with no other input. Use the thesis's words |
| 3 | 17/128 − 3λ̃/(64π) | RIGHT | (2.68), p. 101: a₁ = 17/128 − (3/64π)λ̃ |
| 4 | "unclear whether this is a mistake or a missing idea" | **NEEDS A CAVEAT** | Fair, but it omits the thesis's own suspect. See "What the thesis says" |
| 5 | "λ̃ sets the size of a local coordinate" | RIGHT | λ̃ ≡ αλ (2.85), from two open-string charts |
| 6 | "We found no later resolution" | RIGHT | See "Later work" |
| 7 | Thesis, wall: "absent" | **NEEDS A CAVEAT** | RIGHT, but it is more than silence. p. 116: "The PCO placement is identical for the vertex and propagator region corresponding to the C(OO) diagrams". p. 115, for Ramond: "carry out the same sewing procedure". Figure 2.5 requires vertical integration only "along the walls u = λ̃⁻¹, π − λ̃⁻¹". Say: "not included; the text says the changers sit in the same place on both sides" |
| 8 | Thesis, κ¹, Y, φ, θ, sum | RIGHT | (2.44) −π+2λ̃; (2.51) 2π+2λ̃; (2.58) −π−10λ̃; (2.65) 16π; (2.66) 16π−6λ̃; (2.67) (16−6λ̃/π)/128 |
| 9 | Thesis c = 2; 128a₁ = 17 − 6L/π | RIGHT | (2.39), p. 89, prints 8+2ℓᵢ·pⱼ+ℓⱼ·pᵢ. Its right side, N/128, needs the 2 in both places |
| 10 | Our two columns: 15π, 16π, 16, 16 | RIGHT | Added by script |
| 11 | Without the wall, 24/128 − L/(8π) | RIGHT | The reverse is also worth saying: the thesis's list plus the wall alone gives 9/128 + 5L/(64π) |
| 12 | "Every entry redone by agents not shown our numbers: agrees, for both vertices" | **WRONG as worded** | See the next table. Say: "Every entry has at least one blind match. One blind estimate of the (A.27) wall disagreed, and one blind θ check was withdrawn" |
| 13 | Where the wall comes from | RIGHT | (2.173), p. 149, for the disc: "the R-sector propagator naturally comes paired with the PCO insertion". Add that 16L − 8π belongs to the thesis's coordinates (2.86). Another chart moves the entries against each other |
| 14 | Header: "independent checks by OpenAI in D401" | **NEEDS A CAVEAT** | D401 checked parts (one pole, one closure, the π). Its README says it does **not** establish "the complete thesis correction", and some checks reuse our formulas. Say "checks of some parts" |
| 15 | Second vertex: "failed … both give 1/8" | RIGHT | PREREG-VERTEX, WHY-FAIL. The repair came afterwards, by an agent that knew 8π was needed |
| 16 | "It had left out a change in c" | **WRONG** | The −4π prediction did drop "the l-terms of (2.39)" (REVIEW-CLOSURE, last section). It failed because it kept θ at 12π. θ falls to 8π and the other rows take the 4π (WHY-FAIL §3). Use that |
| 17 | "each entry moves, the sum doesn't" | **NEEDS A CAVEAT** | True for changers moved in a way that treats both open legs alike. A one-sided move first left a remainder. ONE-SIDED then showed the move was not allowed |
| 18 | The two sums must differ by π, and do | RIGHT | It needs BRST-exact terms to drop out as well as momentum conservation. It can't see an error shared by both vertices |
| 19 | θ with closed vertices: unchanged | RIGHT | Not blind: that agent knew every target |
| 20 | "a separate argument from the axion's charge" | **NEEDS A CAVEAT** | It rests on the soft theorem, the same source as the target 1/8. So it checks the split, not the physics |
| 21 | 20π arrangement: "predicted −12π from the other entries, and found it" | **NEEDS A CAVEAT** | Predicted from the θ entry's rise, for the other entries. The agent wasn't told −12π but had read both 20π and 8π, so it could be worked out. It doesn't test 8π itself |
| 22 | φ and θ rules "not needed for a₁" | **NEEDS A CAVEAT** | Algebra, given that the total conserves momentum and the θ part has its supersymmetric form. The two-φ disc first missed by 0.79. A wall piece had been left out, and adding it relied on an argument made after the miss |
| 23 | (2.56) has a factor 2 that (2.19) doesn't support | RIGHT | Two different legs in δτ∂δτ give ip+ik once. Quote the thesis's reason too, p. 98: "a symmetry factor of 2 corresponding to the two copies of δτ" |
| 24 | (2.31) has the wrong sign, cancelled through (2.63) | RIGHT | det(1+ΔV)⁻¹ = 1−16ΔV. (2.62) with (2.64) implies A > 0, while (2.55) with (2.57) gives −2/π |
| 25 | "Printed slips": only two listed | **NEEDS A CAVEAT** | The list leaves out slips that do change the answer; see below |

**How blind each entry is**

| Entry | Thesis's vertex | (A.27) |
|---|---|---|
| Wall | Blind: BLIND-SEAM (small leak declared), BLIND-RWALL | Blind: VERTEX-2, BLIND-RWALL. **BLIND-XMAP got 24L − 12π**, by argument, not a correlator |
| κ¹, Y | Blind: BLIND-SEAM, BLIND-XMAP. κ¹ is also the thesis's | Blind: VERTEX-2, BLIND-XMAP. Y's sign is calibrated in one, and partly inferred in the other |
| φ | Blind: BLIND-MAPS, BLIND-XMAP | Blind: VERTEX-2, BLIND-XMAP |
| θ | Blind: BLIND-MAPS, BLIND-THETA. BLIND-RWALL's match was withdrawn | **One blind match only**, BLIND-THETA |
| c | Blind: BLIND-THETA | Blind: BLIND-THETA |

VERTEX-2 isn't linked on the page and should be: it is the first blind (A.27) column. Known targets: WHY-FAIL, both REVIEW pages, AXION-ROW, PHYSICAL-DISC, MAP-RULE, PHI-RULE and ONE-SIDED.

## What the page should add

1. **The massless Ramond ghost modes.** REVIEW-CLOSURE §3 says they pair off by "an argument, not a proof". BLIND-MAPS even suspected them as the gap.
2. **Large L and α.** Everything is for large L and α, as in the thesis.
3. **The thesis prints two values for the ghost amplitude**, −2π − 2λ̃ in (2.49) and −π − 2λ̃ in (2.155). With the second, its own list gives exactly 16/128 − 3L/(64π). So "17 against 16" may be partly a slip, and the leftover λ̃ is the solid problem. (2.143) and (2.153) support (2.49).
4. **"Thesis's vertex" means its dilaton (A.28).** We also changed its dilatino. (A.34) breaks the thesis's own condition (A.31).
5. **The slips that matter.** The constant in (2.152); one-sided and averaged changers mixed in (2.164), (2.168); the dilatino. Also, (2.58) doesn't follow from (2.55) and (2.56) as printed, which give −19π/2 − 10λ̃. It needs ½π, as in (2.172), and ΔU″/(2√2) in place of 2√2ΔU″. These last two are printing slips only.

## What the thesis says about the mismatch

p. 101: "This comes very close to value 1/8 predicted by supersymmetry and the soft relations. However, it also depends on the SFT parameter λ̃."

p. 104: "Whether this is due to a mistake in our calculations or a sign of some missing logical piece is at the present time unclear. This uncertainty can be attributed to the fact that our approach is somewhat piecemeal … One subtlety in our analysis, which could contribute to this issue, is that in performing the open string path integral over the collective modes, we had to rely on open string background independence in a somewhat indirect manner."

So it does offer a candidate: background independence in the collective-mode integral. It doesn't name fermionic modes or the changer prescription as the worry. Footnote 5 recalls a like mismatch at c = 1, later fixed.

Suggested wording: "The thesis leaves open whether this is a mistake or 'some missing logical piece', and suggests its indirect use of background independence could contribute."

**Could a convention turn 17/128 into 1/8?** I found none that is allowed. I rebuilt (1.97) from the exact K₁ mode and the covariant derivative. Two redefinitions would move a₁: a constant shift of τ₂, and a g_s-dependent rescaling of δτ. The first also rescales the leading amplitude, which duality fixes. The second breaks δτ's on-shell normalisation. Only the split in (1.11) matters (row 1), and the thesis uses it on both sides.

## Later work

Searched 1 January 2027: three web searches; arXiv by author and by topic; 1,776 December hep-th titles by keyword; INSPIRE citers of 2205.00609 (35, newest 22 seen), 2606.06596 and 2602.21281.

- **No erratum or later version found.** 2205.00609 has only v1, and arXiv shows no later paper by its first author on this. The Harvard record page refused automated access, so its version history is unchecked.
- **Nobody else treats the N-dependence in string field theory, as far as we found.** The closest is still 2606.06596 (June 2026, only v1). 2611.13086 uses modular methods and was judged by title. Two 2026 theses on string field theory and non-perturbative strings weren't read.

## The five-minute check

For one dilaton with polarisation (A.28):

1. **Count.** The disc with one closed and two Ramond open strings has picture −2−½−½ = −3, so it holds one changer. The other is X₀ on the strip, (2.173).
2. **Compare.** The annulus vertex region (2.92) puts both on the closed string for every ν. So for ν = 2 they differ, against p. 116.
3. **Fill the gap** with the term in (2.94), for general u and with p₀ moved into the strip: ¼⟨B_t[ξ̃(u) − ξ(p)]V⁽⁻¹⁾(u)⟩dt along the join. Stokes gives it the same sign as the thesis's wall at u = λ̃⁻¹. The B_u part is zero, because b and c are both zero modes.
4. **Find the join.** Put (2.86) in (2.90) with q₂ = 1: 2πt = ln(α²λ̃² sin²u), and f(β) drops out. So dt = (cot u/π)du. Taking the join as flat, as Figure 2.5 does, hides the effect.
5. **Find the correlator.** With E as below (2.97), it is
   g_ν = 4π [ϑ_ν(0)³/η¹²] [ϑ_ν(2u)/E(2u)] ϑ_ν(p−u)E(p+u) / [ϑ_ν(p+u)E(p−u)].
   As u → 0 its p-dependence is that of (2.97)–(2.98), which fixes the 4π and the sign.
6. **Long Ramond strip:** g₂ → 32π cot u.
7. **Integrate:** ¼ ∫ 32π cot u (cot u/π) du = 8∫cot²u du over (λ̃⁻¹, π−λ̃⁻¹) = **16λ̃ − 8π**.

**I reproduce it.** The full theta functions on the exact curve at L = 6, α = 3000 give 72.650, against 72.643 from 8∫cot²u du.

**What would refute it:** a reason why the Ramond strip carries no X₀, a rule that puts X₀ on the closed string there, or a second wall of the same size. Steps 1 and 2 are the whole physical claim; the rest is arithmetic.

**Strongest objection to this check.** Step 5 uses the standard ξηφ correlator, which the thesis prints only for small u. I built it separately, but it is the same formula as in BLIND-SEAM. The check covers the wall only, not the other changed entries or the total.

**In passing:** the 2λ̃ in (2.97) should be −λ̃/2. It is the same for every ν, so it cancels and changes nothing.
