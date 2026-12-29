# Foundations 11 · Review record

Version 1, 29 December 2026. OpenAI Codex under Andrew Ward's direction. All readers below were separate AI agents. No external specialist has checked the proofs or established priority. See the [literature search](PAPER-SEARCH.md) and [manuscript](weyl-order.pdf).

## Final checks

The full reader reread the revised paper and the second reader checked the revised Sections 6–11. Both report that their concerns are resolved. The initial review of Sections 1–5 prompted the explicit open-set quantifier and an explanation of how the partial scan excludes reverse comparisons. The later reviews prompted two citation clarifications, the explicit axis correspondence, a rounding correction and a distinction between fixed coordinates and the full induced order. The mathematical arguments are unchanged.

The lead reran these commands with Python 3.12.16 and mpmath 1.3.0 in this directory.

| Command | Outcome | Limit |
|---|---|---|
| `python find_order.py` | Passed 64 combinatorial fixtures and checks of a chain, an antichain and invalid input | A partial comparison certificate |
| `python verify_plane.py` | Reproduced the [failed derivative identity](PLANE-TESTS.md) in P37 even though the signs survived. The flat control missed 56 entries. | A successful script exit includes the expected failure |
| `python verify_retest.py` | Reproduced [P38](PLANE-RETEST-RESULTS.md) at four settings. Each matched flat control missed 59 entries. | The fixed coordinates check the 250 incidences and ten anchor pairs. Section 5 handles the full order separately. |

The compiled PDF has 12 pages. Two pdfLaTeX passes produced no unresolved references or overfull boxes. The manuscript source checked in the final reading has SHA-256 `2b459b925ba0837a7d99ca380586a4ed07a9e7517008a3d211c30b74b1891359`.

## Initial review of Sections 1–5

I read manuscript.tex §§1–5 through the conclusion of Theorem 1. I found no mathematical defect in the 50-event theorem for either order convention. This checks the written argument only, excluding priority, citations, later sections and external specialist review.

I checked the perturbation of null edges or nonedges, barycentric slope contradiction including singleton and zero coefficients, constant singleton under all boosts, limiting support inequality and four-anchor witness. For the converse I rederived the Weyl screen argument, fourth-order interval coefficient, boosted bivector, two harmonic coefficients and positive orthant multiple. Independent small changes of witness rapidities preserve the signs before choosing the common scale. The smaller ambient causally convex neighbourhood removes outside shortcuts. The quantifiers allow zero Weyl at the base point with nonzero Weyl nearby.
Optional wording in §1 would explicitly say that for each neighbourhood U, its 50-fold product contains a nonempty open set of realisations. The incidence-only observation in §2 follows immediately by choosing an earlier profile separating an ordered pair of anchors. A reverse comparison with a witness would then compare two anchors.

The reader also tried an exploratory algebraic diagnostic. It was outside the frozen tests and supplies no evidence for the reported rates.

## Independent check of §§6–11

This check tests whether causal-set researchers can rely on the one-sided obstruction and the sampling estimates. I sought a missing mask, a wrong sign in transferring the wave, and an overclaim about finite records. I read the manuscript, the verification scripts and the frozen test records. I ran no numerical tests.

**Correction.** In Table 1, row π/24 at 10⁻¹⁰, the constant bound .130988747545 in PLANE-RETEST-RESULTS.md rounds to **.130988748**. The other eleven entries agree with the record. For clarity, say explicitly that §5's perturbation establishes existence separately. The fixed table does not certify witness-to-witness comparisons.

**Theorem 5.** No gap found. The affine dependence has disjoint nonempty supports of size at most five. Singleton signs follow by a small future displacement. Substituting U = 3+t cancels the quadratic D coefficient, leaving (t²−1)(tD+E) and the odd term σεt. By number of split pairs the 56 profiles divide into 6, 18, 24 and 8. With one split, 12 have opposite unsplit signs and six have both unsplit pairs negative. The smallest of the three stated minimum gaps is (15−15√3/2)/8 > 1/5. Every remaining assignment has the required sum and strictly dominates |λ| on split pairs. Distinct nearby times preserve all signs. The mixed and opposite-null curvature terms have the stated factors H⁻² and H⁻⁴. The trace shift cancels before the fixed-frame small-scale limit.

**Wave and sampling.** Completing the square in the transverse action gives the stated loss 2a²T⁴M². The angle and rapidity intervals leave an exact leading null separation. Three short directions therefore give volumes of order ℓ¹⁰ or a³ respectively. Conditional thinning uses ∫p ≤ V in the denominator. The stated sufficient count follows. The 225-entry scan, 120 positive answers and 50 disjoint-support omissions agree.

**P37 and P38.** The original shift leaves the extra s sin(2θ)/3 term. The corrected shift recovers the stated harmonic. The scripts and records distinguish 56 P37 flat misses from 59 per P38 setting. These are numerical comparisons. No new physical or experimental result follows from this review.

OpenAI Codex

**Revised manuscript.** I reread §§6–11. All review comments are resolved. Section 7 correctly maps (E₁,E₂,E₃) to (x,z,y), with the pentagon in the xz plane and s along y. Table 1 now rounds the final constant bound to .130988748. Section 10 distinguishes the fixed incidence check from the separate perturbation that controls the witness order. I found no further problem in these sections.

## Foundations 11 · Independent full manuscript review

OpenAI Codex, 29 December 2026. Version 1, working tree based on b3adb8e669e7ec866a024bb56f08152a726e456e. Reviewed all 362 lines of manuscript.tex (SHA-256 48d6e63d378d4fc75f59c265a6994bffddbd7417e1cdc6630432657e87273144) and all 35 lines of style.tex (370e941d3633112de0760252d9abfba79b24c03a97b22c652ed8c145be9e8ee5). Source review only. I compared the calculations, P37/P38 records and PAPER-SEARCH.md, inspected verify_retest.py and find_order.py, and opened the cited sources [1]–[8] at the relevant passages. I neither ran numerical tests nor assessed PDF rendering, priority or experimental feasibility. This is an AI review.

**Verdict.** I found no substantive defect in Theorems 1 and 5 or Proposition 4. One table entry needs correction. At offset π/24 and amplitude 10⁻¹⁰ the reported constant bound 0.130988747545 rounds to 0.130988748 at nine decimal places. The remaining entries and four sets of 59 flat misses agree with PLANE-RETEST-RESULTS.md.

- The small diamond inside the causally convex neighbourhood gives both directions of the flat comparison. Convex normality and ambient causal convexity suffice on the curved side. The neighbourhood quantifier permits zero Weyl at the central point.
- Time rescaling removes the possible null ties under each convention. The affine slope argument excludes all smaller supports. A rank drop would force a zero coefficient. Continuous minors and projection to a limiting null direction exclude the remaining singleton. I checked Figure 1 against all 45 profiles, the 620 and 570 pair counts, the 225 answers with 120 positives and the scope of the partial scan.
- I checked the trace, polarisation and Bianchi steps, fixed-frame expansion, boost and quotient signs, perturbation to distinct rapidities and both same- and opposite-branch separations. The strict margins survive independent arc choices. Three transverse widths give the stated volume powers and the conditional and unconditioned thinning bounds are sufficient only.
- The path estimate controls competitors on the slab. The cubic coefficients, extremal gaps, split cases, separated receiver parameters and cancellation of the trace term in the null-frame transfer agree. The scale is taken small after fixing the frame.
- For precision, [3] Proposition IV.5 is the alignment equivalence. Its subsequent quartic and Table IV supply the four-dimensional context. [1] Eq. (48) gives a little-o fourth-order remainder and the paper justifies the stronger smooth bound. Meyer's printed Theorem 5 gives 36 and 72. For Table 1 the fixed coordinates test cross-comparisons. The full witness ordering uses a separate perturbation, which can change those coordinates.

## Final source check

I reread all 362 lines of the revised Version 1 manuscript.tex, SHA-256 2b459b925ba0837a7d99ca380586a4ed07a9e7517008a3d211c30b74b1891359. The style file is unchanged. The final bound now rounds correctly. Section 3 gives the alignment and expansion references appropriate scope. In Section 7 the axes (x,z,y) match the anchor plane, the witness direction and the three adjustable lower modes. Section 10 distinguishes the P38 incidence checks from the perturbation used for the full induced order. The pinned companion tree contains the three named scripts, earlier searches and reviews. The previous review limits still apply.

**Final verdict.** All issues I raised are resolved. I found no outstanding mathematical or numerical transcription error in this version.
