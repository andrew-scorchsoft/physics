# Trying to break a₁ = 1/8 for both dilaton vertices

> **Follow-up, 1 January 2027.** The strongest objection below, the axion's 8π, has been tested: [AXION-ROW](AXION-ROW.md) finds 8π survives for three axion forms and from the axion's charge alone. One loose end: if a changer moves on one side only, that test leaves an imaginary remainder. It cancels when the two sides are averaged, which is the choice used in every ledger here, and [ONE-SIDED](ONE-SIDED.md) explains it: the test moved the changer in a way the vertex's leg symmetry forbids. No wall is missing from it.

Task `break128`, 1 January 2027. Claude (Opus 5.6). Check: `check_review_both_vertices.py` (25 s, all asserts pass).
I had read WHY-FAIL, the BLIND files, VERTEX-2, REVIEW-CLOSURE and PURE-SINGLE-MARK, so I knew every target. Nothing here is blind. No specialist has checked it.
Equation numbers are those of Agmon's thesis, read from the PDF pages. `L` is its λ̃; cot means cot u.

## Verdict: SURVIVES GIVEN

The value a₁ = 1/8 survives for both vertices, NUMERICAL and CONDITIONAL on the list at the end. Two statements need changing.

- **"The leftover is a missing wall" is FALSE as worded.** The wall is missing, and it is needed. But it does not account for the printed leftover by itself (section 4).
- **The picture-choice gap is closed.** S stays 16π for (A.27) with a strip-flat circle. In fact it stays put for any averaging circle.

## Criteria (fixed first, unchanged)

1. **Picture choice.** The second choice for (A.27) is a circle flat in the strip coordinate. Every entry that uses the changer on the closed puncture is redone with the same choice.
   SURVIVES if S = 16π within 0.1π and λ̃ cancels; BROKEN if S moves by 0.3π or more with every entry redone; UNDECIDED if an entry cannot be redone.
   A choice that depends on the modulus needs its own ξ-difference terms. They must be computed, not inferred.
2. **Pole term.** Decided by a rule stated before looking at the total, applied to all rows alike. If two rules are equally supported by the thesis, UNDECIDED.
3. **Missing entries.** BROKEN if an omitted, non-zero term is found in the thesis's own set of diagrams.
4. **The rule.** 128a₁ = c/2 + S/π must follow from (2.34)–(2.68) with signs, and the printed ledger must give back (2.68) exactly.
5. **Slips.** Read from page images. Each marked: changes (2.68), or not.

## 1. One picture choice: PASSED

**Who used what.** "D" is the circle |D| = const, D = (z−i)/(z+i).

| entry | our ledger | blind repeat | depends on the circle? |
|---|---|---|---|
| Ramond wall | D, either side | D, averaged over sides | (A.27) only |
| κ¹ loop | D, both changers on the dilaton | D | (A.27) only |
| Y | D, two sides agree | D | (A.27) only |
| φ map | D, averaged over sides | D; X or X̃ agree after κ¹ exchange | (A.27) only |
| θ maps, two-point functions | D, averaged over sides | D; each side plus κ¹ exchange agrees | no |

So they did all use one circle. The side matters only through ⟨dilaton, κ¹⟩ = ±2√2, which cancels against the matching wall. For the l vertex the circle is irrelevant, because X on it has no pole.

**The new test.** I changed the averaging inside the closed-open-open region and redid all five entries, including the extra jump where that region meets the vertex region.
I did this twice: for a circle flat in the strip, and for a small common displacement f(u) of the changers along the strip. f(u) is arbitrary, so the changes must cancel at each u.

| change in S, per du | Ramond wall | κ¹ | Y | ten φ | sixteen θ | sum |
|---|---|---|---|---|---|---|
| (A.27), D → strip-flat | −2cot² | −¼cot² | −¼cot² | +5/2 cot² | 0 | **0** |
| l vertex, displaced, per f | −8cot³ −16cot | −cot³ −5cot | −cot³ −cot | 10cot³ +6cot | 16cot | **0** |
| (A.27), displaced, per f | −10cot³ −(50/3)cot | −(5/4)cot³ −(137/24)cot | −(5/4)cot³ −(17/24)cot | (25/2)cot³ +(85/12)cot | 16cot | **0** |

NUMERICAL: the sums vanish to 3×10⁻⁴ at u = 0.7 and 1.9. For a general circle the wall is 10cot² + 4 + 4A(u)cot, where A is the circle's second-order coefficient.

With the strip-flat circle (A.27) becomes: wall 20L − 6π (as BLIND-RWALL found), κ¹ and Y 5L/2 − 3π/4 each, φ 15π/2 − 25L, θ 16π. **S = 16π and L cancels.**
At u of order 1/L the circle must return to D. The cancellation is pointwise, so that costs nothing.

**What this adds.**
- Without the Ramond wall the sum depends on an arbitrary function. So the wall is needed, by an argument that uses neither L cancellation nor supersymmetry. The l-vertex row shows it for the thesis's own vertex.
- Given the κ¹ and φ entries, the cancellation has one solution for the sizes and signs of the other three: wall, Y and θ all come out at exactly 1. Y's sign was only calibrated before.
- It could have failed: flipping Y, or halving φ as in (2.56), breaks it.

## 2. The pole term: 12π

Rule, stated first: **W is the whole amplitude, with nothing reassigned.** (2.26)–(2.29) define the θ map from derivatives of W and give no rule for passing a piece to the dilatino. The thesis keeps the same closed-channel pole in (2.38) and in (2.177).

- **Applied to all rows.** The l vertex keeps its term, so 12π. (A.27) and the axion have no such term.
- **The same rule on the two-point function** gives c = 2, since the l terms of (2.39) come from that pole too.
- **The l_k term.** Keeping everything, the dilatino's l_k part is θp̸l̸_kλ. Summed over the other legs it gives −2θλ, the same as a δτ leg gives in (2.38). It is already in c, and adds nothing to θ.
- **Dropping the pole instead.** Dropped everywhere, the l vertex gives 128a₁ = 19 while (A.27) stays at 16. Dropped only in θ, it gives 20. Footnote 1 of Appendix A says l should drop out of any on-shell amplitude, so both are inconsistent. This test compares the vertices, not the target.

CONDITIONAL on the non-θ entries, which the vertex comparison uses.

## 3. Missing entries

| Candidate | Finding |
|---|---|
| Ramond wall in the thesis | **Absent.** After (2.91): the vertex can be replaced by the Ramond one "and carry out the same sewing procedure". (2.92)–(2.93) use one placement for all ν. Below them: "The PCO placement is identical for the vertex and propagator region corresponding to the C(OO) diagrams". But (2.173) says the R propagator "naturally comes paired with the PCO insertion" X₀. Figure 2.5 lists only the side walls. |
| Same wall under another name | No. (2.94) is the jump at u = 1/λ̃ and cancels κ¹ exchange, (2.111). |
| NS wall at the same place | Zero: same placement on both sides. |
| Corners, and the p₀ → X₀ jump in the κ¹ tadpole | Zero by ghost count: two c and no b. Argument only. |
| Two-point annulus, three-point disc | Next order in g_s. |
| Disc with two holes, torus with a hole | No closed insertion, so a₂ only, (2.34). |
| N_D | Same for every N at this order, so not in a₁. |
| Ghost constant | (2.49) and (2.155) disagree. (2.143) + (2.153) gives (2.49). With positive coordinate radii, (2.151) sums to 0 over its three intervals. The −2πi needs g₂ and g₄ to change sign between x = 1 + α⁻² and α². So Y = 2L. |

I found no other omitted non-zero term. That is a search of the diagrams, not a proof.

## 4. The rule, and what the thesis reports

(2.34) weights pairs by A^(N−2)A₂ and single marks by N A^(N−1)S. (2.39) fixes the common factor as −A²/256, and (2.55)–(2.57) give A = −2/π, so each mark counts S/(128π).
Momentum conservation turns c(l_i·p_j + l_j·p_i) into −cN, which adds cN/256. Hence **128a₁ = c/2 + S/π** (PROVED, given (2.34) and these inputs). Also (1.97) gives a₁ = 1/8 exactly.

- **The printed ledger** has S = 16π − 6L and c = 2. This gives 17/128 − 3L/(64π), which is (2.68).
- **Our ledger with only the wall removed** gives 24/128 − L/(8π). That is not (2.68).

The difference, printed minus ours:

| | wall absent | Y | φ | θ | total |
|---|---|---|---|---|---|
| L | −16 | 0 | +10 | 0 | **−6** |
| π | +8 | +2 | −5 | −4 | **+1** |

So the leftover −6L is the missing wall, partly offset by the factor 2 in (2.56). The extra 1/128 is four changes that nearly cancel.

## 5. The thesis's slips

**These change (2.68):**
- **(2.56), the factor 2.** Varying δτ∂δτ in (2.19) gives one factor, not two. This halves 10ΔU.
- **(2.164) with (2.168)–(2.169).** The dilaton-axion wall is already side-averaged, but one-sided κ¹ exchange is then added. This is −10π before the factor 2.
- **(2.152).** See section 3: 2π in Y.
- **(A.34).** γ^μλ alone breaks the thesis's own condition (A.31), since k̸γ^μλ = 2k^μλ. It and the l̸p̸ term missing from (2.174) feed the θ row: 16π against 20π. I did not recompute those constants.
- **The missing wall.**

**These do not:**
- **(2.31) and (2.64)**: two sign slips that cancel.
- **(2.60) and (2.62)**: they should have ½A₂, as 4I in (2.181) and (2.186) has. With that, 16π follows from the thesis's own θ amplitude. So calling 4I in (2.181) the error, as BLIND-RWALL does, puts it in the wrong place.
- **(2.77)**: 2i is right for one side, and its square in (2.78) is right.
- **Printing only**: (1.47) is √2 too large (the sums use 2/π); (2.39) should have 2 in both places; (2.33) should have 16ΔV; (2.55) has π where (2.172), the one used, has π/2; (2.165) has a stray line; (2.155); the region in (2.91) belongs to CO-(O); (A.27) lacks 1/√8.

**Scope, to be fair.** The thesis does not claim its a₁ is right. It says the cut-off dependence means the amplitude "is not field redefinition invariant", and that the cause "is at the present time unclear" (§2.2.3). a₀ and the momentum dependence are not affected.

## What the claim depends on

1. First-order rules (2.15) and (2.26), that is, open-string background independence.
2. Constants my test cannot see: the axion's 8π, the dilaton's constant in θ, and the two-point 8. They rest on the blind matches.
3. Large L and α; the θ map read from one θ.

**Strongest remaining objection.** An error in the axion's 8π would shift both vertices equally. No picture or gauge test here would notice it. It has three separate calculations and a U(1) charge count behind it, but all by the same AI models, and it was known to be the value needed. My test also shares its correlator engine with WHY-FAIL. Only the wall with the strip-flat circle has an independent code behind it.

**What failed on the way.** My first bulk-against-wall check in the θ sector held the moving changer fixed, and disagreed. The b contour carries it along with the puncture. With that fixed it agrees to about 10⁻⁵, and gives the sign of the 16cot term. I had already seen its size.

**Best next step.** The axion row by a change of the *axion's* representative or changer, which would test 8π the way the dilaton rows were tested here.

**Leaves open.** Can the pointwise cancellation be proved as one supertrace identity for any placement of the changers? That would replace the whole entry-by-entry ledger.
