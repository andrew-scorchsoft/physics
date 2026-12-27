# K08 / Q0109: second referee report, on REPORT.md

27 December 2026, by one fresh AI agent. It got the definitions from the TeX of arXiv:2408.04741, wrote its own code and decided the test cases **before** opening `REPORT.md`, `general_rule.py`, `decompose.py` or the certificates. It had read PRIOR-WORK.md and REFEREE.md, so it knew the star-graph bound and which cases were open. No specialist has checked any of this.

## Verdict

**The maths is right. The proof of the general rule holds line by line for every odd α and β.** I found no error that changes an answer. Five wording fixes are needed. The main one: "no new facets" was already guaranteed by a published theorem for almost all of these members, and the page doesn't say so.

| Claim | Verdict | How it was checked |
| --- | --- | --- |
| Balanced (α,1;β), purifier in B: true exactly when χ^C ≤ (α+β)/(β+1) | PROVED | Every line by hand, the sum in symbols, and set by set for 27 sizes |
| U0, U2, U3 true | PROVED | Follow from the rule. The saved maps also pass my own checker |
| U1 false, and every t > 0 | PROVED | Found blind, then by hand: 31 against 33 |
| t ≤ 0 in the U1 family is true | PROVED | My own programme, the saved map, and a short written proof below |
| "No new facets" | PROVED, but mostly KNOWN | See fix 1 |
| No 0/1 map for U0, U2, U3 as written | PROVED | All outputs listed for each. U0 also by hand |
| Convention matches the source | Yes | See below |
| Someone published the rule earlier | We found no earlier example | Search below, with gaps |

**None of it meets the bar.**

## 1. What I found blind

**Balanced (α,1;β), purifier in B.** The difference between the sides falls as χ^C rises, so there is one threshold.

| (α,β) | Lowest bound from star graphs | (α+β)/(β+1) |
| --- | --- | --- |
| (3,1), (5,1) | 2, 3 | 2, 3 |
| (3,3), (5,3), (7,3) | 3/2, 2, 5/2 | the same |
| (3,5), (5,5), (3,7) | 4/3, 5/3, 5/4 | the same |
| (1,3), (1,5) | 1, 1 | the same |

- For (3,1;3) the full linear programme gives: true at χ^C = 1 and at 3/2, false at 7/4 and 2. So **χ^C = 1 is valid**. This part is numerical.
- For (3,1) and (1,3) the programme agrees at the line and fails just above it.

**Superbalanced (3,3,1;1).** Solving the superbalance conditions leaves one free number, the same t as in PRIOR-WORK.md.
- **t = 1 is false.** Stars with weights up to 3 already force t ≤ 0. The star that does it is the one in REPORT.md.
- The programme finds a map at t = −1 and 0, and none at ½, 1, 5/4, 3/2 or 2.

## 2. The proof of the general rule

**Every row checks.**
- **Row 1.** Merging b into a_k changes a term only when the a⁻ run contains a_k, which happens for m of the α choices. The two complements quoted are right.
- **Rows 2 and 3.** n+1 of the c⁺ runs and n of the c⁻ runs contain c_j. Right.
- **Row 4.** Runs of n+1 starting at s contain j for s from j+n+1 to j, and contain j+n for s from j to j+n. Those cover the circle and share only s = j. Runs of n contain j for s from j−n+1 to j, and j+n for s from j+1 to j+n. Those are disjoint and miss one start. Right.
- **Rows 5 to 8.** MMI and mutual information on disjoint regions. Right.
- **The total.** The eight rows minus the target simplify to zero with m and n as symbols, so it isn't limited to the sizes tested.

**The averaging is allowed.** It isn't an extra symmetry assumption. Each term in an average is a separate true inequality, with the regions merged in a different place. A sum of true inequalities is true. Pairing each a⁻ with its complement gives every a⁺ exactly once.

**Edge cases.**
- α = 1: m = 0, so r = 0 and only row 1 is left. That's the cyclic inequality on C.
- β = 1: n = 0, so rows 4 and 6 have weight zero, rows 2 and 3 say 0 ≥ 0, and rows 7 and 8 say 0 ≥ 0. Row 1 is the cyclic inequality on A. The table still adds up.
- α = β = 1 is trivial.
- All weights are zero or positive, as they must be.

**Whole numbers.** The rule is true for any real χ^C. The source only allows integers, so there it reads χ^C ≤ the whole part of (α+β)/(β+1). As α is odd, (α+1)/2 is whole, so t is whole exactly when χ^C is. There are no half-integer cases to worry about.

**The published inequalities are quoted correctly.** The toric inequality is eq. (toricineqs) of 2309.15145 for m and n both odd, with a written proof in its supplement ("Proof of toric inequalities"). Setting n = 1 gives the cyclic one, credited there to an earlier paper. 2401.13029 repeats it, leaving out m = n = 1.

**The star above the line** is right by hand: left minus right is α + β − χ(β+1).

## 3. U1 by hand

Weights a = (0,0,3), b = (1,1,1), c = 1, d = 1, total 8. Two of the three a⁺ runs contain the heavy a, and one of the three a⁻ runs does.

- Left: 6 terms of weight 6 give 2 each, 3 of weight 3 give 3 each: 21. S_A + S_B = 6. 2S_AB = 4. **Total 31.**
- Right: 3 terms of weight 4 and 6 of weight 1: 18. S_AC + S_AD = 8. 2S_c + 5S_d = 7. **Total 33.**
- At t = 0 it is 27 against 27. The MMI that t removes is worth 2 here, so every t > 0 fails.

**A written proof at t = 0, which REPORT.md lacks.** For each shift s, merge a_i with b_(i+s). The superbalanced (3,1;1) on these three merged regions, with c as the single region, is true (REFEREE.md: cyclic plus one MMI). Adding s = 0, 1, 2 gives the t = 0 member exactly. The same sum works for (α,α,1;1) with every odd α, checked set by set for 3, 5 and 7. So this family has no new facet either, and the map isn't needed.

## 4. The maps

**What "exact map" means here.** The saved numbers are levels 0…w for a right-hand term of coefficient w. Level divided by w is a value in [0,1], so it is a real contraction map in the sense of 2612.19239. Read as w separate copies, it is a 0/1 map for the split inequality. Both readings prove the inequality: 2612.19239 says splitting and merging terms never changes whether a real map exists. The page quotes this correctly.

My checker rebuilds each inequality from the source and tests every boundary string and every cube edge.

| Map | Boundary strings | Edges | Entries strictly between 0 and 1 |
| --- | --- | --- | --- |
| U0, χ^C = 1 | 7 | 5,120 | 9 |
| (3,1;3), χ^C = 3/2 | 7 | 5,120 | 1,082 |
| U1 family, t = 0 | 8 | 5,120 | 472 |
| U2 | 9 | 524,288 | 15 |
| U3 | 9 | 524,288 | 19,183 |

All pass. For U2 and U3 the file stores no list of terms. I took the term order from `rcm.py` and checked that it matches my own inequality.

**No 0/1 map as written.** For each of the three I listed every output at the quoted string (2,048 for U0, 131,072 for U2 and U3): none is close enough to all parties. The strings are realizable, so dropping the impossible strings doesn't help.

U0 by hand: at the string where only S(a₀c₀c₁) is 1, the purifier is at distance 1, so the output has weight at most 1. Party a₀ is at distance 4 and its target has weight 5, so the output must be exactly one of the a₀c_j. Party c₀ is at distance 5 with target weight 6, and so is c₁. So the output has to share a term with both. No a₀c_j does. ∎

## 5. The convention

The source's case "O ∈ B" reads C.E. ≥ −(α₁−χ^C)S_A + (α₁−χ^C)S_B + χ^C S_C. With α₁ = 3 and χ^C = 1 that is −2S_A + 2S_B + S_C, which is its eq. (313) with b₁ as purifier. REPORT.md uses the same thing. The source cites its "purifier in A" equation beside it, which is a slip, as PRIOR-WORK.md says.

## Wording fixes

1. **"So this part of the family has no new facets".** Add: "For χ^C below (α+1)/2 this was already known. He, Hubeny and Rangamani (arXiv:2002.04558, their corollary) proved that every non-redundant holographic inequality except subadditivity is superbalanced, and these members aren't. So the balanced (3,1;3) of 2408.04741 could never have been a facet. What we add is which ones are true, and an explicit sum." Also say that at α = 1 or β = 1 the member can be a known facet itself, or a sum of known ones.
2. **"the general proof below hasn't had a referee yet"** → "one AI referee has checked it ([REFEREE-2.md](REFEREE-2.md)); no specialist has". Same for "A prior check of this rule in the literature hasn't been done": replace it with the search below, gaps included.
3. **"For all odd α and β … exactly when".** Add: "for any real χ^C. The source takes whole numbers, so there it means χ^C ≤ the whole part." Add one line on β = 1 and α = 1, where some rows have weight zero.
4. **"t ≤ 0 is true. There's an exact map at t = 0".** Put the short proof from section 3 in, and keep the map as a second check.
5. **"U6 of 2611.00252"** → "U6 of Hexagon 2611.00252". The arXiv paper with that number is about hyperbolic bubbles. In the table, say once that "exact map" means a real map with whole-number levels.

Smaller: "The toric and cyclic inequalities are used as published, not proved again here" is honest and should stay. `general_rule.py` only confirms the sizes it runs; the proof for all sizes is the table, so say that.

## Has anyone done this already?

**We found no earlier example** of the (α,1;β) rule, the superbalanced (α₁,α₂;β) rule, the (3,3,1;1) failure, or these sums. Searched on 27 December 2026.

**Closest work, opened**

| Source | What it has | What it doesn't |
| --- | --- | --- |
| 2408.04741, TeX | The family, the balance formulas, (α,…,α;β,…,β) as sums of torics, (3,1;3) at χ^C = 1 true by computer, the superbalanced (3,1;3) called invalid. It already notes that these two differ by one subadditivity | No threshold, no graph, no other sizes. A commented-out note asks whether the superbalanced formula is always true |
| 2002.04558, TeX | All non-redundant inequalities except subadditivity are superbalanced | Nothing on which toric members are true. It predates them |
| 2501.17222, TeX | Says it's "not known how many of the new inequalities are independent" | No answer |
| 2612.19239, TeX | A real map exists exactly when the inequality is true | Doesn't mention the family |
| Hexagon 2611.00252, text | Cites the family and says it "did not compare F7 with the conjectured generalizations" | No test of the family |
| Hexagon 2612.01909, text | Says 2408.04741 "proved validity for some parameter ranges, without proving facetness" | Its own facets are a different family |
| Hexagon 2612.05294 and 2611.00946, text searched | The first cites the family | No results on it |

**Where I looked**
- INSPIRE: papers citing 2309.15145 (33), 2401.13029 (28), 2002.04558 (48) and 2612.19239 (0), by title.
- TeX searched for the family: 2409.17317, 2506.18086, 2609.22504, 2612.15705, 2611.41674, 2512.18726. Only the first cites it, with no result about it.
- arXiv: the 30 newest hits for each of five queries, by title.
- Zenodo: six exact queries. None matches "generalized toric" or cites 2408.04741. All ten or so records on holographic entropy inequalities were judged by title, four by description.
- Hexagon's search page, GitHub search, and three web searches.

**Gaps**
- INSPIRE's list for 2408.04741 itself timed out every time. PRIOR-WORK.md and REFEREE.md did get it (nine papers).
- GitHub search shows two task pages in `OpenRSI-Foundation/openrsi-physics` (`frontier-hec-even-family` and `frontier-hec-klein-bottle`) and a paper in `arhancanli/quantavane-bulk-entropy-inequalities` that cite 2408.04741. This session's permissions didn't let me open them. **Someone should read them before the rule is called new.**
- Naskar's 2026 PhD thesis (Northeastern, "Multipartite correlations in holography", cited by Hexagon 2611.00252) may discuss the family. I couldn't find a copy.

The third-party solver in Zenodo 24752793 was not downloaded or run.

## Code

In `referee-code-2/`. Each script runs in under a minute or two on one core.

| File | What it does |
| --- | --- |
| `common.py` | The family, from the source's definitions |
| `blind_star.py`, `rcm_lp.py`, `blind_u1.py` | Section 1 |
| `check_rule.py` | Sections 2 and 3 |
| `check_maps.py` | Section 4. It uses the author's `rcm.py` only for the term order of U2 and U3 |

## Added later the same day, not by the referee

- **Fix 1 above rests on a theorem that is FALSE.** 2611.21726 refutes the corollary of 2002.04558. [The report](REPORT.md) has the details. The referee's check of the proof isn't affected.
- The two `openrsi-physics` pages have been read. Neither covers this family.
