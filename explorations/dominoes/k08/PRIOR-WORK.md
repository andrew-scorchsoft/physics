# K08 / Q0109 and Q0100: prior work

Questions: which generalised toric entropy inequalities are true (Q0109, from arXiv:2408.04741), and can the impossible bit strings always be dropped (Q0100, from arXiv:2403.13283)?

Search done on 27 December 2026 by one agent. No solver was built or run. The small exact checks marked "we checked" were done by the same agent in a scratch script that isn't in the repo. Nobody else has checked this page.

## Verdicts

- **K08, the tool: KNOWN.** Its kill condition is met. A public script already takes an inequality and returns either an exact map or an exact breaking graph: `cut_certificate.py` in [Zenodo 24752793](https://zenodo.org/records/24752793), 2 December 2026. It's meant for small left-hand sides, is not refereed, and wasn't used on the toric family. We read it but didn't run it.
- **Q0100: KNOWN, answered both ways by the same record.** Yes if the distinct left-hand terms have equal coefficients. No in general: it gives explicit inequalities where dropping the strings matters. We checked both counterexamples by exhaustion. Still open: whether it ever happens for a facet.
- **Q0109: PARTLY.** We found no later paper that settles it. But the paper's own evidence that some members fail is no longer sound (section 2). Our short hand arguments seem to settle the main three-group case (section 5). They need a fresh referee.
- **None of this meets the bar.** It's a specialist gain.

## 1. The theorem: arXiv:2612.19239 (Grimaldi, Headrick, Hubeny, Shteyner, v1, 11 December 2026)

Read in full, TeX.

**Set-up.** Σₙ αₙ S(Xₙ) ≥ Σₙ βₙ S(Yₙ), with αₙ, βₙ > 0, m_L terms on the left and m_R on the right. Parties run over i ∈ [N+1], and N+1 is the purifier. Occurrence vectors: x⁽ⁱ⁾ₙ = 1 if i ∈ Xₙ, else 0; y⁽ⁱ⁾ₙ = 1 if i ∈ Yₙ, else 0. So the purifier sits at zero on both sides.

**Real contraction map (rCM).**
- Domain and codomain: f: {0,1}^{m_L} → [0,1]^{m_R}.
- Boundary conditions: f(x⁽ⁱ⁾) = y⁽ⁱ⁾ for all i ∈ [N+1].
- Contraction: ‖f(x) − f(x′)‖_β ≤ ‖x − x′‖_α for all x, x′.
- Norms: ‖x‖_α = Σ αₙ|xₙ| and ‖y‖_β = Σ βₙ|yₙ|.
- It's enough to check strings that differ in one place n: ‖f(x) − f(x′)‖_β ≤ αₙ.

A fractional map (fCM) is the same with rational values. An integral map (iCM) has codomain {0,1}^{m_R}.

**Results.**
- An inequality with an rCM is true ("HEI").
- Theorem: "Every HEI admits an rCM." Corollary: "Every rational HEI admits an fCM."
- Together: true exactly when an rCM exists. It doesn't matter how terms are split or merged.

**Kind of programme.** "Finding one for a given entropy inequality is a convex program", of feasibility type. They say it "can be written as a linear program". They give no sizes, no code and no timings. The size count is ours, for one variable per string and right-hand term, plus one helper per edge and right-hand term:

| Item | Number |
| --- | --- |
| Values f(x)ₙ | 2^L · R, less the fixed ones |
| Cube edges | L · 2^(L−1) |
| Helpers for the absolute values | L · 2^(L−1) · R |

Symmetry helps. They note that if a map exists, one with the inequality's full symmetry exists too.

**How failure gives a breaking graph.** Vertices are {0,1}^{m_L}, edges join strings that differ in one place, and party i sits at x⁽ⁱ⁾. If no rCM exists there are edge weights λ ≥ 0 with

Σ_e d(e)λ(e) < Σₙ βₙ S_λ(Yₙ), where d(e) = αₙ for an edge in direction n.

Each coordinate cut bounds a left-hand entropy, so Σₙ αₙ S_λ(Xₙ) ≤ Σ_e d(e)λ(e), and the inequality fails on that graph. The weights are the dual variables of the same programme. Rational coefficients give rational weights. They assume the x⁽ⁱ⁾ are distinct; if two agree but the y's don't, one edge between those parties breaks the inequality.

**Do the physical strings suffice?** Yes, for real maps. A string is non-realizable if xₙ = xₙ′ = 1 for disjoint regions, or xₙ = 1 and xₙ′ = 0 for Xₙ ⊂ Xₙ′, or xₙ ≠ xₙ′ for equal regions.
- An rCM on realizable strings alone already proves the inequality.
- "Given an HEI in unit form, any realizable rCM may be extended to a full rCM", and the same for fCMs.
- What it leaves open: "We do not know if a realizable iCM can similarly always be extended to a full one."
- It also asks whether any facet has no iCM.

On a proper subset of the cube, check all pairs, or show that shortest paths stay inside it.

**It contradicts 2506.18086.** That paper's Theorem 4.1 says an inequality with whole-number coefficients is true exactly when a 0/1 map exists. To be fair, a footnote in its July 2026 version allows for changing the presentation by splitting terms or multiplying all coefficients, and says a different map may then appear. Read that way, 2611.00252 finds its results consistent with the claim. Either way, finding no 0/1 map at the coefficients as written doesn't make an inequality false. The counterexample is S₁ + S₂ + S₃ + S₁₂₃ ≥ S₁₂ + S₁₃. At the string 0001 the output must be within distance 1 of all four corners of a square. Only (½,½) works.

## 2. The family: arXiv:2408.04741 (Bao, Furuya, Naskar)

TeX of the current arXiv version read, sections 2, 4, 5 and 6.

**Indices.** There are n_α groups A_s = {a_(i,s)}, i = 1…α_s, and n_β groups B_t = {b_(j,t)}, j = 1…β_t. All α_s and β_t are odd. Indices are cyclic within a group. Σα_s + Σβ_t = N+1, so one region is the purifier. Runs of neighbours:

a_i^± = a_i a_{i+1} … with (α ± 1)/2 members.

So for a group of size 1, a⁺ is the region and a⁻ is empty.

**The (α₁,…;β₁,…) conjecture.**

Σ_{i,j} S(a⁺_{i₁}…a⁺_{i_{nα}} b⁻_{j₁}…b⁻_{j_{nβ}}) ≥ Σ_{i,j} S(a⁻_{i₁}…a⁻_{i_{nα}} b⁻_{j₁}…b⁻_{j_{nβ}}) + "non-geometric terms"

The extra terms are integer multiples χ of entropies of whole groups and unions of groups. There are 2^(nα+nβ−1) − 1 of them. The paper fixes them by balance (nα+nβ−1 conditions) or superbalance ((nα+nβ) choose 2 conditions).

**Three groups (A, B; C) of sizes (α₁,α₂;β).** The superbalanced choice is unique:

Σ S(a⁺b⁺c⁻) − Σ S(a⁻b⁻c⁻) ≥ −((α₁−α₂)/2) S_A + ((α₁−α₂)/2) S_B + ((α₁+α₂)/2) S_C

Balanced choices keep one free number χ^C:

| Purifier in | χ^A | χ^B |
| --- | --- | --- |
| A | α₂ − χ^C | −(α₂ − χ^C) |
| B | −(α₁ − χ^C) | α₁ − χ^C |
| C | α₂ − χ^C | α₁ − χ^C |

**What they prove.**
- (α,…,α;β,…,β), with the single extra term α^(nα−1) β^(nβ−1) S(A₁…A_{nα}). These are sums of ordinary toric inequalities, so they're not new facets.
- One more: the balanced (3,1;3) with extra terms −2S_A + 2S_B + S_C and the purifier in B. A computer found a 0/1 map, but the map isn't printed. The text cites the "purifier in A" formula for it, while the numbers fit the "purifier in B" row. We think that's a slip.

**What they say fails, and why.** Two statements:
- "Some conjectures failed to produce a valid contraction map. By the completeness argument, they are ruled out as invalid." That argument is about 0/1 maps, and 2612.19239 shows that a missing 0/1 map proves nothing. No failing parameters are listed.
- The superbalanced (3,1;3) "by itself is an invalid inequality". No graph is given.

So the evidence was "no 0/1 map", never an explicit breaking graph.

**Special cases.** These come from arXiv:2309.15145 and are facets by arXiv:2401.13029, whose statements we copied.
- **Toric** is nα = nβ = 1, with m, n odd and not both 1: Σ S(A_i⁺B_j⁻) ≥ Σ S(A_i⁻B_j⁻) + S(A₁…A_m).
- **Cyclic** is toric with n = 1.
- **Projective plane is not in the family.** 2408.04741 leaves its generalisation for later. For m ≥ 2, with A_i^(k) meaning k neighbours from i:

  ½ Σ_{j=1}^{m−1} Σ_{i=1}^{m} [S(A_i^(j) B_{i+j}^(m−j)) + S(A_i^(j) B_{i+j+1}^(m−j))] + (m−1) S(A₁…A_m) ≥ Σ_{i,j=1}^{m} S(A_i^(j−1) B_{i+j}^(m−j))

## 3. The dropped strings: arXiv:2403.13283 (Bao, Naskar) and after

**The exact question.** For all known valid inequalities, "contraction maps exist regardless of whether unphysical bitstrings are included". Including them doesn't fix "any single additional bit". So "the contraction conditions following from unphysical bitstrings are always strictly weaker than the rest, and thus redundant. We leave the proof of this statement for future work."

**The answer: Zenodo 24752793**, "Extending contraction proofs of holographic entropy inequalities" (anonymous, AI-assisted, not refereed; read in part).

| Case | Result | Our check |
| --- | --- | --- |
| Distinct left-hand terms with equal coefficients | One fixed map from the cube onto the realizable strings extends every 0/1 map, unchanged (Theorem 3.1a) | Read the proof. The map worked on 1,500 random families |
| Unequal coefficients, repeated terms merged | False. Left (1,2,1,1,1), right (1,1,1): a map on realizable strings, none on the full cube (Proposition 5.1) | Exhaustive: 0 maps |
| Unit form, a repeated term split into separate bits | False. Left 2,1,1,1, right 1,1: no 0/1 map on the split cube (Proposition 5.2) | Exhaustive: 0 maps |

The third row is a "no" to the question 2612.19239 leaves open, because in unit form the merged map is the realizable map. 2612.19239 doesn't cite this record.

**What's left:** neither example is a facet. The record lists "does this occur for facets?" as open, along with whether the facet F7 has an unscaled full-cube map.

## 4. Other work we found

**On when 0/1 maps are enough**

These are preprints on hexagonmath.org, and we found no sign of refereeing. The first says it was produced by large language models.
- [2611.00252](https://hexagonmath.org/2611.00252v1) (Hippeläinen, November 2026): true inequalities with no 0/1 map until all coefficients are multiplied, including a superbalanced six-party one. It has the 2612.19239 counterexample as its eq. (6.12). It says it did not test the generalised toric family.
- [2611.00946](https://hexagonmath.org/2611.00946v1) (same author): the multiplier can be as large as you like. It already says that real-valued maps "form a linear program" and that a solution proves the inequality.
- [2612.04363](https://hexagonmath.org/2612.04363v1) (Thirumal, December 2026): an eight-party **facet** with no 0/1 map, even on realizable strings. That answers the other open question in 2612.19239.

**Public code**

| Code | What it does |
| --- | --- |
| Zenodo 24752793, `cut_certificate.py` | Real maps by linear programme (SciPy HiGHS), exact rational check, exact min-cut check of a breaking graph |
| [SergioHC95/Holographic-Entropy-Cone](https://github.com/SergioHC95/Holographic-Entropy-Cone) | 0/1 maps with a chosen multiplier (SAT solver). Complete facets up to 5 parties; 88,161 listed facet classes for 6, not complete |
| [ahippelainen/unscaled-contraction-public](https://github.com/ahippelainen/unscaled-contraction-public) | Maps and SAT files for the first two papers above |

**The maths behind it.** This is extending a 1-Lipschitz map from a few points of a weighted cube to all of it, with values in ℓ₁. The dual is a sum of minimum cuts. The nearby subject is the 0-extension problem and multiflow duality (Karzanov, Chepoi, Hirai). One quick search found nothing there on this exact problem. We didn't open those papers, so this part of the search is thin. The Zenodo record uses a lattice extension theorem of Chandgotia, Pak and Tassy for two right-hand terms.

**Where we looked.**
- INSPIRE: everything citing 2408.04741 (9), 2403.13283 (17), 2506.18086 (9), 2309.06296 (49) and 2601.09987 (11). 2612.19239 has no citations there yet. The list for 2204.03192 timed out.
- arXiv abstracts, Zenodo, GitHub, Hexagon and general web search. We judged most papers by title.
- We found nothing that settles more of the generalised toric family.

## 5. Which members are still undecided

**Our own hand arguments. [An AI referee](REFEREE.md) has since proved them for all odd sizes.** Superbalanced three-group members, taking α₁ ≥ α₂. The mirror cases (α;β₁,β₂) follow by swapping the two sides.

| Member | Status | Why |
| --- | --- | --- |
| (α,α;β) | True | 2408.04741 |
| (α,1;1), every odd α | True | Cyclic inequality with b merged into a₁, plus (α−1)/2 copies of MMI. Identity checked for α = 3, 5, 7, 9 |
| (α,1;β), α ≥ 3, β ≥ 3 | False | Star graph: one a has weight (β+1)/2, b has (β−1)/2, each c has 1. Left minus right = (α−1)(1−β)/2 |
| (α₁,α₂;β), α₁ > α₂ ≥ 3 | False | Star graph: one a has weight (α₂+1)/2, each b has 1, one c has (α₂−1)/2. Left minus right = −(α₂−1)(α₁−α₂)/2 |

We checked both star formulas exactly on 27 members. If they're right, the superbalanced (α₁,α₂;β) is true exactly when α₁ = α₂, or when β = 1 and the smaller α is 1.

Example: (3,1;3) with weights a = (0,0,2), b = 1, c = (1,1,1) gives 20 on the left (18 + S_A) and 22 on the right.

**More groups.** Give every region in one group zero weight. What's left is a multiple of the member without that group. So a superbalanced member can only be true if all its three-group parts are. That kills (3,1,1;3) and (3,1;3,1) for every superbalanced choice of χ, but not for choices that are only balanced.

**Balanced three-group members of type (α,1;β).** Write the extra terms as the superbalanced ones plus t copies of a subadditivity.
- Purifier in A, β ≥ 3: true exactly when t ≥ (α−1)/2. At that value it's toric plus strong subadditivities. For β = 1 the rule is t ≥ 0. (An earlier version of this page left out β ≥ 3. That was FALSE: (3,1;1) at t = 0 breaks it. [The referee](REFEREE.md) found it.)
- Purifier in C, with α, β ≥ 3: false for every t, by the same star.
- Purifier in B: the star needs t ≥ (α−1)(β−1)/(2(β+1)). This is where the gaps are.

**The smallest undecided cases we could write down.** All pass every star graph with weights 0, 1 and 2.

| Case | Parties | L | R | Strings 2^L | Values 2^L · R |
| --- | --- | --- | --- | --- | --- |
| U0: balanced (3,1;3), claimed true, map not printed | 6 | 10 | 11 | 1,024 | 11,264 |
| U1: superbalanced (3,3,1;1), t = 1 | 7 | 12 | 13 | 4,096 (2,048 realizable) | 53,248 |
| U2: balanced (3,1;5) | 8 | 16 | 17 | 65,536 | 1,114,112 |
| U3: balanced (5,1;3) | 8 | 16 | 17 | 65,536 | 1,114,112 |

L and R count distinct terms after moving negative ones across. All strings are realizable except in U1. Written out, with sums over every index:
- **U0:** Σ S(a_i⁺ b c_j⁻) + 2S_A ≥ Σ S(a_i⁻ c_j⁻) + 2S_b + S_C, i and j = 1…3, purifier b.
- **U1:** Σ S(a_i⁺ b_j⁺ c) + S_A + S_B + 2S_AB ≥ Σ S(a_i⁻ b_j⁻) + S_AC + S_AD + 2S_c + 5S_d, i and j = 1…3. Here t counts copies of MMI taken away from a form that is (3,3;1) plus three MMIs, so t ≤ 0 is true. Stars rule out t = 3/2 and above. Only t = 1 is open among whole numbers.
- **U2:** Σ S(a_i⁺ b c_j⁻) + 2S_A ≥ Σ S(a_i⁻ c_j⁻) + 2S_b + S_C, i = 1…3, j = 1…5, purifier b.
- **U3:** Σ S(a_i⁺ b c_j⁻) + 3S_A ≥ Σ S(a_i⁻ c_j⁻) + 3S_b + 2S_C, i = 1…5, j = 1…3, purifier b.

Five-group members such as (3,1,1,1;1) have only 6 parties, but five free χ. The question there is a region, not a yes or no. We didn't map it.

**Size.** U0 and U1 look small. U2 and U3 have 524,288 cube edges and about 8.9 million helper variables, so use the symmetry.

## 6. Test data for a solver

**True.** The first eight are the complete list of five-party facet types, copied from the SergioHC95 data (commit 695490a). Digits are parties and numbers in front are coefficients.

| Name | Inequality |
| --- | --- |
| Subadditivity | 1 + 2 ≥ 12 |
| MMI, toric (3;1) | 12 + 13 + 23 ≥ 1 + 2 + 3 + 123 |
| MMI, lifted | 12 + 134 + 234 ≥ 1 + 2 + 34 + 1234 |
| L5 R6 | 123 + 124 + 135 + 234 + 235 ≥ 1 + 23 + 24 + 35 + 1234 + 1235 |
| L7 R9 | 14 + 23 + 125 + 135 + 145 + 245 + 345 ≥ 1 + 2 + 3 + 4 + 15 + 45 + 235 + 1245 + 1345 |
| L7 R9, one 2 | 2·123 + 124 + 125 + 134 + 145 + 235 + 245 ≥ 12 + 13 + 14 + 23 + 25 + 45 + 1234 + 1235 + 1245 |
| L9 R10 | 123 + 124 + 125 + 134 + 135 + 145 + 235 + 245 + 345 ≥ 12 + 13 + 14 + 25 + 35 + 45 + 234 + 1235 + 1245 + 1345 |
| L10 R12, with 3s | 3·123 + 3·124 + 125 + 134 + 3·135 + 145 + 234 + 235 + 245 + 345 ≥ 2·12 + 2·13 + 14 + 15 + 23 + 2·24 + 2·35 + 45 + 2·1234 + 2·1235 + 1245 + 1345 |

**True, but with no 0/1 map as written.** A real solver must find a fractional map.
- 1 + 2 + 3 + 123 ≥ 12 + 13. At 0001 the output must be (½,½).
- 2·12 + 23 + 13 + 24 + 14 ≥ 2·1 + 2·2 + 3 + 123 + 4 + 124. This is two MMIs; it has a 0/1 map once the right side is split.
- U6 of 2611.00252, L 23 and R 13: all 15 pairs + ABC + DEF + all six 5-party terms ≥ 4(A+B+C+D+E+F) + ABCD + ABCE + ABCF + ADEF + BDEF + CDEF + 3·ABCDEF.

**False.** A solver must return a breaking graph.
- 12 + 13 ≥ 1 + 2. One edge between 1 and 2 breaks it (from 2612.19239).
- Superbalanced (3,1;3): Σ S(a_i⁺ b c_j⁻) + S_A ≥ Σ S(a_i⁻ c_j⁻) + S_b + 2S_C, L 10, R 11. The star above gives 20 against 22.
- Superbalanced (5,3;1), L 16, R 17. Star a = (0,0,0,0,2), b = (1,1,1), c = 1: the right side wins by 2.

## 7. What to do next

1. Don't build the tool from scratch. Test the public one on section 6, then on U0 and U1.
2. Get a fresh referee for section 5. It's short, and it covers most of Q0109 without any solver.
3. Update Q0100. What's left there is the facet question, which is narrower.

**Not done:** we read the public solver but didn't run it, because this session's permission settings blocked that. The answers in [REPORT.md](REPORT.md) come from our own code.
