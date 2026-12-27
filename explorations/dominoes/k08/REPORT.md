# K08 / Q0109: the undecided members, and a general rule

27 December 2026, by one AI agent. One AI referee [worked out the test cases first, then checked the general proof line by line](REFEREE-2.md). It holds. No specialist has checked it. The words and symbols are those of [PRIOR-WORK.md](PRIOR-WORK.md).

## Answers

| Case | Answer | Certificate |
| --- | --- | --- |
| U0: balanced (3,1;3), χ^C = 1 | TRUE. PROVED | Exact map on all 5,120 cube edges, and the identity below |
| U1: superbalanced (3,3,1;1), t = 1 | **FALSE. PROVED** | Star graph with one a of weight 3 and everything else below: 31 against 33 |
| U2: balanced (3,1;5), χ^C = 1 | TRUE. PROVED | Exact map on all 524,288 cube edges, and the identity below |
| U3: balanced (5,1;3), χ^C = 2 | TRUE. PROVED | Exact map on all 524,288 cube edges, and the identity below |

"Exact map" means a real contraction map whose levels are whole numbers, which the theorem in 2612.19239 allows.

**The general rule. PROVED.** For all odd α and β, the balanced (α,1;β) inequality with the purifier in B is true exactly when

χ^C ≤ (α+β)/(β+1), which is the same as t ≥ (α−1)(β−1)/(2(β+1)).

That's for any real χ^C. The source takes whole numbers, so there it means χ^C ≤ the whole part. When α or β is 1, some of the rows below have weight zero.

So the star graph's condition in PRIOR-WORK.md is not only needed, it's enough. U3 sits exactly on the line. U0 and U2 have room to spare: their lines are at 3/2 and 4/3.

**What it means for the family.** At the line, the inequality is a sum of inequalities that were already known: toric, cyclic, MMI and mutual information. Below the line you only add more mutual information. So this part of the family has no new facets. That follows from the sum below, for α and β of 3 or more. At α = 1 or β = 1 a member can be a known facet itself. This settles a corner of a specialist question. It doesn't meet the bar.

**A credit we got wrong. FALSE:** an earlier version said most of this was already known, because [2002.04558](https://arxiv.org/abs/2002.04558) proved that every independent holographic inequality except subadditivity is superbalanced. That theorem has been refuted by Ju and Czech ([2611.21726](https://arxiv.org/abs/2611.21726), 16 November 2026). Our referee and our search both missed that paper. We checked its counterexample ourselves ([superbalance_check.py](superbalance_check.py)): the inequality is true, isn't superbalanced, and is tight on a graph where A and B share mutual information 2. So "not superbalanced" no longer means "not a facet". Our result doesn't use the old theorem, so the proofs stand. The referee checked the sum, but nobody else has read this new wording.

**Has someone done it already?** We found no earlier example of the rule, the (3,3,1;1) failure or these sums (INSPIRE, arXiv, Hexagon, Zenodo and the web, 27 December 2026). We've now also read the two task pages in `OpenRSI-Foundation/openrsi-physics` that cite 2408.04741, and searched the rest of that repository's text. They're about other questions (facets for even numbers of parties, and Klein bottles) and say nothing on which members of this family are true. Still unread: a paper in `arhancanli/quantavane-bulk-entropy-inequalities`, and Naskar's 2026 thesis "Multipartite correlations in holography". So don't call it new yet.

## Proof of the rule

Write α = 2m+1, β = 2n+1 and r = m/(n+1). Everything is pure, so b is the complement of A and C together, and S_b = S_AC.

**Notation.** a⁻ and a⁺ are runs of m and m+1 neighbours in A. c⁻ and c⁺ are runs of n and n+1 neighbours in C. The rest of A after removing an a⁻ is an a⁺, and the same goes for C. Write p(X,Y) for the average of S(XY) over all runs of type X in A and type Y in C, with 0 for "nothing". So p(−,+) is the average of S(a⁻c⁺), and p(A,C) = S_AC = S_b.

**The target.** The left-hand term S(a⁺ b c⁻) equals S(a⁻c⁺), by taking the complement. So the inequality is

αβ [p(−,+) − p(−,−)] + (α−χ) p(A,0) − (α−χ) p(A,C) − χ p(0,C) ≥ 0.

**It's enough to prove it at χ* = (α+β)/(β+1).** Lowering χ adds copies of S_A + S_C − S_AC ≥ 0.

**The ingredients.** Each is a known inequality with some regions merged, averaged over every position.

| | Weight | Inequality | What it says after averaging |
| --- | --- | --- | --- |
| 1 | 1 | Toric on (C;A), b merged into one a | (m+1)β[p(−,+) − p(−,−)] − mβ[p(+,+) − p(+,−)] − p(0,C) ≥ 0 |
| 2 | r | Cyclic on C, a⁻ merged into one c | (n+1)p(−,+) + n p(0,+) − n p(−,−) − (n+1)p(0,−) − p(−,C) ≥ 0 |
| 3 | r | Cyclic on C, a⁺ merged into one c | (n+1)p(+,+) + n p(0,+) − n p(+,−) − (n+1)p(0,−) − p(+,C) ≥ 0 |
| 4 | 2nr | Cyclic on C, a⁻ merged into c_j and the matching a⁺ into c_(j+n) | n[p(−,+) + p(+,+)] + p(A,+) − n[p(−,−) + p(+,−)] − p(0,−) − p(A,C) ≥ 0 |
| 5 | r | MMI on a⁻, a⁺, C | p(A,0) + p(−,C) + p(+,C) − p(−,0) − p(+,0) − p(0,C) − p(A,C) ≥ 0 |
| 6 | 2nr | MMI on a⁻, a⁺, c⁺ | p(A,0) + p(−,+) + p(+,+) − p(−,0) − p(+,0) − p(0,+) − p(A,+) ≥ 0 |
| 7 | βr | Mutual information of a⁻ and c⁻ | p(−,0) + p(0,−) − p(−,−) ≥ 0 |
| 8 | βr | Mutual information of a⁺ and c⁻ | p(+,0) + p(0,−) − p(+,−) ≥ 0 |

- **Row 1.** The toric inequality is Σ S(c⁺a⁻) ≥ Σ S(c⁻a⁻) + S_C. Merge b into a_k and average over k. A given a⁻ contains a_k for m of the α choices, and then S(a⁻ b c⁺) = S(a⁺c⁻) and S(a⁻ b c⁻) = S(a⁺c⁺).
- **Row 4.** Going round a circle of 2n+1 places, a run of n+1 always contains place j or place j+n. Exactly one run contains both. A run of n never contains both, and exactly one contains neither.

**Add them up.** Use r(n+1) = m, so that r(2n+1)(n+1) = mβ.

| Term | Total | Comes to |
| --- | --- | --- |
| p(−,+) | (m+1)β + r(n+1) + 2n²r + 2nr = (m+1)β + mβ | αβ |
| p(−,−) | −(m+1)β − rn − 2n²r − βr | −αβ |
| p(+,+) | −mβ + r(n+1) + 2n²r + 2nr | 0 |
| p(+,−) | mβ − rn − 2n²r − βr | 0 |
| p(0,+) | 2nr − 2nr | 0 |
| p(0,−) | −2r(n+1) − 2nr + 2βr | 0 |
| p(A,+) | 2nr − 2nr | 0 |
| p(−,C) and p(+,C) | −r + r | 0 |
| p(−,0) and p(+,0) | −r − 2nr + βr | 0 |
| p(0,C) | −1 − r | −χ* |
| p(A,0) | r + 2nr = βr | α − χ* |
| p(A,C) | −2nr − r = −βr | −(α − χ*) |

The last three use 1 + m/(n+1) = (α+β)/(β+1) and α − χ* = 2m − r = βr. So the sum is exactly the target at χ*. ∎

**Above the line it fails.** Take the star with a₁ of weight n+1, b of weight n, every c of weight 1 and the other a's 0. The total weight is 4n+2.
- S_C = β, S_A = n+1 and S_b = n.
- S(a⁻c⁺) − S(a⁻c⁻) is 1 when a⁻ misses a₁, which happens for m+1 of the runs. It's −1 when a⁻ contains a₁, which happens for m of them.
- So left minus right is β + (α−χ)(n+1) − (α−χ)n − χβ = α + β − χ(β+1).

That's negative exactly when χ > (α+β)/(β+1). ∎

**How it was checked.** `general_rule.py` builds rows 1 to 8 from explicit regions, adds them in exact fractions, and compares with the target set by set, for every odd α and β up to 9. That only confirms the sizes it runs: the proof for all sizes is the table above. It also works out the star's minimum cuts exactly at the line and just above it. Everything agrees. The toric and cyclic inequalities are used as published (arXiv:2309.15145), not proved again here.

**It fits what we had.**
- At α = 1 the rule gives χ ≤ 1, which is the cyclic inequality on C. At β = 1 it gives χ ≤ (α+1)/2, which is t ≥ 0. [REFEREE.md](REFEREE.md) found the same.
- We found no disagreement with section 5 of PRIOR-WORK.md or with REFEREE.md. Between them, the superbalanced three-group members and the balanced (α,1;β) members are now all decided.

## U1 and its family

**U1 is false, and so is every t > 0.** Join the regions to one hub with weights a = (0,0,3), b = (1,1,1), c = 1 and d = 1. The total is 8.

| Left | Value | Right | Value |
| --- | --- | --- | --- |
| Σ S(a⁺b⁺c) = 6·2 + 3·3 | 21 | Σ S(a⁻b⁻) = 3·4 + 6·1 | 18 |
| S_A + S_B | 6 | S_AC + S_AD | 8 |
| 2 S_AB | 4 | 2S_c + 5S_d | 7 |
| **Total** | **31** | **Total** | **33** |

At t = 0 the same star gives 27 against 27, and each unit of t costs 2. So t > 0 always fails.

**t ≤ 0 is true.** The referee found a short proof at t = 0. For each shift s, merge a_i with b_(i+s). The superbalanced (3,1;1) on these three merged regions, with c as the single region, is true ([REFEREE.md](REFEREE.md)). Adding s = 0, 1, 2 gives the t = 0 member exactly. We also have an exact map. Lowering t only adds MMI. So this family is true exactly when t ≤ 0. PROVED.

**Why it was missed.** The earlier search only tried weights 0, 1 and 2. This star needs a 3.

## A side finding about 0/1 maps

**U0, U2 and U3 have no 0/1 map as written, with 2S_b (or 3S_b) as one term. PROVED**, by listing outputs. For U0, take the string where only S(a₀c₀c₁) is 1: none of the 2,048 possible outputs is close enough to all seven parties. `certify.py` repeats this for all three.

Split the repeated right-hand terms into separate copies and each has a 0/1 map. That fits the claim in 2408.04741 that a computer found one for U0. It's another example of what 2612.19239 warns about: a missing 0/1 map at the coefficients as written proves nothing.

## The solver

All written from scratch. Nobody else's solver was downloaded, opened or run.

| File | What it does |
| --- | --- |
| `rcm.py` | Builds the linear programme on symmetry orbits, solves it with HiGHS, and checks maps and graphs exactly |
| `unit_map.py` | Finds a 0/1 map after splitting the right side, then checks every cube edge in whole numbers |
| `decompose.py` | Looks for a proof as a sum of known inequalities, then solves it again in fractions |
| `general_rule.py` | Checks the proof above |
| `validate.py` | The test data |
| `certify.py check` | Checks every saved certificate again, in seconds |
| `certificates.json`, `map_U2.npz`, `map_U3.npz` | The certificates, about 161 kB |

**Test data from section 6.** All right, except one we didn't run.
- All eight facet types: exact maps. The one with 3s is fractional as written and 0/1 once split.
- The square: the programme gives ½, as it should. The two-MMI example is fractional as written and 0/1 once split.
- 12 + 13 ≥ 1 + 2 and the superbalanced (3,1;3): breaking graphs found by the programme, with cuts checked exactly.
- The superbalanced (5,3;1): the page's star gives 32 against 34.
- Not run: U6 of Hexagon 2611.00252. It has 23 left-hand terms, which is too many for this code.

**U2 and U3.** The full linear programme was too slow: ten minutes of HiGHS on U2 didn't finish, so we stopped it. A greedy search for 0/1 maps on the split form did work, looking only for maps symmetric under rotating one group. It took a few restarts, each under half a minute. The saved U3 map came from an earlier version of `unit_map.py` with other random choices, so a fresh run may find a different map. We checked both maps twice, the second time with separate plain code that rebuilds the inequalities from the text of PRIOR-WORK.md. That second script isn't in the repo.

## Still open

- Balanced three-group members (α₁,α₂;β) where neither α is 1. These matter more than we thought. Since the old theorem fell, a true one could be a new facet.
- Members with four or more groups, apart from the family of U1.
- The averaging trick in the proof turns a big inequality into about 15 numbers. It may work on those too. We didn't try.
