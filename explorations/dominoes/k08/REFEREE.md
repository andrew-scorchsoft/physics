# K08 / Q0109: referee report on section 5 of PRIOR-WORK.md

27 December 2026, by one fresh AI agent who had seen the claim and its short arguments. It re-derived everything from the TeX of arXiv:2408.04741 and wrote its own code. No specialist has checked it.

## Verdict

**The main claim holds, and there is a full proof below.** The superbalanced three-group member (α₁,α₂;β), all sizes odd, is true for every graph-model entropy exactly when α₁ = α₂, or when β = 1 and min(α₁,α₂) = 1.

| Statement in PRIOR-WORK.md | Verdict |
| --- | --- |
| Both star-graph formulas | PROVED for general sizes |
| (α,1;1) is cyclic plus (α−1)/2 copies of MMI | PROVED for every odd α |
| Mirror cases (α;β₁,β₂) | PROVED: the same inequality, term by term |
| More groups | PROVED for superbalanced members. It says nothing about members that are only balanced |
| Balanced (α,1;β), purifier in A: true exactly when t ≥ (α−1)/2 | **FALSE as written**, because it doesn't exclude β = 1. PROVED for β ≥ 3 |
| Balanced, purifier in C: false for every t | PROVED for α, β ≥ 3 |
| Balanced, purifier in B: t ≥ (α−1)(β−1)/(2(β+1)) is needed | PROVED as a necessary condition only |

**The correction.** If β = 1, the balanced (α,1;1) member is true exactly when t ≥ 0, wherever the purifier is. For example (3,1;1) at t = 0 is true, but the page's rule asks for t ≥ 1.

**What it's worth.** Every true superbalanced three-group member is a sum of toric (or cyclic) inequalities and MMIs that were already known. So this part of the family contains no new facet. It's a tidy side result and doesn't meet the bar.

## Set-up, checked against the source

From 2408.04741, eqs. (eq:a_i^+), (eq:inequality-gen-toric-extension) and (eq:2p1msuperbalance): x_i^± is the run of (n±1)/2 neighbours starting at x_i, in a cyclic group of odd size n. PRIOR-WORK.md copies these correctly.

Write D for left minus right. A, B, C have sizes α₁, α₂, β, and together they are pure. Sums run over all indices.

D = Σ S(a⁺b⁺c⁻) − Σ S(a⁻b⁻c⁻) − χ^A S_A − χ^B S_B − χ^C S_C

For a group of size n put u = (n+1)/2 and m = (n−1)/2, so u − m = 1. Of the n runs x_i⁺, exactly u contain a given party. Of the n runs x_i⁻, exactly m do.

**Superbalance.** For two parties x, y let N(x,y) be the sum of the coefficients of the terms that separate them. Balance with purifier y says N(x,y) = 0 for all x. So superbalance says N(x,y) = 0 for every pair.
- Two parties in one group: x_i⁻ runs are the complements of x_i⁺ runs, and a run separates two parties exactly when its complement does. The geometric terms cancel, and the extra terms never separate the pair.
- a in A, b in B: the geometric part is β[(u_A m_B + m_A u_B) − (m_A u_B + u_A m_B)] = 0, so χ^A + χ^B = 0.
- a in A, c in C: the geometric part is α₂[(u_A u_C + m_A m_C) − (m_A u_C + u_A m_C)] = α₂(u_A − m_A)(u_C − m_C) = α₂, so χ^A + χ^C = α₂. In the same way χ^B + χ^C = α₁.

These have one solution: χ^A = −(α₁−α₂)/2, χ^B = (α₁−α₂)/2, χ^C = (α₁+α₂)/2. It matches the source. Call the result Q(α₁,α₂;β). Swapping A and B changes nothing, so take α₁ ≥ α₂.

**Known results used.**
- The toric inequality for odd (α;β): Σ S(a⁺c⁻) ≥ Σ S(a⁻c⁻) + S_A (arXiv:2309.15145, restated in 2401.13029). At β = 1 it's the cyclic one, and (1;1) is trivial.
- MMI, and strong subadditivity (SSA).
- All of these stay true when several parties are merged into one.

On a star graph with weights w and total W, S(X) = min(w(X), W − w(X)). Zero weights are allowed. For strictly positive weights, add a small amount to each: S is continuous, so a strict violation survives.

## Proofs: the true cases

**α₁ = α₂ = α.** This is the source's own corollary. For each shift s = 0…α−1, merge a_i with b_(i+s). The toric (α;β) inequality for these α merged regions has extra term S_AB = S_C. Adding all α shifts gives every pair (i,j) once and α S_C, which is Q(α,α;β).

**(α,1;1).** Let k = (α−1)/2, and let b, c be the single regions. Then c⁻ is empty, b⁺ = b, b⁻ is empty and S_c = S(Ab), so

Q = Σ_i S(a_i⁺b) − Σ_i S(a_i⁻) + k S_A − k S_b − (k+1) S(Ab).

Merge b into a₁ in the cyclic inequality. That gives T ≥ 0, where T has the same runs, but b appears only in runs that contain a₁, and the extra term is −S(Ab).
- k of the runs of length k+1 miss a₁. Call them I.
- k of the runs of length k contain a₁. Call them J.
- I ↦ J = A∖I matches them one to one.

So Q − T = Σ_J [S(Ib) − S(I) + S(Jb) − S(J)] + k[S_A − S_b − S(Ab)], with I = A∖J. As IJ = A, this is

Q − T = Σ_J [S(IJ) + S(Ib) + S(Jb) − S(I) − S(J) − S(b) − S(IJb)],

which is k copies of MMI. So Q ≥ 0. ∎

## Proofs: the false cases

**(α,1;β) with α, β ≥ 3.** Give one a weight p = (β+1)/2, the other a's 0, b weight q = (β−1)/2, and each c weight 1. Then W = 2β.

| Term | The heavy a is in the run | It isn't |
| --- | --- | --- |
| S(a⁺ b c⁻) | p + 2q = (3β−1)/2, so S = (β+1)/2 | 2q = β−1, so S = β−1 |
| S(a⁻ c⁻) | p + q = β, so S = β | S = q = (β−1)/2 |

The heavy a is in (α+1)/2 of the a⁺ and (α−1)/2 of the a⁻. The geometric part is

β[(α+1)/2 · (p − q) + (α−1)/2 · (β−1−β)] = β[(α+1)/2 − (α−1)/2] = β.

With S_A = p, S_b = q and S_C = β, the extra terms on the right are (α−1)/2 · (q−p) + (α+1)/2 · β = −(α−1)/2 + (α+1)β/2. So

**Q = β + (α−1)/2 − (α+1)β/2 = −(α−1)(β−1)/2 < 0.** ∎

**(α₁,α₂;β) with α₁ > α₂ ≥ 3, any odd β.** Put m = α₂. Give one a weight p = (m+1)/2, each b weight 1, one c weight r = (m−1)/2, and everything else 0. Then W = 2m, p + r = m and p − r = 1.

| Term | a in, c in | a in, c out | a out, c in | a out, c out |
| --- | --- | --- | --- | --- |
| S(a⁺b⁺c⁻) | 2p+r, so r | 2p, so m−1 | p+r = m | p |
| S(a⁻b⁻c⁻) | p+2r, so p | p+r = m | 2r = m−1 | r |

Let U = (α₁+1)/2. The heavy a is in U of the a⁺ and U−1 of the a⁻. The heavy c is in v = (β−1)/2 of the c⁻ and missing from v+1. Each entry occurs m times, once for each b run. Since m−1 = 2r:

geometric part ÷ m = U[v(r−2r) + (v+1)(2r−r)] + (U−1)[v(m−p) + (v+1)(p−m)] = Ur − (U−1)r = r.

With S_A = p, S_B = m and S_C = r, the extra terms on the right are (α₁−m)/2 · (m−p) + (α₁+m)/2 · r = rα₁. So

**Q = mr − rα₁ = −(α₂−1)(α₁−α₂)/2 < 0.** ∎

Taking α₁ ≥ α₂, these four cases cover everything, so the main claim is proved. At β = 1 the first star gives 0, and at α₂ = 1 the second gives 0, as they must.

## The mirror cases

A pure state has S(X) = S(complement). In (α;β₁,β₂) the left-hand term S(a⁺b⁻c⁻) equals S(a⁻b⁺c⁺) for the complementary runs, and complementing is one to one on runs. The right-hand terms S(a⁻b⁻c⁻) are already symmetric. The extra terms are S_A, S_B, S_C in both. So the superbalanced (α;β₁,β₂) is Q(β₁,β₂;α): true exactly when β₁ = β₂, or when α = 1 and min(β₁,β₂) = 1.

## More groups

**Claim.** Take a superbalanced member with at least four groups, and any three of its groups that aren't all of one type. If the member is true, so is the superbalanced three-group member on those three.

**Proof.** Give every party of one other group G, of size g, zero weight. Entropies then don't see G.
- The runs of G drop out of each geometric term, so each remaining geometric term appears g times.
- Unions of groups go to unions of the remaining groups.
- N(x,y) for the remaining x, y doesn't change, so what's left is still superbalanced.

Repeat until three groups remain. The extra coefficients are then fixed, because the three equations above have one solution. So what's left is a positive multiple of the three-group member. ∎

So a true superbalanced member needs, for every two α groups and every β group, equal α sizes or (min α = 1 and β = 1), and the mirror condition. This rules out (3,1,1;3) and (3,1;3,1) for every superbalanced choice of χ. **It doesn't rule out versions that are only balanced.** It's a necessary condition: (3,3,1;1) passes it and is still open for some χ. If the three groups left are all of one type, everything cancels and nothing is learned.

## Balanced three-group members (α,1;β)

Solving the source's balance conditions leaves one free number t. The inequality is Q + t·I ≥ 0, where I is the mutual information of the two groups that don't hold the purifier.

| Purifier in | I | I on the first star |
| --- | --- | --- |
| A | S_b + S_C − S_A | q + β − p = β − 1 |
| B | S_A + S_C − S_b | p + β − q = β + 1 |
| C | S_A + S_b − S_C | p + q − β = 0 |

On that star Q = −(α−1)(β−1)/2. For α, β ≥ 3 this gives three necessary conditions: t ≥ (α−1)/2 for A, t ≥ (α−1)(β−1)/(2(β+1)) for B, and no t at all for C.

**Purifier in A, enough when t = k = (α−1)/2.** The extra terms become just S_C, so the claim is R = Σ S(a⁺ b c⁻) − Σ S(a⁻c⁻) − S_C ≥ 0. Merge b into a₁ in the toric (α;β) inequality, giving T ≥ 0. With I and J as before,

R − T = Σ_J Σ_j [S(I b c_j⁻) − S(I c_j⁻) + S(J b c_j⁻) − S(J c_j⁻)].

By purity S(J b c_j⁻) = S(I c̄) and S(J c_j⁻) = S(I b c̄), where c̄ = C∖c_j⁻ is a run of type c⁺. As j varies, c̄ takes each c⁺ once, so re-index it as c_j⁺, which contains c_j⁻. Each bracket becomes

[S(I b c_j⁻) − S(I c_j⁻)] − [S(I b c_j⁺) − S(I c_j⁺)] ≥ 0,

which is SSA. So R is toric plus kβ copies of SSA. Larger t only adds mutual information. ∎

**The gap.** For β = 1, Q ≥ 0 already, so every t ≥ 0 works. For t < 0, put a single edge between one party in each of the two groups in I. Every superbalanced combination vanishes there, because N(x,y) = 0, while I > 0. So the rule at β = 1 is t ≥ 0. The same edge shows t < 0 fails for every size and every purifier.

**Purifier in B stays open** between the star's bound and whatever can be proved. I found no error in the table of undecided cases, but I didn't settle any of them.

## Exact checks

Fresh code, whole numbers and fractions only, built from the source's definitions. It's a scratch script and isn't in the repo.
- Superbalance and the mirror identity, for all α₁ ≥ α₂ and β up to 9 with α₁α₂β ≤ 700.
- The first star formula on 16 members and the second on 30.
- The (α,1;1) identity, term by term, for every odd α up to 21.
- (α,α;β) as a sum of torics on the same range, and R as toric plus SSAs for α, β up to 9.
- Removing a group, on six members with four groups and four values of the free χ each.
- 600 random graphs with one to three inner vertices on each of six members proved true: no violation. That's only a sanity check.
- For purifier B, all stars with a and c weights up to 2 (b up to 4 for (3,1;3), 2 for the others). They need t ≥ ½ for (3,1;3), ½ for (3,1;5) and 1 for (5,1;3), so none beats the formula (½, ⅔, 1).

The page's example is right: (3,1;3) with a = (0,0,2), b = 1, c = (1,1,1) gives 20 against 22.

## Does the source already say this?

**Partly.** 2408.04741 proves the (α,α;β) case, and says the superbalanced (3,1;3) "by itself is an invalid inequality", with no graph and no reason beside it. Elsewhere it says members with no contraction map are "ruled out as invalid" by completeness, without listing which. It doesn't state (α,1;1), a general condition or a breaking graph. A commented-out authors' note in its TeX asks whether the superbalanced formula "always gives a true inequality".

PRIOR-WORK.md is right about the slip: the source cites its "purifier in A" formula for the balanced (3,1;3), but its numbers (−2, 2, 1) fit "purifier in B".

**We found no earlier statement of the condition.** Searched on 27 December 2026:
- INSPIRE: the nine papers citing 2408.04741, by title. I searched the TeX of five of them for the family: 2506.18086, 2409.17317, 2508.21823, 2412.05484 and 2501.17222. The last says it's "not known how many of the new inequalities are independent".
- arXiv: the 40 newest hits for holographic entropy inequalities, by title. I also searched the TeX of 2612.19239, 2611.21726, 2609.22504, 2610.33905, 2601.09987, 2601.09989, 2601.19979, 2309.06296 and 2401.13029.
- hexagonmath.org: abstract and reference pages, not full texts, of 2611.00252, 2611.00946, 2612.04363, 2612.01909 and 2612.05294. The last two are about other families and cite the source.
- Zenodo (25 newest matches, by title and description) and three web searches.

This was a brief search. A longer one is needed before anyone calls the result new. The (α,1;1) case and the group-removal step are easy enough that others may know them.
