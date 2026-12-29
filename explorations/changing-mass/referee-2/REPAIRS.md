# Repairs

*Written by the second referee on 28 December 2026. Nobody has checked these. Notation is that of [build/PROOF.md](../build/PROOF.md).*

## Repair 1. Theorem 6: the two end points

As written, the proof says that K can't depend on ξ_c when cell c holds no web point. That's false for the two corner cells, because a rule may read the labels of y and x themselves. **Fix:** put χ_c = 0 in the cells that contain y and x, and leave those cells out of S. Also set μ = m² outside the interval, in case the rule reads points there. The chains of cells that are lost have total area O(η²), so Step 3 gives the same limit. Nothing else changes.

**The bound can't be improved (a remark, not needed).** Allow the rule coordinates and the number m². Put K₀ = Σ_k (−1/ρ)^k Σ_{chains} Π(μ(z_i) − m²) Πg, with g = ½J₀(mτ) between neighbours. By Mecke's formula it's exact for every bounded μ. If the labels are independent signs m² ± Δ, two chains contribute only if they're the same chain. So E K₀² = Σ_k (Δ²/ρ)^k ∫Πg² = M_Δ, exactly. My simulation agrees ([bound.txt](bound.txt)).

## Repair 2. Corollary 8

Read the supremum as running over y ⪯ p ≺ q ⪯ x_j. A bound for G̃ when p is in I_j needs one more line: G̃(p,z) for p, z in I_j is at most ½I₀(√(m²+Δ)τ(I_j)), and G̃(p,q) = g(p,q) − ∫_{I_j}G̃(p,z)(μ−m²)(z)g(z,q)dz with g ≤ ½ then bounds it for every q. If p isn't in I_j then nothing in its future is. The rest stands.

## Repair 3. Proposition 4′, completed and simplified

The delicate last bracket isn't needed.

**Set-up.** Fix A. Choose, from A's order alone, a list Σ of rank assignments that reproduce that order and that contains the true one or its flip. Call a type (a set of relations to A) *good* if every member of Σ allows exactly one cell for it, and it's the same cell for all. Let r be any function on good cells that uses only A's order and labels, with |r| ≤ W, and r = 0 on every other type. So r(z) depends only on the type of z.

**Claim.** For p ≺ q let Q′(p,q) be the mean of ½Σ_k(−1/2ρ_B)^k Σ_{k-chains of good B points strictly between p and q}Πr over all ways of pairing their u's with their v's that leave each in a good cell. Then Q′ is a function of the order and r, and E[Q′(p,q) | A] = G_r(p,q), whatever cells p and q sit in, good or bad.

*Proof.* After a flip, which leaves chain sums alone, the listed cell of a good type is the true one. Let I_a be the part of A's u-strip a between u_p and u_q, and J_b the part of v-strip b between v_p and v_q. The good part of the interval (p,q) is the union of I_a × J_b over good (a,b). This is true even if p or q shares a strip with it. So:

- whichever way u's from the I_a are paired with v's from the J_b, every point lands inside (p,q). "Inside the interval" is no restriction, and nobody needs to know where p and q sit in their strips
- given A, the good B points in (p,q) are a sprinkling of that union. Given the set of their u's and the set of their v's, each allowed pairing is equally likely, because the density is constant on the union
- whether two points form a chain after pairing depends only on the ranks of their u's and v's. So Q′ depends only on how many u's lie in each I_a, how many v's lie in each J_b, the good set and r. The first two are read from the types of the good B points that the order puts between p and q.

So Q′ is the conditional mean of the chain sum C_B(r; p,q), given A and those two sets. Its mean is G_r, since E C_B(r) = G_r and bad points carry r = 0. ∎

Now put X′ = Σ_k(−1/ρ_B)^k Σ_{chains of all B points}Π(μ − r)ΠQ′. Given A, the factors use disjoint open intervals, so they're independent, and Theorem 2(b)'s argument gives E X′ = G_μ. **So X′ is exact from order and labels alone.**

**Two warnings.**

1. The bare statement of 4′ ("there's an exact rule that uses only order") was never in doubt: Rule U already is one. What's at stake is whether a rule with a *local* reference can be made order-only.
2. As built, X′ isn't quiet at a uniform mass, because bad cells carry r = 0 and so leave a remainder of size m². Twin points make bad cells at a positive density. This can be patched: if all the labels of A are equal, use U, otherwise X′. The choice depends only on A, so exactness survives. But that patch does nothing for a mass that's nearly uniform. Rule X from the order alone has **not** been shown to be as quiet as the simulated rule X.

## Repair 4. Theorem 5(b): the order fixes the ranks, up to a flip

**Lemma.** Let σ be a uniformly random permutation of N, and P its order (i below j if i < j and σ(i) < σ(j)). With probability 1 − O(1/N), every way of giving P ranks in u and v is σ or its flip, up to swapping pairs of twins that sit next to each other in both ranks. So after a flip if needed, no rank moves by more than 1.

*Proof.* An *interval* is a set of k consecutive ranks in u that is also consecutive in v. The expected number of size k is (N−k+1)²k!(N−k)!/N! = (N−k+1)²/(N choose k). For k = 3 and k = N−1 that's at most 6/N and 4/N·(1+o(1)), and the sum over 3 ≤ k ≤ N−1 is O(1/N). So take a σ with no interval of size 3 to N−1, and N ≥ 6.

Ways of ranking P correspond to transitive orientations of its incomparability graph H ("left of"). By Gallai's theorem (1967) these are found from the modular decomposition of H: a prime node has two orientations, which are each other's reverse, and the choices at different nodes are independent. Every strong module of H is an interval of σ. So here every strong module other than the whole has size 1 or 2. The whole can't split as a disconnected graph or as the complement of one. Either would cut σ into two intervals, and the larger has size between N/2 ≥ 3 and N−1. So the top node is prime and gives only the flip. The rest are pairs. A pair of related points has no freedom, and a pair of unrelated ones can be swapped, which moves each rank by 1. ∎

I checked the count by brute force: all 22 such orders with N = 5, all 154 with N = 6, and 29 of the 1,194 with N = 7 have exactly 2·2^(twin pairs) rankings, with ranks moved by at most 1 ([checks.txt](checks.txt)). *(Gallai's theorem and the fact about strong modules are quoted, not proved. I haven't opened Gallai's paper.)*

**The rest of 5(b), written out.** Let δ_N be the largest distance, in scaled ranks, from a cell to its nearest point, plus the largest gap between scaled ranks and coordinates. δ_N → 0 in probability. Suppose μ doesn't increase with v. Then the grid made monotone in the true direction lies between the infimum of μ over the 2δ_N-ball at (u,v) and sup{μ(u′,v−2δ_N): |u′−u| ≤ 2δ_N}. Both tend to μ wherever μ is continuous, so almost everywhere, and hence in L¹. The direction chosen changes the grid no more than the true one, so its grid also tends to μ in L¹. f(N,N)/2 is the Born series of that grid with weight N²/(2ρs) → V/2 per step, and is continuous in L¹. So M → G_μ in probability. Finally |M| ≤ ½L_N(−W/2ρ) ≤ ½I₀(√(2WN/ρ)), whose fourth moment is bounded as ρ → ∞ at fixed τ. So the squared error is uniformly integrable, the event of probability O(1/N) costs nothing, and E|M − G_μ|² → 0. ∎

**"Monotone" must mean the same way in every row.** If the mass goes up and then down in both light-cone directions, the envelope step doesn't vanish and M tends to the wave of the *wrong* background. Leaving the envelope step out gives a rule that converges for every background that's continuous almost everywhere, by the same proof, but Lemma 5's noise bound no longer covers it.
