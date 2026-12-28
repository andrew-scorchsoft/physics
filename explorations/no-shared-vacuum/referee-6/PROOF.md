# Almost all points are loud, in every dimension from 3 up

> **Checked by [another referee](../referee-7/REPORT.md) on 28 December 2026: complete and right.** Its repairs aren't made here yet. The last bullet, "½ stays best", is too broad: it's right for lattices, but not if points carry independent random marks.

**28 December 2026. Written by the referee of [referee-4's section 3](../referee-4/REPORT.md). At the time of writing nobody had checked this version.** One AI agent, no specialist. The idea (walks of long links spread evenly) is referee-4's. What's changed: a sharper decay estimate removes the limit D ≤ 7, a trace on a box replaces pairs of walks and mass transport, and an approximation step removes the "interval-local" condition.

## Statement

ω is a Poisson sprinkling of density 1 in flat D-dimensional spacetime, **D ≥ 3**. 𝒟 is a symmetric relation on timelike pairs of points, given by a measurable recipe from ω that commutes with the connected Poincaré group. It may look at the whole web.

**Theorem.** *Suppose 𝒟 holds for some pair with positive probability. Let F ⊂ ω be random, with (ω,F) translation-invariant in law and no two points of F related by 𝒟. Then F is almost surely empty.*

**Vector version.** *Let the law of (ω, H, v) be translation-invariant, with v_x vectors in a Hilbert space H_ω, |v_x| ≤ 1, and ⟨v_x,v_y⟩ = 0 whenever 𝒟(x,y). Then the spatial mean V of the v_x is almost surely 0.* (F is the case H = ℂ, v = 1_F.)

## Set-up

P^{0,w} is the law of ω with points 0 and w added. q(s) = P^{0,w}(𝒟(0,w)) depends only on s = w² > 0. Fix

- H ≥ 0 bounded, supported in a compact part of (0,∞), with ∫Hq ds > 0
- χ ≥ 0 smooth, supported in (1,2)
- a(w) = R^{−(D−2)} χ(|w⁰|/R) H(w²), and Ā = a·q(w²).

So a is even, ∫a ≤ C and sup a ≤ CR^{−(D−2)}. C never depends on R.

**Local version of 𝒟.** Let B_r(x,y) be the ball of radius r round the midpoint, in the pair's rest frame. Let g_r(x,y) ∈ [0,1] be the chance of 𝒟(x,y) given the points in B_r(x,y), with the outside replaced by a fresh sprinkling. It's covariant, symmetric and has mean q. By martingale convergence, E|g_r − 1_𝒟| → 0 as r → ∞, for each s. Hence

    δ_r := sup_R ∫ a(w) E^{0,w}|g_r(0,w) − 1_𝒟(0,w)| dw ≤ C∫H(s) E|g_r − 1_𝒟| ds → 0.   (1)

(For links, take g_r = 1_𝒟 with r large, and δ_r = 0.)

Put A(x,y) = a(y−x)g_r(x,y). Let χ_b be a smooth even bump of size bR and total 1, Q = Ā * χ_b, and E = A − Q. Here A(x,x) = 0, and Q(x,x) = Q(0).

## Step 1: decay

Let ν_R be a(w)dw with lengths divided by R. Integrating over s = w² first,

    ν̂_R(p) = ½ ∫ds H(s) ∫dτ χ(|τ|) ρ^{D−3} e^{ip⁰τ} σ̂(ρ|**p**|),  ρ = (τ² − s/R²)^{1/2},

where σ̂ is the transform of the unit sphere S^{D−2} in D−1 dimensions. |σ̂(ξ)| ≤ C(1+|ξ|)^{−(D−2)/2}. So if |p⁰| ≤ 2|**p**| we're done. If |p⁰| > 2|**p**|, the phase p⁰τ + ρ **p**·n has τ-derivative at least |p⁰|/3 for large R, and integrating by parts gives any power. Therefore

    |ν̂_R(p)| ≤ C(1+|p|)^{−κ},  κ = (D−2)/2, uniformly in R.   (2)

No smoothness of H is used, so (2) holds with Hq for H too, and for Q (since |χ̂_b| ≤ 1).

**8κ = 4(D−2) > D for every D ≥ 3.** So m_k = ∫|ν̂_R|^k dp has m₈ ≤ C. Also m₂ = CR^D∫a² ≤ CR². By Hölder, m_k ≤ CR^{(8−k)/3} for 2 ≤ k ≤ 8. In the original units a closed walk of k links from 0 weighs at most CR^{−D}m_k. This holds for any mix of a, Ā and Q.

## Step 2: closed walks of 8 different points

Fix a word X₁…X₈ in {A, Q}. Let w₁,…,w₈ be the links, with Σw_i = 0, and let μ_R be the measure ΠX̃_i(w_i) on closed walks, where à = a and Q̃ = Q. Rescale lengths by R and multiply the mass by R^D. By (2) and dominated convergence its Fourier transform converges, so **μ_R → μ weakly, with its mass**. In μ, each A-link has law ν and each Q-link has law cν*χ_b. ν is a smooth multiple of δ(w²)dw, cut to 1 < |w⁰| < 2.

**Lemma.** *μ gives zero mass to walks in which (i) two A-links are parallel or antiparallel, or (ii) a corner lies on the straight line through an A-link that it doesn't belong to.*

*Proof.* Let f_m be the density of an m-fold convolution of link laws.

- *f₂ ∈ L^p for every p < 2.* Up to a constant, f₂(z) ≤ ∫δ(w²)δ(z²−2z·w)dw over 1 < |w⁰| < 2. Write w = λl_n with l_n = (±1,n). The λ-integral gives f₂(z) ≤ C|z²|⁻¹·|{n : |z²|/4 ≤ |z·l_n| ≤ |z²|/2}|. For D ≥ 4 this is at most C/|z|. For D = 3 it's at most C(|z²||z|)^{−1/2}. Both are in L^p locally for p < 2. So f₃ is too.
- *Hausdorff–Young with (2)* gives f₄ ∈ L², f₅ ∈ L^{8/3} and f₆ ∈ L⁴.
- So for m = 2, 3, 4, f_m and f_{8−m} are in dual spaces (4/3 and 4, 8/5 and 8/3, 2 and 2). Then f_m * f_{8−m} is continuous and equals f₈ everywhere, including at 0, where f₈(0) is the mass of μ.

(i) Mollify the condition Σw = 0. Fatou's lemma shows that the law of (w_i,w_j) under μ is at least ν(dw)ν(dw′)f₆(−w−w′). The masses agree, so the two are equal. Parallel pairs have zero ν⊗ν mass. (ii) A corner 1 step from an end of the link is case (i). Otherwise its position u from the end has 2 ≤ m ≤ 5, and in the same way (w,u) has law ν(dw)f_m(u)f_{7−m}(−w−u)du. A line has zero volume. ∎

**Good shapes.** Call a walk η-good if every two A-links have directions (up to sign) at least η apart, and, in rescaled units, no corner is within η of the C_r-long stretch of line around an A-link that it isn't on. For a link along l = (1,n), B_r lies in {αl + βl̄ + ⊥ : |α| ≤ C_rR, |β| ≤ C_r/R, |⊥| ≤ C_r} from one end. So two such regions for η-good links overlap in volume at most C(η,r)R^{−2}. (Each fixes one null coordinate to within C/R, and directions orthogonal to both are bounded.) Also, no corner lies in another link's B_r. Unless ω has a point in an overlap, the g_r on the A-links are independent. So

    |E Πg_r − Πq(w_i²)| ≤ C(η,r)R^{−2} on η-good walks.

The sets of bad walks are closed and shrink, as η → 0, to a set of zero μ-mass. By weak convergence, limsup_R of their μ_R-mass tends to 0 with η. Hence replacing Πg_r by Πq changes the total by o(1).

## Step 3: closed walks that repeat a point

Let the walk have v < 8 different points. Every link weight is at most CR^{−(D−2)}, and a link hanging on a tree integrates to C. The root integrates to |Λ| ~ R^D. Keep a connected set of links and bound the rest by the maximum.

- *No cycle.* Then v ≤ 5, and the total is at most CR^{D−(D−2)(9−v)} ≤ CR^{D−4(D−2)}.
- *A cycle of k ≥ 3 points.* At most CR^{−(D−2)(8−v)}m_k ≤ CR^{−(D−2)(8−v)+(8−k)/3}. For D ≥ 4 this vanishes, since (8−k)/3 ≤ 5/3 < 2. For D = 3 it vanishes if v ≤ 6. It also vanishes if v = 7 and k ≥ 6.
- *D = 3, v = 7, k ≤ 5.* The walk is two closed walks, of k and 8−k steps, sharing one point. At most CR^{−D}m_km_{8−k} ≤ CR^{8/3−D}.

All tend to 0 for D ≥ 3. [count.py](count.py) checks all 4,139 ways of repeating points: the worst exponent is 8/3 − D ([count.txt](count.txt)).

## Step 4: the norm on a box

Let Λ be a box of side LR and E_Λ the finite matrix E(x,y), x,y ∈ ω∩Λ. Let K = Ā − Q, as a convolution operator, and let 1_Λ be the restriction to Λ. Expand E_Λ⁸ into words. By steps 2 and 3, for fixed L, b and r,

    E tr E_Λ⁸ = tr(1_ΛK1_Λ)⁸ + o(1)   as R → ∞.

(The closed walks have total weight |Λ|·R^{−D}·O(1) = O(L^D).) As x⁸ is convex, tr(1_ΛK1_Λ)⁸ ≤ tr(1_ΛK⁸1_Λ) = |Λ|(2π)^{−D}∫|K̂|⁸dp. In rescaled units that is at most

    CL^D ∫(1+|p|)^{−8κ}|1 − χ̂(bp)|⁸ dp =: L^D ε(b),  with ε(b) → 0 as b → 0.

So limsup_R E‖E_Λ‖⁸ ≤ L^D ε(b).   (3)

## Step 5: back to F

Let v be as in the vector version. For x,y ∈ ω∩Λ,

    Σ Q(x,y)⟨v_x,v_y⟩ = Σ A(x,y)⟨v_x,v_y⟩ − Σ E(x,y)⟨v_x,v_y⟩.

- *First term on the right.* Σa·1_𝒟⟨v_x,v_y⟩ = 0. So by (1) it has mean size at most |Λ|δ_r.
- *Second term.* At most ‖E_Λ‖·N(Λ). By (3), its mean is at most C|Λ|(L^Dε(b))^{1/8} in the limit.
- *Left side.* R^D Q(Ru) converges uniformly to a continuous function Q_∞ of total c₀ = ∫ν^{(Hq)} > 0, which doesn't depend on b, supported in |u| ≤ C for b ≤ 1. By the mean ergodic theorem, R^{−D}Σ_{x∈ω∩RB}v_x → |B|V in mean square for each small box B. So R^{−D} times the left side has mean tending to E‖V‖²∫∫_{[0,L]^{2D}}Q_∞(y−x) ≥ E‖V‖²(c₀L^D − CL^{D−1}).

Fix L so large that the last bracket is at least c₀L^D/2. Let R → ∞, then b → 0, then r → ∞: E‖V‖² ≤ 0. For F, V is the density of F in the configuration, so its mean P(0 ∈ F) is 0. ∎

## What follows for states

Take **any** non-zero rule as in section 0 of [the main proof](../referee-2/PROOF.md), D ≥ 3, ω Poisson. Then:

1. In every homogeneous law of states, W(x,x) = ∞ at every point.
2. For almost every web, in every state, for every M, the share of points with W(x,x) ≤ M tends to 0.
3. In every homogeneous law of Weyl states, ⟨e^{isφ_x}⟩ = 0 at every point, if s²Δ ∉ 2πℤ for some pair with positive probability. This holds for almost every s.
4. For almost every web, in every Weyl state, for all M and ε, the share of points where φ_x has a distribution with Prob(|φ_x| ≤ M) > ε tends to 0.

*Proofs.* (1), (2): Lemma 3 and Corollary 1 of the main proof give a limit law in which F = {W(x,x) < ∞} has no two points with Δ ≠ 0. Use the Theorem there. Lemma 3 then gives P°(W(0,0) ≤ M) = 0 in the law we started from. (3): in the limit law, U_xΩ ⊥ U_yΩ for related pairs. Use the vector version with v_x = c_xU_xΩ, where the phase c_x makes ⟨Ω,v_x⟩ = |m_x|. Then ⟨Ω,V⟩, the mean of |m_x|, is 0. The set {|m₀| ≥ ε} is closed, so Lemma 3 carries this back. (4): for each s in (3), the cube argument gives share{|m_x(s)| ≥ ε} → 0 for all states at once. The largest possible share is an upper semicontinuous function of s, so Fubini applies. Take g ≥ 0 with g ≥ 1 on [−M,M] and ĝ continuous with compact support. Then Prob(|φ_x| ≤ M) ≤ ∫|ĝ(s)||m_x(s)|ds, whose average over points tends to 0 by dominated convergence. ∎

## What this doesn't do

- **D = 2.** Here κ = 0 and the method fails. Links in D = 2 are covered by [Jin, Kwan and Lichev](https://arxiv.org/abs/2501.12373), Theorem 1.1.
- **No rate.** The easy bound is that a linkless set with at least cn^{2/D} of n points exists for D ≥ 3 (n divided by the mean number of links, about n^{(D−2)/D}). The truth lies between that and o(n).
- **Webs that aren't Poisson.** ½ stays best, by the ℤ³ example.
