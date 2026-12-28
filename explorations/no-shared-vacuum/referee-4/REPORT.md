# Referee's report on the added theorems

28 December 2026. This checks everything in [referee-2/PROOF.md](../referee-2/PROOF.md) that its author added to the blind proof. One AI agent, who was told the claims. No specialist has checked this.

> **Citation corrected on 28 December 2026.** For links in two dimensions, cite Jin, Kwan and Lichev, [2501.12373](https://arxiv.org/abs/2501.12373), Theorem 1.1, which proves the one-direction case with a sharper bound. Section 3 has since been [checked](../referee-6/REPORT.md) and [widened](../referee-6/PROOF.md).

## Verdict

**The additions hold. PROVED, with small repairs.** I tried to break each step and couldn't. One extension (fermions) claims more than its proof gives. The other repairs are to wording, and one hypothesis is slightly too narrow.

**"At least half the points" is too weak for sprinklings. It's almost all of them.** For the link rule in any dimension from 2 to 7, on almost every web, in every state, the share of points with W(x,x) ≤ M tends to 0. The same holds in 3 to 7 dimensions for every rule in which Δ(x,y) depends only on the web between x and y. In a homogeneous state, W(x,x) is infinite at *every* point.

- For 3 to 7 dimensions the proof is mine, in [section 3](#3-almost-all-points). **Nobody has checked it.**
- For 2 dimensions the key fact is KNOWN: Chen, Pach, Szegedy and Tardos, on random points in the plane. They state it and leave the proof to the reader.
- One half is still the best constant for lattices.

## 1. Steps checked

| Step | Finding | Label |
| --- | --- | --- |
| **Th. 1, general k and a** | Right. k needn't be tied to a, and J needn't be self-adjoint. s may depend on (ω,k,a), which step 6 needs, because S, U and J still commute. | PROVED |
| **Th. 1, other webs** | Right. Only translations, one boost, finite density and simple points are used. | PROVED |
| **Step 4 with fading h** | Right, and uniform. On B^jK, y₊ ≥ cλ^j, 0 < y₋ ≤ Cλ^{−j} and y_⊥ is bounded. If z₋ > 0 then (y−z)² ≤ −c z₋λ^j + C(z) for all of B^jK at once. At most m terms, so the pairing goes to 0. | PROVED |
| **Step 4, edge cases** | Right. If z₋ = 0 and z₊ ≤ 0, or the reverse, or z = 0, then z lies in −Q̄, where nothing is claimed. Step 5 needs only z₊ ≤ y₊, which is true there. | PROVED |
| **Null pairs** | A null pair is covered unless it lies on one of B's own two null lines. Section 0 says "causally related". It should say "timelike related". | Repair 1 |
| **Remark, D ≥ 3** | Right. Countably many boosts are enough. | PROVED |
| **States with W(x,x) = ∞** | Right once ∞·0 is defined. | PROVED, repair 2 |
| **Corollary 1** | Right. Its last sentence needs "no null pairs" if ω isn't Poisson. | PROVED |
| **Lemma 2 (at most half)** | Right. It uses less than it says: (ω,F) need only be translation-invariant. The boost acts on ω alone. | PROVED |
| **Lemma 3 (compactness)** | Right. Relabelling is continuous in θ for fixed ω. The distance to the constraint set is a test function even when Δ is unbounded. The point count is upper semicontinuous and N dominates it. | PROVED |
| **Th. 2(a)** | Right. The law of r at a typical point is the same for every B^jν, and {r ≥ c} is closed. | PROVED |
| **Th. 2(b), Weyl** | Right. I checked the sign and size of the Weyl phase, positivity of K′, and the bordering by m. The 2πℤ exception is real: there the operators commute. 7/8 can be 1/√2, by Bessel's inequality: two orthogonal unit vectors can't both have overlap above 1/√2 with Ω. | PROVED |
| **Th. 3(a), cubes** | Right. The order of limits is right. The minimum-trace choice is compact and measurable. | PROVED |
| **One set of webs for all states** | Right. φ_M is a maximum over all states, so it depends only on ω. The bad set is a countable union over M and ℓ. No state is chosen before the web. | PROVED |
| **Th. 3(b), a true limit** | Right. The lower limit is at least M/2 for every M. | PROVED |
| **Th. 3(c), 3/64** | Right. The product state between cubes is positive. | PROVED, improved below |
| **Th. 3(d), recurrence** | Right. Shifting by b preserves the law, so F returns to C + kb infinitely often. It also covers rules that are non-zero only beyond some proper time. | PROVED |
| **R not containing 0** | "Take λ through the integers" isn't needed. The rescaled cube sums converge to a multiple of volume, so any convex R and real λ work. | Harmless |
| **Th. 4, formula and weights** | Right. | PROVED |
| **Th. 4(a), D = 4 links** | Right. w depends only on t, so all translations and rotations of space survive. The mean of the sum at x is at most about κ∫(2t)³e^{−t}dt plus a finite part. | PROVED |
| **Th. 4(b), D = 4 links** | Right. (y−O)² ≥ c_x\|y−x\| because x − O is timelike. | PROVED |
| **Th. 4, "g finite and increasing"** | Too narrow. A rule like 1/τ isn't covered. | Repair 3 |
| **Several and complex fields** | Right. F is then "every component finite". | PROVED |
| **Fermions** | Right only if the field has no spin index. For a Dirac field, a boost mixes the components and the normalised kernel isn't invariant. | FALSE as worded, repair 4 |
| **Spin, D ≥ 3** | Right. For each boost W(0,0) kills the eigenvector almost surely. A countable dense set of boosts is enough. | PROVED |
| **Fading rules** | Right for Th. 1, 2(a), 3(a), 3(b), as claimed. | PROVED |
| **Lattices** | Right, and reproduced below. | PROVED |
| **½ is best for lattices** | Right. A lattice vector of norm 1 is always a link, since a sum of two future causal lattice vectors has norm 0 or at least 2. | PROVED |

## 2. Lattice claims, recomputed

New code: [lattice.py](lattice.py), [lattice.txt](lattice.txt). NUMERICAL.

| Lattice | Integer boost? | Least mean W(x,x) |
| --- | --- | --- |
| ℤ², form t² − x² | None | 0.805, 0.862, 0.887, 0.896 for sides 8, 16, 32, 48. The value for the whole lattice is **0.914** |
| ℤ², form t² − 2x² (my extra test) | [[3,4],[2,3]] | 0.97, 1.14, 1.35, 1.44 for the same sides, still climbing |
| ℤ³, form t² − x² − y² | The one in the proof | 0.98, 1.17, 1.34, 1.50, 1.64 for sides 4 to 12, still climbing |

- **ℤ^{1,1} does escape.** It has three future links per point. The proof's formula gives a homogeneous state with W(x,x) = 3.
- **What matters is the boost, not the dimension.** The second row is also two-dimensional, but it has an integer boost, so it doesn't escape. The proof should say so.
- **Parity rule on ℤ³.** W = 1 on even points is allowed if odd points get ‖Δ‖²/4, which is 1.0, 3.5, 6.9 and 10.4 for sides 4 to 10.

## 3. Almost all points

Everything here is by this referee. **Nobody has checked it.**

A rule is *interval-local* if Δ(x,y) depends only on x, y and the points between them. Links qualify. So does any Green function built from chains, or as the inverse of an operator whose entries depend only on intervals: its (x,y) entry is a finite sum over chains from x to y.

**Theorem R.** *Let ω be Poisson, 3 ≤ D ≤ 7. Let 𝒟 be a symmetric relation on timelike pairs. It's covariant under the connected Poincaré group, interval-local, and holds for some pair with positive probability. Let F ⊂ ω be random, with (ω,F) translation-invariant in law, and with no two points of F related by 𝒟. Then F is almost surely empty.*

This answers question 2 in section 7 of the proof. No boost invariance of F is needed.

**Idea.** Take links of length about R. A walk of four of them can reach far more places than there are points, so it lands almost evenly. A set that avoids links can't avoid an even spread.

**Proof.** Take density 1. Let q(s) be the probability that 𝒟(0,w) holds, given points at 0 and w, with s = w² > 0. Pick smooth χ, H ≥ 0 with supp χ ⊂ (1,2), supp H compact in (0,∞) and ∫Hq ds > 0. Put

    a(w) = R^{−(D−2)} χ(|w⁰|/R) H(w²),  Ā = a·q(w²),  A(x,y) = a(y−x)·1[𝒟(x,y)].

Let ν_R be a(w)dw with lengths divided by R. Its mass is bounded, and it converges to a smooth measure ν on the null cone.

*Step 1 (decay).* |ν̂_R(p)| ≤ C(1+|p|)^{−κ} for all R, with κ = ½ if D = 3 and κ = 1 if D ≥ 4. To see it, write w/R = λ(±1, βn) with R²(1−β²) = σ. Then σ stays in a compact set, and the λ-integral is of a smooth function whose bounds don't depend on R. It gives at most C(1+|p⁰ ∓ βp·n|)^{−2}. Integrate over directions n. So m_k := ∫|ν̂_R|^k dp is bounded for k = 8, as 8κ > D. And m₂ = R^D∫a² ≤ CR². By Hölder, m_k ≤ CR^{(8−k)/3} for 2 ≤ k ≤ 8. In the original units, closed k-step walks weigh at most L_k = R^{−D}m_k, and a^{*k} ≤ L_k everywhere.

*Step 2 (smooth comparison).* Let Q = Ā * χ_b, where χ_b is a smooth even bump of size bR and total 1. Put E = A − Q. **Claim:** limsup_{R→∞} E° Σ_y |E⁴(0,y)| → 0 as b → 0.

Expand E⁴ into words X₁X₂X₃X₄ with each X_i = A or Q. Let W(0,y) be the sum of one word over y₁,y₂,y₃, and let W̄ be the same with every A replaced by Ā (a convolution).

- *Walks that revisit a point* have at least one more link than a tree needs. That link contributes at most CR^{−(D−2)}, and each tree link integrates to a constant. So they add CR^{−(D−2)}, which tends to 0.
- *Walks with five different points* (call the sum W_d). By Cauchy–Schwarz over |y| ≤ CR it's enough that R^D · E° Σ_y (W_d − W̄)² → 0. Expand the square into pairs of walks.
  - *Pairs that share j ≥ 1 middle points.* If j = 1 the pair splits into closed walks of i and 8−i steps, 2 ≤ i ≤ 6. So R^D L_iL_{8−i} ≤ CR^{8/3−D} → 0. If j = 2 there are three spare links and a cycle of k ≥ 3 steps. So R^D · R^{−2(D−2)}L_k ≤ CR^{−2(D−2)+5/3} → 0. If j = 3 we get CR^{D−4(D−2)} → 0.
  - *Pairs that share none* form closed 8-step walks. Each of the three terms of the square is R^{−D}∫(…)dμ_R, where μ_R is the measure of closed 8-step walks. The brackets are the joint probability J that the links marked A all satisfy 𝒟, or Πq over those links, or a mix. So we need ∫|J − Πq| dμ_R → 0.
  - *Good shapes.* Suppose no two of the eight links have directions within η, and no corner lies in another link's interval. Then any two links have relative rapidity at least 2 ln R − C(η). The volume of overlap of their intervals tends to 0, uniformly. 𝒟 on each link depends only on its own interval, so |J − Πq| → 0 uniformly.
  - *Bad shapes.* Fourier transforms and dominated convergence (step 1) show that μ_R, rescaled, converges weakly, with its mass, to the measure μ of closed 8-step walks on the cone. So it's enough that μ gives zero mass to walks with two parallel links, or a corner on another link's segment. For links i and j, μ is ν(dw)ν(dw′)f₆(−w−w′), with f₆ the density of ν*⁶. The part of ν*ν from pairs within η decreases to 0 almost everywhere as η → 0, and it's dominated by ν*ν, for which the integral is finite. For a corner m steps on, 2 ≤ m ≤ 5, μ is ν(dw)f_m(u)f_{7−m}(−w−u)du, and a segment has zero volume. (m = 1 or 6 means parallel links.) Closed neighbourhoods and weak convergence do the rest.

So each word is close to its convolution, and E°Σ_y|E⁴(0,y)| ≤ ∫|(Ā−Q)^{*4}| + o(1) ≤ 8‖Ā^{*4} − Ā^{*4}*χ_b‖₁ + o(1). Replace q by a smooth function close to it in ∫H|·|ds, at small cost in total mass. By step 1 the rescaled Ā^{*4} then converge in L², hence in L¹ as supports are bounded. So the norm tends to 0 with b, uniformly in large R.

*Step 3 (from walks back to F).* Let f = 1_F and ⟨g,h⟩ = E°g(0)h(0). E is symmetric. Cauchy–Schwarz and mass transport, used twice, give

    |⟨f,Ef⟩| ≤ ⟨f,E²f⟩^{1/2} ≤ ⟨f,E⁴f⟩^{1/4} ≤ (E°Σ_y|E⁴(0,y)|)^{1/4}.        (1)

No two points of F are related, so ⟨f,Af⟩ = 0 and ⟨f,Qf⟩ = −⟨f,Ef⟩. Now Q(w) = R^{−D}·(a continuous function of w/R that converges uniformly). By Wiener's ergodic theorem ΣQ(y)f(y) tends to c·d_F, where d_F is the density of F in the configuration, and c → c₀ > 0 doesn't depend on b. So ⟨f,Qf⟩ → c E[d_F²] ≥ c P°(0∈F)². Let R → ∞, then b → 0: P°(0∈F) = 0. ∎

**D = 2, links.** KNOWN. In light-cone coordinates a link is an empty upright rectangle. Chen, Pach, Szegedy and Tardos ([their paper](https://typeset.io/pdf/delaunay-graphs-of-point-sets-in-the-plane-with-respect-to-3g8piqnqxt.pdf), opened, remark after Theorem 3) say that the largest linkless subset of n random points is O(n (log log n)²/log n), with probability tending to 1. They prove it for both directions of link together, and leave the one-direction case to the reader as "a slight modification". I checked in outline that it works: use two digits per stage in their proof, the second to fix the direction, and take disjoint pairs. So F is empty here too. Other rules in D = 2: open, unless non-zero on every causal pair (3(d)).

### What follows

Take a rule that isn't zero, and either 3 ≤ D ≤ 7 and interval-local, or D = 2 and links.

1. **Theorem 2(a) becomes:** in any homogeneous law of states, W(x,x) = ∞ at every point, almost surely. (F = {W(x,x) < ∞} in the boosted limit is linkless, so p = 0 for every M.)
2. **Theorem 3(a) becomes:** the share of points with W(x,x) ≤ M tends to 0 for every M, for almost every web and all states at once.
3. **Theorem 2(b), for D ≥ 3, becomes:** in any homogeneous law of Weyl states, ⟨e^{isφ_x}⟩ = 0 at every point, for every s with s²Δ ∉ 2πℤ for some pair. *Proof:* (1) works for vectors v_x with |v_x| ≤ 1 in place of f. In the boosted limit take v_x = c_xU_xΩ, with c_x the phase that makes c_x⟨Ω,U_xΩ⟩ = |m_x|. Related pairs are orthogonal, so ⟨v,Av⟩ = 0. The mean ergodic theorem gives ⟨v,Qv⟩ → c·E‖V‖², where V is the spatial mean of v. So V = 0, and the mean of |m_x| = ⟨Ω,V⟩ is 0. Lemma 3 carries |m₀| ≥ ε back from the limit. ∎
4. **Theorem 3(c), for D ≥ 3, becomes:** for every M and ε, almost all points have Prob(|φ_x| > M) ≥ 1 − ε. Run the cube argument with |m_x| ≥ ε for almost every s. Then average over s with a non-negative function that is at least 1 on [−M,M] and has a continuous, compactly supported Fourier transform.

**Rules that aren't interval-local.** CONJECTURE: the same. A finite reach in the pair's rest frame is covered by the same proof. For a rule that looks at the whole web, one also has to show that the other corners of the walk don't disturb it. I haven't done that. A bipartite rule can't be made this way from the web alone: a covariant colour for each point would be constant, by the mixing in Lemma 2.

**Webs that aren't Poisson.** One half stays best, because of ℤ³.

### Numbers

[linkless.py](linkless.py), [linkless.txt](linkless.txt). NUMERICAL. One sprinkling of a causal diamond per row. The "at most" column is a true bound for that sample, up to rounding: |F| ≤ λ_max(J − A), with J all ones and A any symmetric matrix on the links. The "at least" column is a linkless set we found.

| Points | D = 2 | D = 3 | D = 4 |
| --- | --- | --- | --- |
| 500 | 0.31 to 0.43 | 0.28 to 0.42 | 0.48 to 0.59 |
| 2,000 | 0.28 to 0.41 | 0.16 to 0.32 | 0.32 to 0.49 |
| 6,000 | 0.26 to 0.40 | 0.12 to 0.28 | 0.26 to 0.43 |
| 16,000 | 0.24 to 0.38 | 0.09 to 0.24 | 0.21 to 0.38 |

All fall as the region grows, and all are already below one half. This agrees with the theorem. It doesn't prove that the limit is 0.

## 4. Exact repairs

1. **Section 0, Theorem 1.** Replace "causally related" by "timelike related". (Null pairs don't occur in a sprinkling.)
2. **"How states fit in".** Add: "If W(x,x) = ∞, no entry W(x,y) is given. Put κ(x,x) = 1 and κ(x,y) = 0 for y ≠ x." Positivity is then clear, since κ splits into two blocks.
3. **Theorem 4.** Replace "with g finite and increasing" by "at most g₁ + g₂, where g₁ is finite and increasing, and g₂ vanishes for (x−y)² > 1 with ∫g₂(s)ds < ∞ (in D = 2, ∫g₂(s) ln(e/s) ds < ∞)". Use 1 + g₁ in the weights. The g₂ part adds at most a constant times ∫(1+t)^{D−2}w dt in (a), and a finite amount in (b).
4. **Fermions.** Say "a fermion field with no spin index". Then add: "For a Dirac field with S(x,x) finite and D ≥ 3, use the next item on S(x,x), which is positive and transforms like W(x,x). It vanishes, so the field is zero." This still gives the sentence that follows.
5. **Lattices.** Change the bold heading "Lattices without such a B: FALSE" to "ℤ² with form t² − x²: FALSE". Add that form t² − 2x² has a boost.
6. **Theorem 3, finite regions.** Say that Δ is worked out on the whole web. If Δ is worked out on the region's points alone, as people do, take R causally convex (a diamond, not a box) and the rule interval-local. Then the two agree. Near the sides of a box they differ.
7. **Question 2 in section 7** is answered by Theorem R, if it survives its own referee.

## 5. How would a causal-set theorist read it?

**Is "the rule is a fixed function of the web" fair?** Yes. In that field the commutator is the retarded Green function minus its transpose. The Green function is built from the causal or link matrix of one web, by the same recipe on every web. The usual state is a function of the commutator. All such recipes are covariant, and all I know of are interval-local. Independent random marks on the points can be counted as part of the web, if their law is covariant.

**What they'd object to**
- **"We only use finite regions."** The theorem then says that the answer never stops depending on the region. That matters to them, but it isn't a contradiction.
- **"W(x,x) isn't what we measure."** This is the strongest objection. In the continuum W(x,x) is infinite too, and averages over many points are what count. The theorem doesn't cover those.
- **"We average over sprinklings."** An averaged commutator isn't covered: it isn't a function of one web.
- **"Nobody expected an exact vacuum on one web."** Fair. Sorkin asked in 2011 whether the theory makes sense on an untruncated web ([search](../PRIOR-WORK-2.md)). This is a partial answer.
- **The word "vacuum".** The theorem uses no energy or ground state. "No finite homogeneous state" is accurate. "No vacuum" isn't.

**The most honest paragraph**

> Take a sprinkling of endless flat spacetime and a free scalar field that lives only on its points. Suppose its commutator is worked out from the web by a rule that respects relativity and is zero at spacelike separation, but isn't zero everywhere. Then no state looks the same everywhere in space and time and has finite fluctuations at each point, even if the state picks a preferred frame. On almost every web, in every state, the average of W(x,x) over larger and larger spacetime regions grows without limit, and at least half the points pass any bound. (For links, almost all do, if a newer proof holds.) So the web's graininess doesn't by itself make the field finite at a point. Finite states do exist if they single out a time or an origin. The theorem gives no rate of growth. It says nothing about fields averaged over many points, about commutators averaged over many webs, about curved or expanding space, or about whether anyone would notice.

**Has this met the bar?** No. It's a clean no-go result that specialists in causal set field theory could use.

## 6. What this leaves open

1. Does Theorem R hold for D = 2 beyond links, and for rules that aren't interval-local?
2. How fast does the share of quiet points fall with the size of the region? For links in D = 2 a linkless set can be as large as n/log n, so the fall may be slow.
3. Is there a homogeneous state in which averages over many points stay finite, even though W(x,x) is infinite at every point? That's the version that physicists would care about most.

**What I searched.** Two web searches on 28 December 2026, for linkless subsets of random webs. They found the paper above for D = 2 and nothing for D ≥ 3. That isn't a full search. Section 3 needs one, and a fresh referee.
