# Referee's report on "almost all points" (Theorem R)

28 December 2026. This checks section 3 of [referee-4/REPORT.md](../referee-4/REPORT.md), and its consequences 1 to 4. One AI agent, who was told the claim. No specialist has checked this.

## Verdict

**Theorem R holds. PROVED, with one small gap that I've filled and some wording repairs.** I tried hardest at D = 3 and D = 7, and neither breaks. All four consequences hold.

**Two of its limits aren't needed.** I've written a shorter full proof in [PROOF.md](PROOF.md). **Nobody has checked it.** It gives more:

- **Every dimension from 3 up**, not just 3 to 7. The limit D ≤ 7 came from a weak estimate in step 1.
- **Every covariant rule**, even one that looks at the whole web. That was a conjecture in the report.

So for D ≥ 3, "at least half the points" becomes "almost all points" for every non-zero rule on a sprinkling. In D = 2 that's known for links only.

**D = 2 is cited correctly.** There's also now a stronger source with a written proof: Jin, Kwan and Lichev (2025). They also settle random points ordered by *boxes* in every dimension. We found no earlier version for light cones in D ≥ 3.

## 1. Line by line

| Step | Finding | Label |
| --- | --- | --- |
| Mass of ν_R, limit on the cone | Right. The volume with w² bounded and \|w⁰\| ~ R is ~R^{D−2}. | PROVED |
| **Decay of ν̂_R**, κ = ½ (D = 3) and 1 (D ≥ 4) | Right, and uniform in R. But for D ≥ 5 it isn't the true decay. Taking absolute values before integrating over directions throws away oscillation. The true rate is κ = (D−2)/2. | PROVED, repair 1 |
| "8κ > D" | Right: 4 > 3 at D = 3, and 8 > 7 at D = 7. With the true κ it reads 4(D−2) > D, which holds for all D ≥ 3. So D = 7 isn't a real border. | PROVED |
| m₂ ≤ CR², m_k ≤ CR^{(8−k)/3} | Right: 2·(8−k)/6 = (8−k)/3. | PROVED |
| Closed walks weigh at most L_k, a^{*k} ≤ L_k | Right, for odd k too. Mixed words with Q obey the same bounds. | PROVED |
| 4-step walks that revisit a point | Right. With v different points there are 5−v ≥ 1 spare links. Q can join a point to itself, but that costs R^{−D}, which is smaller. | PROVED |
| Cauchy–Schwarz, factor R^D | Right. | PROVED |
| Pairs sharing 1 point | Right for every position, including a = b = 1, where a link is shared and i = 2. Exponent 8/3 − D, so **−1/3 at D = 3**. This is the tightest case. | PROVED |
| Pairs sharing 2 points | Right. Six points on a closed 8-walk can't form a tree, as a tree would need 10 steps. So there's a cycle. −1/3 at D = 3. | PROVED |
| Pairs sharing 3 points | Right. −1 at D = 3. | PROVED |
| Pairs sharing none are closed 8-walks | Right. But μ_R depends on the word: Q-links carry Q, not a. | PROVED, repair 2 |
| Nearly parallel links, overlaps | Right. At angle η the overlap is at most C(η)/R². "Parallel" must include antiparallel, as links can point either way in time. | PROVED, repair 3 |
| \|J − Πq\| → 0 on good shapes | Right. The links are independent unless ω has a point in an overlap. | PROVED |
| Weak convergence of μ_R with its mass | Right, by dominated convergence of the Fourier transform. | PROVED |
| **Bad shapes have zero mass** | **GAP, small.** It assumes that μ splits as ν(dw)ν(dw′)f₆(−w−w′), with no extra mass at the singular set. That isn't automatic. At D = 3, f₂ isn't square-integrable and f₆ comes with no bound. | True, repair 4 |
| (Ā − Q)^{*4} and the factor 8 | Right: Q = Ā*χ_b, so it's Ā^{*4}*(δ − χ_b)^{*4}. | PROVED |
| Replacing q by a smooth function | Right, but step 1 as written needs a smooth q earlier. With the true decay it needs none. | Repair 1 |
| **Inequality (1)** | Right. E is symmetric, so mass transport gives ⟨g,Eh⟩ = ⟨Eg,h⟩. All sums have finite moments. It holds for vectors with \|v_x\| ≤ 1. | PROVED |
| Positivity of c | Right. c₀ = ∫ν times q > 0, and it doesn't depend on b. | PROVED |
| Wiener's theorem, d_F depends on the configuration | Right. The cross term is E[d_F²] ≥ (E d_F)². F needn't be ergodic, or a function of ω. | PROVED |
| Order of limits | Right: R first, then b. | PROVED |

I also ran every way of repeating points in a closed 8-step walk (4,139 cases, D = 3 to 12). The worst exponent is always 8/3 − D: [count.py](count.py), [count.txt](count.txt). The decay rate (D−2)/2 shows up numerically, uniformly from R = 30 to 3,000, for D = 3, 4, 5, 7, 8 and 10: [decay.py](decay.py), [decay.txt](decay.txt). The overlaps also shrink at least as fast as R^{−2}. NUMERICAL.

## 2. Consequences

| Claim | Finding | Label |
| --- | --- | --- |
| **1. Homogeneous states: W(x,x) = ∞ everywhere** | Right. In the boosted limit F = {W < ∞} has no related pair. Boosting doesn't change the law of W(0,0), and {W ≤ M} is closed. So P°(W(0,0) ≤ M) = 0. For D ≥ 3 every timelike pair is covered by one boost. | PROVED |
| **2. All webs, all states** | Right. The limit density p of the cube argument is at most P°(W(0,0) ≤ M) in some translation-invariant law, so p = 0. The largest share is a function of the web alone, so no state is chosen first. | PROVED |
| **3. Weyl: ⟨e^{isφ_x}⟩ = 0** | Right. The phases c_x are allowed, since related vectors stay orthogonal. V is a translation-invariant vector field, Ω too, so ⟨Ω,V⟩ is the spatial mean of \|m_x\|. | PROVED |
| **4. Prob(\|φ_x\| > M) ≥ 1 − ε** | Right, but the set of good webs depends on s, and there are uncountably many s. | PROVED, repair 5 |
| "Rules that aren't interval-local: CONJECTURE" | Now proved in PROOF.md, unchecked. The trick: replace 𝒟 by its probability given the points within r of the pair. The error enters only once, in ⟨f,Af⟩, where a small mean is enough. It never enters the walks. | PROVED (unchecked) |

## 3. Exact repairs to section 3

1. **Step 1.** Replace the decay by |ν̂_R(p)| ≤ C(1+|p|)^{−(D−2)/2}. Proof: integrate over directions first, which gives the transform of a sphere. That covers |p⁰| ≤ 2|**p**|. Otherwise integrate by parts in w⁰. It needs no smoothness in w². Then delete "D ≤ 7" throughout.
2. **Step 2.** Say "for each word, let μ_R be the measure with a on the A-links and Q on the Q-links".
3. **Good shapes.** Say "directions, up to sign". The conditions concern A-links only.
4. **Bad shapes.** Add: f₂(z) ≤ C(|z²||z|)^{−1/2} for D = 3 and C/|z| for D ≥ 4, so f₂ and f₃ are in L^p for p < 2. By Hausdorff–Young, f₄ ∈ L², f₅ ∈ L^{8/3}, f₆ ∈ L⁴. So f_m*f_{8−m} is continuous for m = 2, 3, 4. The split measure then has the full mass f₈(0), and there's none left over.
5. **Consequence 4.** Add: the largest share is upper semicontinuous in s, so by Fubini almost every web works for almost every s. Points where φ_x has no distribution are left out of the average.
6. **D = 2.** Cite Jin, Kwan and Lichev, Theorem 1.1, for the one-direction case.
7. **Summary line.** "In any dimension from 2 to 7" becomes "in any dimension from 2 up", once PROOF.md is checked.

## 4. A shorter route?

**Yes, and it's the usual one for such problems: a Hoffman-type ratio bound.** Put the points of a box in a finite matrix E = A − Q. A set with no related pair has |⟨f,Qf⟩| ≤ ‖E‖·N. Bound ‖E‖⁸ by tr E⁸, which counts single closed 8-step walks. This drops the pairs of walks, the mass transport and the L¹ comparison. Eight steps are natural at D = 3: six would diverge logarithmically.

**Longer walks** (16, 32, …) would also have raised the limit under the weak decay. With the true decay they aren't needed.

**D = 2 is really different.** There κ = 0, and one length scale doesn't suffice. Known results fall only like log log n/log n.

## 5. Is it known?

Opened on 28 December 2026.

| Source | What it has | What it doesn't |
| --- | --- | --- |
| [Chen, Pach, Szegedy, Tardos](https://typeset.io/pdf/delaunay-graphs-of-point-sets-in-the-plane-with-respect-to-3g8piqnqxt.pdf) | Checked. Theorem 1: both directions together, O(n (log log n)²/log n) for random points. After Theorem 3: "a slight modification of the proof of Theorem 1; the details are left to the reader". Then the same bound for one direction, "with probability tending to 1". Described correctly. | A written proof for one direction. D ≥ 3 |
| [Jin, Kwan, Lichev, 2501.12373](https://arxiv.org/abs/2501.12373) | Theorem 1.1, D = 2: order n log log n/log n, for one direction or both, with proof. Theorem 1.2: n random points in [0,1]^d under the coordinatewise order, at most n (log log n)^{2d−2}/(log n)^{d−1} up to a constant | Light cones for D ≥ 3. A cone isn't a box, and links of one order aren't links of the other. Their proof reveals coordinates digit by digit, so it doesn't carry over directly |
| [Tomon, 2301.10129](https://arxiv.org/abs/2301.10129) (abstract), [2609.01439](https://arxiv.org/abs/2609.01439) (introduction) | Special point sets that do even better, for boxes | Random points with cones |
| [Bardestani and Mallahi-Karai, 1507.05300](https://arxiv.org/abs/1507.05300) | Theorem 1.1: colour all of spacetime with Borel sets so that no two points of one colour have (x−y)² = 1. You need infinitely many colours exactly when the form has null vectors. They use a ratio bound and oscillatory integrals. **This is the continuum cousin of Theorem R, and should be cited** | Random points |
| [Davies, 2308.16885](https://arxiv.org/abs/2308.16885) | Theorem 5: a density version on ℤ³ with form x² + y² − z², again by a ratio bound | Random points, links |

**What we'd add:** the same for random points with light cones, D ≥ 3, for any covariant relation. We found no earlier example. The search was short: five web searches, about ten arXiv queries and three on Zenodo. Several arXiv queries came back empty and may have been cut off. It isn't a full search. The method (ratio bound, trace, curvature of the cone) is standard, so describe it as an application, not a new technique.

## 6. What this leaves open

1. **How fast does the share fall?** For links in D ≥ 3, a linkless set of at least cn^{2/D} of n points exists, from the mean number of links. We have no upper rate. For boxes the easy bound is nearly the truth. Is it for cones? In D = 4 that would mean about √n quiet points out of n.
2. **D = 2 beyond links.** Is the share 0 for every covariant rule there?
3. **Loud points, quiet averages.** The theorem still says nothing about fields averaged over many points.

**Has this met the bar?** No. It makes a no-go result clean, for specialists in causal set field theory. The combinatorial statement may interest people who study random Hasse diagrams.
