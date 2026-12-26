# Q0059: are layered causal sets really cancelled out?

Checked 26 December 2026. One AI agent wrote the proofs. [A second AI agent refereed them](../../referee-layers/REPORT.md) line by line, and both theorems survived. No specialist has checked them. We've made the four fixes the referee asked for. Nothing here meets the bar for a real step forward in physics.

## Short answer

The published argument shows that a *typical* layered causal set has a simple action. It doesn't show that the *whole sum* over layered sets cancels, because rare members can carry the sum. That criticism was already published (section 2). What we add is two proofs:

1. **Two layers, each causal set counted once.** The sum grows like e^{cn²} at every coupling in the window π/3 ≤ β ≤ 2π/3 (at two of them the proof has a gap, see section 4.2). The papers' stated condition covers only part of that window, 1.054 < β < π/2. We give the exact rate. This settles a conjecture left open in a December 2026 preprint.
2. **Three layers, full 4D action, labelled counting.** For some fixed layer proportions the sum over *all* such sets grows like e^{κn²}. These proportions are long and thin (a very large top layer). They are **not** the 1:2:1 proportions of a typical causal set. For 1:2:1 the question is still open.

Relative to the *number* of layered sets, all these sums are still heavily suppressed. That part of the published picture stands.

## 1. What do the papers sum over?

LaTeX sources opened 26 December 2026.

| Paper | What it says |
| --- | --- |
| 1709.00064 s.2 | "we shall simply sum over causal sets". A symmetry weight "will not affect our conclusions". Doesn't say labelled or not. s.5 flags "subtleties involving the difference between labeled and unlabeled causal sets that require careful attention" |
| 2009.07623 s.2 | Labelled. A footnote says labels give "a factor of at most n! which is sub-dominant", so "much of our analysis carries over to the unlabelled case" |
| 2209.00327 s.1 | A sum over "some collection of n-element causal sets". Doesn't say which. The count it quotes, 2^{n²/4+3n/2+o(n)}, is the labelled one |
| 2311.18238 s.2 | Labelled, because it "greatly simplifies the calculations". "our results also hold for unlabelled causal sets", by the n! argument |
| 2405.14059 s.2 | "a collection Ω of causal sets". Doesn't say which |
| 1903.11544 (review), simulations part | "the choice of measure is not obvious". A uniform measure on labelled sets "is a natural one". Simulations use naturally labelled sets |
| gr-qc/9904062 | Causal sets are isomorphism classes and labels are gauge. A set's probability adds up over its natural labellings |

**Is "each unlabelled set once" anyone's stated definition?** Not in so many words. It is the literal reading of 1709.00064's unit weight, together with "labels are gauge". The later papers compute with labelled sets and say the answer carries over. So the two-layer result below tests that claim. It doesn't refute a definition that anyone fixed. The review openly leaves the measure open.

## 2. Who got there first

None of these is peer reviewed, as far as we could see.

| Work | What it already has |
| --- | --- |
| Kaneko, 7 Oct 2026, [zenodo.23128024](https://doi.org/10.5281/zenodo.23128024) | The main criticism: rare sets can dominate an oscillating sum. The exact labelled two-layer formula. Growth of the full-action labelled three-layer sum when the bottom layer has **fixed** size (his Theorem 2). Growth for a **subclass** at 1:2:1 (Theorem 4). Exact 1:2:1 sums to n = 24 (link) and n = 16 (full action). The comparison with manifold-like counts by Warren's theorem. Conjecture 4: the 1:2:1 sum grows. He says of proportional layers "we have no such argument for the full class", and suggests that a modulus argument plus "a stability estimate near the maximisers" could work when the top layer is large |
| Anonymous, 2 Dec 2026, [zenodo.24751936](https://doi.org/10.5281/zenodo.24751936) | Two layers under four weightings. Labelled, natural and 1/\|Aut\| all have zero quadratic rate, for almost every coupling. Each-once grows at β = π/2 and, infinitely often, on sets of couplings of positive measure. **Conjecture 7 (open there):** each-once grows for every coupling in the window |
| Rozhkov, 6 Dec 2026, [zenodo.24890587](https://doi.org/10.5281/zenodo.24890587) | 1:2:1, full action, at β = π/2: grows at least exponentially along subsequences |
| Vi, 14 Dec 2026, [zenodo.25191827](https://doi.org/10.5281/zenodo.25191827) | 1:2:1, full action: suppressed relative to the count |
| He, 10 Dec 2026, zenodo.25042708 (since deleted; abstract at DataCite, 10.5281/zenodo.25042706) | 1:2:1, full action: claims the published rate fails for a range of couplings, which isn't the same as growth. Zenodo removed the record, marked as spam. We've read only the abstract |
| Canli, Dec 2026, GitHub (quantavane) | All orders: \|Z\| ≤ 2^{-cn²} × count, with a Lean proof |

Our Theorem 2 follows Kaneko's suggested route. We supply the stability estimate for the full action.

**Searched:** arXiv, the web, Zenodo titles and GitHub for causal set path sums, layered orders and Kleitman–Rothschild suppression; and combinatorics for signed or phase-weighted counts of bipartite graphs (the q = −1 phenomenon, self-complementary graphs, Burnside sums at roots of unity). We found no earlier example of Theorems 1 or 2. We had no working citation search, so this is weaker than it sounds.

## 3. Notation

- β = √(2/3)(ℓ/ℓp)², z = e^{-2iβ} is the phase per link, w = 1+z, so |w| = 2|cos β|.
- First window: |w| < 1, which is π/3 < β < 2π/3, or 1.1325 < ℓ/ℓp < 1.6016.
- Full 4D action: phase z^K with K = N0 − 9N1 + 16N2 − 8N3. A pair with t elements between it has weight f(t), where f(1) = z^{-9}, f(2) = z^{16}, f(3) = z^{-8}, and f(t) = 1 for t ≥ 4.
- For a bottom and a top with nothing between, f(0) = 1+z if the relation is free, z if every bottom is below every top (the definition in 2311.18238), or 1 if only forced relations are allowed. The proofs cover all three.

## 4. Two layers

### 4.1 Labelled counting

**KNOWN** (Kaneko; Anonymous). Z_n = Σ_m C(n,m)(w^m − 1)^{n−m}. The published estimate |w|^{n²/4} fails.

**Proposition (PROVED; a small sharpening).** For |w| < 1 and z ≠ −1 the sum grows exponentially, at rate max_m |w^m − 1| ≥ |2+z| > 1. It never falls like e^{−bn²}, and never exceeds 2^n·(polynomial).

*Proof.* The exponential generating function is e^{−x} Σ_m (x^m/m!) e^{x w^m} = e^{−x} Σ_{m,j} x^{m+j} w^{mj}/(m! j!). It is symmetric in m and j. Take out the terms with m < M or j < M. They give 2Σ_{m<M} C(n,m)(w^m−1)^{n−m}, less an overlap of size O(n^{2M}). The rest, with d = |w|^M, is at most e^{|x|}|x|^M e^{2d|x|}. Cauchy's estimate at |x| = n bounds its coefficient by poly(n)·e^{2dn}. Choose M large so that e^{2d} is below the rate. Then the largest |w^m−1| wins, and m = 2 already gives |z||2+z|. If several m tie, read the rate as a limsup. ∎

Check (not saved to a file; uses `labelled` in `two_layer.py`): exact sum divided by the leading term is 1.0002, 1.0000, 1.0000, 1.0000 at n = 200, for β/π = 0.36, 0.40, 0.45, 0.61.

So for labelled two-layer sets the total stays well below the n! labels of a *single* asymmetric causal set. The papers' qualitative conclusion survives here, though not their rate.

### 4.2 Each causal set once

Let H_n be the sum over all causal sets with n elements and at most two layers, each once. Write g_r = |1+z^r|^{1/r}.

**Theorem 1 (PROVED, refereed by an AI agent, except where g_2 = g_3).** For every β with π/3 ≤ β ≤ 2π/3,

  lim n^{−2} log|H_n| = ¼ log G,  G = max(g_2, g_3) ≥ 1.2148.

G = g_3 for β/π below 0.38208 or above 0.61792, and G = g_2 between. This proves Conjecture 7 of the Anonymous preprint, with the value of the limit. The published estimate would give ¼ log|w| < 0.

*Proof.*

**Step 1: no double counting.** Let U(m,k) count two-coloured bipartite graphs with m bottoms and k tops, each once, weighted by phase. A set with at most two layers has a unique form in which every top has a link. Graphs with no isolated top give U(m,k) − U(m,k−1). Summing over m+k = n gives exactly H_n = V_n − V_{n−1}, with V_n = Σ_m U(m,n−m). Subtract 1 to drop the antichain.

**Step 2: size of a term.** Burnside's lemma gives U(m,k) as the average, over permutations σ of bottoms and τ of tops, of ∏(1+z^{lcm(i,j)})^{gcd(i,j)} over pairs of cycles with lengths i, j. Since lcm·gcd = ij, each pair of *elements* contributes modulus g_{lcm(i,j)}. So every term is at most g^{mk} with g = max_r g_r.

**Step 3: only r = 2 or 3 can win.** Put y = −2cos 2β, so 1 ≤ y ≤ 2. Then g_2 = √y rises with y. Also g_3 = (2 − y³ + 3y)^{1/6} falls. They cross where 2y³ − 3y − 2 = 0, at y = 1.4757. So G ≥ 1.2148 > 2^{1/4}. But g_1 ≤ 1, and g_r ≤ 2^{1/r} ≤ 2^{1/4} for r ≥ 4. Let R be the winner, taking R = 3 at the tie, and let ρ < 1 bound the other ratios g_r/G.

**Step 4: the winning permutations all have the same phase.** Take σ and τ with cycle lengths in {1,R} only, with p and q fixed points. The term is (1+z^R)^{mk/R} ζ^{pq}, where ζ = (1+z)/(1+z^R)^{1/R} and |ζ| < 1. When p = 0 or q = 0 the ζ factor is absent, so these terms share one phase and add with positive weights. This is why the classes don't cancel.

**Step 5: terms with p, q ≥ 1 are small.** Let X = (n/2)^{1/R}(1+o(1)). The weight of p fixed points is at most C·X^p/p! times that of none. The sum Σ_{p,q≥1} X^{p+q}|ζ|^{pq}/(p!q!) is at most e^{|ζ|X + O(log²X)}. (Split at p = C log X. Below it bound X^p directly. Above it X|ζ|^p ≤ 1.) The p = 0 terms alone give about e^X/R, which is far larger.

**Step 6: other cycle lengths are small.** Let a_R(k) be the fraction of permutations of k things with τ^R = 1. Then k·a_R(k) = a_R(k−1) + a_R(k−R), so a_R(k−μ) ≤ k^μ a_R(k). If σ has μ elements in cycles of other lengths and τ has ν, then every pair involving them loses a factor ρ, because R is prime. The loss is at least ρ^{(μk+νm)/2}. The gain in weight is at most n^{μ+ν}. With m, k ≥ n/4 the total is e^{−cn} relative.

**Gap at the tie.** The next paragraph covers only the two couplings where g_2 = g_3. The referee found it incomplete: the leftover elements could sit in cycles of length 4 or more. The referee's report has a repair, but nobody has checked that. So treat Theorem 1 as unproved at those two couplings.

At the tie g_2 = g_3, 2-cycles are not penalised against 2-cycles, but they are against 3-cycles, since lcm = 6. If at least n/10 elements on each side are in 3-cycles, the penalty argument works as before. If not, some side has at least of order n elements in cycles of length 1 or 2 where the main term has 3-cycles. The weight 1/∏(i^{x_i}x_i!) is then smaller by n^{−cn}. That beats any e^{O(n)}.

**Step 7: layer sizes don't cancel.** Sizes with |m−n/2| > √n·log n lose G^{−n log²n}, against weights of order e^{−O(n log n)}. So they drop out. By symmetry the rest is twice the sum over m = Rs of A^{s(n−Rs)} v_s, with A = 1+z^R and v_s = a_R(n−Rs)/(R^s s!). The recurrence gives v_{s+1}/v_s → 1 across the window. So the sum is v·A^{n²/4R} times a theta function Σ_s A^{−R(s−n/2R)²}, up to a factor 1+o(1). By Jacobi's triple product, with r = n mod 2R, it vanishes only if A^{r ± R(2i−1)} = −1 for some i ≥ 1. As |A| > 1 that needs r = R and exponent 0, but then the value is +1, not −1. So it is never zero. It takes only 2R values, so it is bounded below.

**Step 8.** log|V_n| = (n²/4) log G + O(n log n), and V_{n−1}/V_n → 0. ∎

**Checks (NUMERICAL).** Brute force over all labelled orders at n = 5 matches both formulas. Two methods for U(12,13) agree to 6×10⁻¹⁵.

| β/π | R | log₂\|labelled\|, n=50 | log₂\|each once\|, n=50 | exact ÷ Theorem 1 asymptotics, n = 30, 40, 50 |
| --- | --- | --- | --- | --- |
| 0.30 (outside window) | 3 | 193.8 | 139.4 | not converged |
| 0.36 | 3 | 47.4 | 144.0 | not converged (0.4 to 2.7) |
| 0.40 | 2 | 30.8 | 138.1 | 1.059, 1.073, 1.083 |
| 0.45 | 2 | 17.3 | 211.0 | 0.983, 0.991, 0.996 |
| 0.50 | 2 | 1.0 | 233.6 | 0.980, 0.987, 0.992 |
| 0.63 | 3 | 41.9 | 135.2 | not converged |

For R = 3 convergence is slow, because it depends on n^{1/3}. Using only 1-cycles and 3-cycles at large n, the ratio differs from 1 by 0.002 at n = 20,000 and 2×10⁻⁶ at n = 100,000 (β/π = 0.36). That tests steps 4, 5 and 7. It doesn't test step 6.

**So the n! argument fails.** The labelled sum is only e^{O(n)}. A relabelling factor of up to n! per set is "subdominant" to the *count*, not to a cancelled *sum*. Here each-once grows like e^{cn²} while labelled does not.

### 4.3 Thresholds

For fixed two-layer sizes, labelled, the sum is exactly (1+z)^{mk}. The threshold is ℓ/ℓp = 1.1325. It is periodic in β: the sum grows again for 1.6016 < ℓ/ℓp < 2.265. So "whenever ℓ > ℓ0" (2311.18238, with ℓ0 ≈ 1.136) is not right for the exact sum. This is easy algebra and largely KNOWN. The authors of 2405.14059 say they "do not know whether these limits are sharp".

## 5. Three layers with the full 4D action, labelled

Let W(a,b,c) be the sum over all three-layer orders with given layers: a tops, b middles, c bottoms. The labelled sum is W times n!/(a!b!c!).

**Theorem 2 (PROVED, refereed by an AI agent).** Take any β with |1+z| ≤ 1 and z⁸ ≠ 1. This excludes only β = 3π/8, π/2 and 5π/8. There is s0(β), and for each s ≥ s0 a K0(s,β), such that for K ≥ K0, with b = sc and a = Kc, as c → ∞

  W(a,b,c) = [b!/(s!)^c] z^b h(s)^{ac} (1+o(1)),

where h(u) = Σ_t C(u,t) z^t f(t) and |h(s)| ≈ |z^{−8}−1|s³/6 > 1.

So log|W| ≥ κn² with κ > 0, at fixed positive layer fractions K : s : 1. The upside-down shape gives the same. It holds for all three choices of f(0), and when every element must sit strictly in its layer.

**Scope.** The proof doesn't compute s0 or K0. They are large, so κ is small. It covers fixed layer proportions, not the total over all shapes. It says nothing about 1:2:1.

**The idea.** The sum is carried by sets in which each middle element lies above exactly one bottom element, in equal groups. These are exponentially rare. But all of them have the same phase, and nothing else can cancel them.

*Proof.* Let B record which bottoms lie below which middles, and let B_y be the middles above y. Then W = Σ_B z^{|B|} H(B)^a, with H(B) = Σ_{S⊆[b]} z^{|S|} ∏_y f(|S∩B_y|). For offsets o_y ≥ 0 let F(B;o) be the same with f(|S∩B_y|+o_y).

*Setup.* Write f = 1+g, so g(t) = 0 for t ≥ 4. Then h(u) = w^u + (a cubic in u with leading coefficient z³(z^{−8}−1)/6). For large s, log|h| is strictly concave near s, with second difference about −3/s². So there is μ ≈ 3/s for which |h(u)|e^{−μu} has its unique maximum λ over integers at u = s. Also λ ≥ c₀s³, and other u lose at least a factor 1−c₁/s². Put σ = log s, γ = 1/s, κ' = C'/s with C' a large constant. Call a middle *wrong* if its number of bottoms is not 1. Let N(B) count wrong middles. Define D(B) = min over A ⊆ bottoms of σ|A| + γN(B∖A), where B∖A deletes the bottoms in A.

**Lemma.** For s ≥ s0 and all b, c, B:
- (P0) |F(B;0)| ≤ λ^c e^{μb} e^{−D(B)}.
- (P1) If o ≠ 0, |F(B;o)| ≤ κ' λ^c e^{μb} e^{−D(B)}.

*Proof of lemma.* Induct on c, and inside that on b. If c = 0, F = w^b and D = γb, and μ > γ.

Peel a bottom y with u = |B_y|. Let X be the number of wrong middles in B_y. Let B' have the rows of B_y and the column y removed. Two facts follow from the definition: D(B) ≤ σ + D(B∖y), and D(B) ≤ γX + D(B'). Writing f = 1+g at y,

 F(B;o) = F(B∖y;o) + Σ_{T⊆B_y, |T|≤3} z^{|T|} g(|T|+o_y) F(B';o+T).

*P1 at c, from P0 and P1 at c−1.* Peel a y with o_y ≥ 1. The first term is at most e^σ/(λκ') = O(1/s) of the target. Since o_y ≥ 1, only |T| ≤ 2 counts, so the second is at most C(1+u)²e^{−(μ−γ)u}/(λκ') ≤ C''/C' of the target. Take C' ≥ 4C''.

*P0 at c.* If no middle is wrong, F = ∏h(|B_y|) and D = 0, so it holds. If some middle has no bottoms, remove it. That costs |w| ≤ 1, and D falls by at most γ < μ. Otherwise some middle has at least two bottoms. Peel a y below it, so X ≥ 1.
 - First term: at most e^σ/λ = O(1/s²) of the target.
 - T avoiding wrong middles: B' and its offsets don't change, so these terms add *exactly* to (h(u−X) − w^{u−X})·F(B';0). That is at most (1+1/λ)e^{−(μ−γ)X} of the target, and μ−γ ≈ 2/s. (Bounding term by term would lose a factor 1+C/s, which is too much.)
 - T hitting a wrong middle: there are at most CX(1+u)² of them. Each creates an offset at another bottom, so P1 gives κ'. Total at most C·min(X,s)/s² of the target.

 The gain, 1−e^{−(μ−γ)X} ≥ c·min(X/s,1), beats the losses O(1/s²) + C·min(X,s)/s² + O(1/s³) once s is large. So the sum is at most the target. ∎

*End of proof.* Since b = sc, λ^c e^{μb} = |h(s)|^c. The equal-group B number N* = b!/(s!)^c and contribute z^b h(s)^{ca} each. Now bound the rest, relative to |h(s)|^{ca}.
 - No wrong middle, unequal groups: at most c^b of them, each at most (1−c₁/s²)^{2a}.
 - Some wrong middle: Σ e^{−aD(B)} ≤ c^b[(1+2^b e^{−σa})^c (1+2^c e^{−γa})^b − 1].

 Stirling gives c^b/N* ≤ (C√s)^c. With a = Kc and b = sc, both are exponentially small in c compared with N* once K is large enough (K of order s² log s).

*Strict layers.* Requiring every middle to have a bottom just drops some B. Requiring every top to have a middle removes S = ∅, which changes H by f(0)^c, of modulus at most 1. That is negligible against |h(s)|^c, even after the power a. ∎

**Checks (NUMERICAL).**
- The strict three-layer formula matches brute force over all labelled n = 5 orders, for all six shapes.
- Lemma: a hill climb over all patterns found nothing above |h(s)|^c for s = 8, 12, 20 (c = 2) and s = 10, 16 (c = 3), at β/π = 0.35, 0.41, 0.45, 0.53. At s = 4 and 6 it did find larger ones, by up to 40 times. So the condition s ≥ s0 is needed.
- P0 itself, tested directly (`lemma_ineq.py`). It fails for small s: at s = 8 (c = 2, 3, 4) and s = 12 (c = 3, 4). For c = 2 it held in every search at s = 16 and 32. The worst patterns have one spare bottom below every middle. In that family (c ≤ 4) it held at s = 16 to 48, with a margin that improves with s, as the proof says. At large c this family needs log λ > log s, which looks to need s of about 20 or more. We haven't searched other patterns at c ≥ 4.
- W divided by the theorem tends to 1 where s is large enough. At s = 6, a = 60: 0.9988, 1.0003, 1.0001 for c = 2 and 0.9964, 1.0010 for c = 3. At β/π = 0.40, s = 6 fails, as the hill climb predicts. For s = 12 it is still 1.4 to 2.3 at a = 60.

**Proposition (fixed a = c = m, b → ∞).** W is a finite sum Σ_E P_E(b) I(E;z)^b, over bipartite graphs E between tops and bottoms. I is the independence polynomial and P_E a polynomial in b. Taking E a perfect matching gives limsup (1/b)log|W| ≥ m·log|1+2z| > 0, for all but countably many β in the window. For the link action the exact identity is KNOWN (Kaneko, Proposition 3). For the full action we give only this sketch: expand ∏(1+g) over top–bottom pairs, and note each pair with g ≠ 0 has at most 3 middles between. Treat it as NUMERICAL plus sketch. Fitted slopes for m = 2 up to b = 400 are close to the predictions (0.809 against 0.819 at β/π = 0.40). The published reduction gives −2.777.

### 5.1 The typical shape, 1:2:1

**Still open (CONJECTURE, Kaneko's Conjecture 4).** Our exact values, full action, log₂|W|:

| β/π | n = 8 | n = 12 | n = 16 | published estimate, n = 16 |
| --- | --- | --- | --- | --- |
| 0.36 | 11.2 | 25.7 | 41.6 | −14.8 |
| 0.40 | 7.6 | 24.0 | 47.7 | −44.4 |
| 0.44 | 9.4 | 24.2 | 45.6 | −90.6 |
| 0.48 | 9.0 | 25.0 | 46.6 | −191.6 |
| 0.50 | 10.1 | 20.9 | 42.9 | −∞ |

They grow. But a typical interval at n = 16 holds only about two elements, so this is far from large n and proves nothing.

Adding all three-layer shapes together (labelled, strict) also grows. At n = 10, log₂ is 27 to 31, against log₂ 10! ≈ 22. An unsaved run at n = 14 gave 52 to 56, against 36. The total was never far below the largest shape. So we saw no strong cancellation between shapes, but we haven't proved there is none.

### 5.2 Does another way of counting restore the suppression?

- **1/|Aut| weight:** no, for Theorem 2's shapes. It is W/(a!b!c!), still e^{κn²}. PROVED, given Theorem 2.
- **Natural labellings:** we enumerated all 116,473,461 at n = 9. The three-layer sum is 2^{12.5} to 2^{19.0}, out of 2^{25.9} terms. The two-layer sum is 2^{0} to 2^{7.3}. Three layers grow over n = 5, 7, 8, 9. NUMERICAL and small.
- **Each once:** we expect growth, but haven't proved it for three layers.

So for three layers the choice of counting isn't the main issue. The labelled sum already grows.

## 6. What it means physically

Manifold-like sets are few. By Warren's theorem at most (Cn)^{dn} = e^{O(n log n)} orders embed in d-dimensional Minkowski space (Kaneko, section 7). Each contributes size 1, or at most n! with labels. So in absolute size Theorem 2's e^{κn²} exceeds *all* of the flat ones together. We found no source that bounds the number for general curved spacetimes.

**Be careful.** This doesn't show that spacetime fails to emerge from the sum. Other classes could cancel these. A path integral also needs observables and a normalisation. And the action has a limit where β is small, or a smeared form, which we didn't study.

| Statement | Verdict |
| --- | --- |
| Almost every K-layer set has an action close to the link action (2209.00327, 2311.18238) | Stands |
| Layered sums are tiny compared with the number of layered sets | Stands (Vi, Canli, Anonymous) |
| "suppresses all of the three-layer causal sets except possibly a set of measure zero" (2311.18238 s.2.1) | Stands as worded. But the exceptions carry the sum in Theorem 2's shapes. The authors flag these "sparse" sets themselves, and say their analysis doesn't cover them |
| So the path sum over such a class is super-exponentially small | Doesn't follow. False for the full class at Theorem 2's proportions. Open at 1:2:1 |
| "our results also hold for unlabelled causal sets", by the n! argument (2311.18238) | That paper's theorem about typical sets stands. Going from labelled to unlabelled fails for the two-layer path sum (Theorem 1) |
| A symmetry weight "will not affect our conclusions" (1709.00064) | False for two layers if each causal set counts once, where they claim suppression (Theorem 1). They do flag "subtleties" about labels |
| Suppression "whenever ℓ > ℓ0" | False for exact two-layer sums. It comes in windows |

2009.07623 deserves credit here. It says that "even to leading order in n, subtle cancellations of the phases are important", and it gives its own unsuppressed example ("KR + dust").

**What would change our mind**
- An error in the lemma of Theorem 2, or in steps 5 to 7 of Theorem 1.
- A proof that different layer shapes cancel in the total.
- A physical reason to divide by the number of sets, or to leave out sparse ones.
- A proof that the 1:2:1 sum is suppressed. That would leave our shapes as an oddity.

## 7. Weakest points

1. Theorem 2's lemma is an induction with several constants. We tested P0 only for c ≤ 4, and found it fails for small s. Uniformity in c rests on the written proof.
2. Theorem 2's shapes are extreme and s0, K0 aren't computed. It doesn't touch 1:2:1, which is the case physicists care about most.
3. Theorem 1's tie case (step 6) is argued briefly.
4. The prior-art search had no working citation index, and new preprints on this are appearing weekly.

**A referee should attack first:** the P0 step for T hitting wrong middles, and D(B) ≤ γX + D(B'). Next, the case p, q ≥ 1 in Theorem 1.

## 8. Files

- `two_layer.py`, `two_layer.out`, `two_layer_big.out`: two-layer sums, both counts, and brute force.
- `r3_check.py`, `r3_check.out`: Theorem 1 at large n.
- `three.cpp`, `three_total.py`, `kr_table.py`, `kr_table.out`: exact three-layer sums. Compile first with `g++ -O3 -o three three.cpp`, then run the Python scripts from this folder.
- `thm3_check.py`, `thm3_check.out`: checks of Theorem 2. The file name is from an older numbering. The run was cut short, and "overflow" marks numerical overflow.
- `lemma_check.py`, `lemma_check.out`: hill climb against the lemma.
- `lemma_ineq.py`, `lemma_star.py` and their `.out` files: direct tests of P0.
- `totals.py`, `totals.out`, `three_total.out`: totals over shapes, and the n = 5 brute-force check.
- `long_middle.py`, `long_middle.out`, `long_middle3.out`: fixed outer layers. The m = 3 rows aren't in the large-b regime yet, and the runs were cut short.
- `natural.cpp`, `natural9.out`: all naturally labelled sets with 9 elements.
