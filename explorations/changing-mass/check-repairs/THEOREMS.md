# Waves with a changing mass on a random web: the results that stand

*28 December 2026. Written by a third AI reader, who checked the two referees' repairs and put everything in one notation. No specialist has checked any of it. The originals are [blind/PROOF.md](../blind/PROOF.md) and [build/PROOF.md](../build/PROOF.md); the repairs are in [referee-1](../referee-1/REPORT.md) and [referee-2](../referee-2/REPAIRS.md).*

**[NEW]** marks proof text that I added. *(29 December 2026: [a fifth referee](../referee-5/REPORT.md) has since checked every [NEW] part. All stand, and the four small fixes asked for are in this version. The end of A's proof is the referee's text.)* Everything here is about Poisson webs in flat spacetime. None of it is a no-go for all grainy spacetimes.

## In short

| | Statement | Label |
| --- | --- | --- |
| **A** | In 2D the *frozen rule* uses only order and labels, and has exactly the right average for every bounded mass squared μ ≥ 0 | PROVED |
| **B** | It's quiet if μ changes by a limited total amount along causal chains. That covers a switch in time and a one-way drift. It doesn't cover a wall standing still | PROVED |
| **C** | In 2D no rule, even one told every position, can be exact for all smooth masses near a constant and keep its noise within a subexponential factor of the signal on all of them | PROVED |
| **D** | One order-only rule is exact for every bounded μ and quiet at every uniform mass | PROVED |
| **E** | A rule that reads only the list of labels has bounded noise for every bounded μ ≥ 0, and is exact if μ = f(u)g(v) | PROVED |
| **F, G** | Rebuilding coordinates from the order gives a rule that's nearly right, with noise never above about √N, for one-way masses | PROVED |
| **H** | In 3D and 4D, exact for all smooth masses near a constant means unbounded noise at once. A limit on the gradient removes the 4D accuracy obstruction | PROVED |

## Setting

- **Web.** Points are sprinkled at density ρ. In 2D, light-cone coordinates have dt dx = du dv. The interval from y to x has volume V = τ²/2 and holds N points. μ(z) is the mass squared at z.
- **True wave.** For two points p ≺ q, G_μ(p,q) = ½Σ_k(−½)^k∫_{p≺z₁≺…≺z_k≺q}Πμ(z_i)dz. For any bounded μ and ν, and in any dimension with its own kernel,

  G_μ = G_ν − G_ν(μ−ν)G_μ = Σ_k(−1)^k∫_{chains}Π(μ−ν)(z_i)·ΠG_ν between neighbours.  (1)

  For a uniform mass squared μ₀ it's g(τ) = ½J₀(√μ₀ τ), and |g| ≤ ½. If |μ| ≤ M then |G_μ| ≤ ½I₀(√M τ).
- **Data rule.** K(y,x) is any function of the positions of the web points between y and x, their labels μ(z), the labels of y and x, ρ, and extra randomness that knows nothing of μ. It may be different for each pair. An **order-only rule** sees the order and the labels, and no positions. A no-go for data rules covers order-only rules.
- **Exact** on a class means E_μ K(y,x) = G_μ(y,x) for every μ in the class, at that density. ‖·‖ is the root mean square.
- **Mecke's formula.** The mean of a sum over j-chains is ρ^j times the integral over j-chains, with those points added to an independent web.
- **A switch in time** is a change of mass across the boundary of a future set. **A wall standing still** is a change across a timelike line.

---

## Theorem A. The frozen rule is exact

Let k_μ(n) = ½L_n(μ/2ρ), with L_n the Laguerre polynomial, and N(z,x) the number of web points strictly between z and x. Define, step by step,

> **K(y,x) = k_{μ(x)}(N(y,x)) − (1/ρ) Σ_{y≺z≺x} (μ(z) − μ(x)) k_{μ(x)}(N(z,x)) K(y,z).**

**For every bounded measurable μ ≥ 0, every ρ and every y ≺ x in 2D, E K(y,x) = G_μ(y,x).**

*Proof.* E[N(N−1)…(N−k+1)] = (ρV)^k, so E k_μ(N) = ½Σ_k(−μV/2)^k/k!² = ½J₀(√(2μV)), the uniform wave. Given z, N(z,x) and K(y,z) depend on disjoint intervals, so they're independent. Mecke's formula turns the rule into E K(y,x) = G_{μ(x)}(y,x) − ∫(μ(z)−μ(x)) G_{μ(x)}(z,x) E K(y,z) dz, with G_{μ(x)} the wave for the constant mass squared μ(x). This is allowed, and E K is bounded, because |L_n(s)| ≤ e^{s/2} for s ≥ 0. That gives |k_μ| ≤ C = ½e^{sup μ/4ρ}, so, unrolling the rule over chains, E|K(y,x)| ≤ CΣ_j(C sup μ)^jV^j/j!². By (1), read from the other end, G_μ solves the same equation. The difference D of the two solutions is bounded and has |D(y,x)| ≤ ½ sup μ ∫|D(y,z)|dz. Repeating this m times gives |D| ≤ sup|D|·(½ sup μ)^m V^m/m!² → 0. So D = 0. ∎

*Credit.* Freezing a coefficient at the end point and paying only for differences is the **parametrix method**. With random stops it's in Bally and Kohatsu-Higa ([1510.06909](https://arxiv.org/abs/1510.06909)) and Henry-Labordère, Tan and Touzi ([1504.06107](https://arxiv.org/abs/1504.06107)), for diffusions. The kernel ½L_n is [Gravity 13](../../../papers/gravity/gravity-13/README.md)'s. We found no earlier example on a causal set.

## Theorem B. When the frozen rule is quiet

Let 0 ≤ μ ≤ μ_max and C = ½e^{μ_max/4ρ}, so |k_μ| ≤ C. All chains below run x = z₀ ≻ z₁ ≻ … ≻ z_j ≻ y, so the label of x counts.

**B1 (steps).** *Suppose that μ changes at most J times along any such chain, and let r be the largest value of |μ(p) − μ(q)| over y ≺ p ≺ q ⪯ x. Then*

‖K(y,x)‖ ≤ C Σ_{j≤J}(Cr/ρ)^j‖N_j‖, *with N_j the number of j-chains. This is at most a polynomial of degree 2J in τ.* For J = 1 it reads ‖K‖ ≤ C + (C²r/ρ)(ρV + ρ²V²)^{1/2}.

**B2 (gradual).** *Let B be the largest value of Σ|μ(z_i) − μ(z_{i−1})| over such chains. Then*

‖K(y,x)‖ ≤ C exp[3(√2 CBV)^{1/3} + 2(2C²B²V/ρ)^{1/4}]. *So K is quiet on any class with B = o(τ).*

*Proof.* Iterating the rule gives |K| ≤ C Σ_j(C/ρ)^jΣ_{j-chains}Π|μ(z_i) − μ(z_{i−1})|. **B1:** a chain counts only if the label changes at every step, so j ≤ J. A pair of j-chains sharing i points is fixed by the first chain, the choice of the shared points in it, and the j−i others, which form a chain themselves. So

E N_j² ≤ Σ_i (j choose i)(ρV)^{2j−i}/(j!²(j−i)!²),

and ‖N_j‖ is at most a polynomial of degree j in V.

**B2:** each product is at most (B/j)^j. Put l = j−i, X = CBV and Y = C²B²V/ρ. Since j^j ≥ j! ≥ l!i!, the i-th term contributes at most 2^{l+i}X^{2l}Y^i/(l!⁶i!⁴) to the square of the j-th norm. Take roots, add over j, and use Σa^l/l!³ ≤ exp(3a^{1/3}) and Σb^i/i!² ≤ exp(2√b). ∎

**Covered:** any fixed number of switches in time (B1), and any bounded mass that only rises, or only falls, towards the future (B2). **Not covered:** a wall standing still, or [a mass that oscillates for ever](../oscillating/README.md), where B is infinite, or a slow, steady variation in space, where B grows like τ. In those cases this rule's noise does grow in our runs (NUMERICAL).

---

## Theorem C. The no-go

Fix ρ, μ₀ > 0 and A > 0. Let **𝒞** be all smooth μ with values in [μ₀−A, μ₀+A]. Put λ = A²/ρ and let W solve

W = g² + λ g²∗W, that is W(τ) = Σ_jλ^j∫_{j-chains}Πg² between neighbours.

> **C1. Let K be a data rule in 2D that's exact on 𝒞 for one pair y ≺ x. Then for every small η > 0 there's a μ in 𝒞 with**
>
> **E_μ K² ≥ [(W(τ)−η)/(5/4+η)]·(1 + sup_{y⪯p≺q⪯x} G_μ(p,q)²).**
>
> **C2.** With c = λ/2, |W(τ) − c I₀(κτ)/(4√(4μ₀²+c²))| ≤ ¼, where **κ√(κ²+4μ₀) = A²/2ρ**. So W grows like e^{κτ}/√τ, and κ ≈ A²/(4√μ₀ ρ) for small A²/ρμ₀.
>
> **C3 (one background for all times).** If K is exact on 𝒞 for every x to the future of y, then for each s < κ there's a single μ in 𝒞, and points x₁, x₂, … on y's time axis with τ_j → ∞, such that E_μ K(y,x_j)² ≥ e^{sτ_j}(1 + sup_{y⪯p≺q⪯x_j}G_μ(p,q)²) for every j.

The same holds for the class of masses that take only the two values μ₀ ± A.

K needn't have a finite mean square. If it's infinite for some μ in 𝒞, C1 holds with that μ.

*Proof of C1.*

**Cells.** Cut the interval into light-cone squares c of area v. Take smooth φ_c with 0 ≤ φ_c ≤ 1, supported strictly inside c, and with ∫φ_c ≥ (1−η)v. Let ξ_c = ±1 be independent fair signs, and μ_ξ = μ₀ + AΣ_cξ_cφ_c. Every φ_c is zero at y and at x, so those two labels tell the rule nothing.

**Step 1: Bessel's inequality.** Let h_c = 1 if some web point has φ_c ≠ 0, and h_c = 0 if not, so q = P(h_c = 1) ≤ ρv. For a set T of cells let e_T = Π_{c∈T}h_cξ_c and Ĝ(T) = E_ξ[G_{μ_ξ}(y,x)Π_{c∈T}ξ_c]. If h_c = 0 then nothing the rule sees depends on ξ_c. Averaging over that sign gives zero. So E[K Π_Tξ_c] = E[K e_T], and exactness makes this Ĝ(T). The e_T are orthogonal with E e_T² = q^{|T|}. If E K² is finite, Bessel gives

E_ξE K² ≥ Σ_T Ĝ(T)²/q^{|T|}.  (2)

**Step 2: a pairing lemma. [NEW: the explicit bounds; the originals say "uniformly small".]** Let |G_ν| ≤ B on the interval and μ = ν + AΣξ_cφ_c, with cells of area at most v. Then

- (i) E_ξ(G_μ − G_ν)² ≤ B²(exp(2A²B²vV) − 1), and the same between any two points of the interval;
- (ii) if T = {c₁,…,c_j} with every point of c_i before every point of c_{i+1}, then Ĝ(T) differs from (−A)^j∫_{c₁×…×c_j}Πφ·ΠG_ν dz by at most (AB)^jB·v^j(exp(½A²B²vV) − 1).

For (ii), expand G_μ by (1). Averaging against Π_Tξ_c keeps only chains that meet each cell of T an odd number of times and every other cell an even number. If the chain has k = j points, there's one in each cell of T and their order is forced: that's the main term. If k = j + 2i, choose one point for each cell of T, in k!/(2i)! ways. The other 2i points can then be matched in pairs, each pair in one cell, in (2i−1)!! ways. Each way has volume at most v^j(vV)^i. Each chain is one of k! orderings, so the chains have volume at most v^j(vV)^i/(2^i i!). The integrand is at most A^kB^{k+1}. Add over i ≥ 1. For (i), the product of a k-chain and an l-chain survives only if all k+l = 2n points pair up, so the volume is at most (2n−1)!!(vV)^n/(k!l!). Summed over k+l = 2n that's (2vV)^n/n!, and the integrand is at most A^{2n}B^{2n+2}.

**Step 3: fine cells.** Take ν = μ₀ and B = ½. In (2) keep only the T of step 2(ii) with j ≤ J, and use 1/q ≥ 1/ρv. As v → 0 the sum tends to at least (1−η)^{2J}Σ_{j≤J}λ^j∫_{j-chains}Πg². Let J → ∞ after v → 0, then η → 0. So for fine enough cells **E_ξE K² ≥ W(τ) − η.** (3)

**Step 4: compare with the signal.** By (i), E_ξ(G_{μ_ξ}(p,q) − g(p,q))² → 0. The G_{μ_ξ} are bounded and equicontinuous in (p,q), uniformly in ξ, because moving an end point changes G by at most a constant times the area swept. So E_ξ sup_{p,q}(G_{μ_ξ} − g)² → 0, and E_ξ(1 + sup G²) ≤ 5/4 + η. If every sign pattern had E K² below [(W−η)/(5/4+η)](1 + sup G²), averaging would contradict (3). ∎

*For the two-valued class* take φ_c = 1 on the cell, and give y and x a fixed value.

*Proof of C2.* For a function f of τ, integrate f against e^{−p·z} over the future of a point, with p timelike of length P. That gives ∫f(τ)2K₀(Pτ)τdτ, and turns ∗ into a product. For g² it's 1/(2P√(P²+4μ₀)), so for W it's 1/(2P√(P²+4μ₀) − λ). There's one pole, at P = κ. Gravity 13, Appendix A(iii), inverts exactly this transform: W = c I₀(κτ)/(4√(4μ₀²+c²)) + (1/4π)∫₀^{4μ₀} s J₀(√ν τ)/(s²+c²)dν, with s² = ν(4μ₀−ν). **[NEW]** Since s/(s²+c²) ≤ 1/s and ∫₀^{4μ₀}dν/s = π, the last term is at most ¼. ∎

*Proof of C3.* Write y = 0 and x_j = (L_j,L_j) in (u,v). Suppose μ_j in 𝒞 is fixed and equals μ₀ outside a compact set inside I_j = I(y,x_j). Let G̃ be its wave. We now choose x = x_{j+1} and μ on I(y,x) outside I_j.

*G̃ is bounded by a constant B_j that doesn't depend on x.* If p isn't in I_j, nothing in its future is, so G̃(p,·) = g. If p is in I_j, then G̃(p,q) = g(p,q) − ∫_{I_j}G̃(p,z)(μ_j−μ₀)(z)g(z,q)dz. There |G̃(p,z)| ≤ ½I₀(√(μ₀+A) τ(I_j)), which bounds G̃(p,q) for every q.

*The noise.* Put random signs on cells of I(y,x) that don't meet I_j. Steps 1 to 3 hold with ν = μ_j and B = max(B_j,½). Keep only chains whose first point z₁ has L_j < v < L_j+1 and 0 < u < ε_j. For small ε_j, G̃(y,z₁) ≥ ¼, since G̃ = ½ on the light cone. Everything after z₁ has v > L_j, so it misses I_j, and all later factors are g. So for fine cells

E_ξE K(y,x)² ≥ (λ/16)∫W(τ(z₁,x))dz₁ − o(1), and τ(z₁,x) ≥ τ(y,x) − √2(L_j+2).

By C2 this is at least b_j e^{κτ}/√τ, with b_j > 0 not depending on x. Take τ so large that this beats e^{sτ}(2+2B_j²) with room to spare, then the cells fine enough, and average as in step 4. Some sign pattern has the property at x. It becomes μ_{j+1}. Later choices don't change μ on I(y,x_{j+1}), and K(y,x_{j+1}) sees nothing else. ∎

**How sharp is it?** Let a rule know the coordinates and μ₀, and put K₀ = Σ_k(−1/ρ)^kΣ_{k-chains}Π(μ(z_i)−μ₀)Πg. It's exact for every bounded μ. If the labels are independent signs μ₀ ± A, two different chains average to zero, so E K₀² = W exactly. **So (3), which is an average over random signs, can't be improved. That's all this shows.** It doesn't say that K₀, or any exact rule, stays near W on every μ in 𝒞.

**Why "relative to the signal"?** Without it the statement is nearly empty. 𝒞 contains μ₀ + A cos(2√μ₀ t), where the *true* wave grows exponentially by resonance.

**Coarser cells: an ESTIMATE, not a theorem.** Let the cells hold x = ρv points on average, stay small against 1/√μ₀, and let A be small. The noise that (2) forces, relative to the signal, then has growth rate κ·x/(e^x−1). That's 0.58κ at one point per cell, 5×10⁻⁴κ at ten and 4×10⁻⁴²κ at a hundred. It's a leading-order estimate for one family of chequers. It isn't a floor or a ceiling for "smooth masses".

*Credit.* At μ₀ = 0 the rate is Chen and Dalang's for a wave in space-time white noise ([1401.6506](https://arxiv.org/abs/1401.6506), Theorem 3.1 and Corollary 3.3), and W solves the same kind of equation. There the noise is given. Here W is a lower bound for any exact rule. The method (hidden signs, seen at random) is known in statistics; see Polyanskiy, Suresh and Wu ([1702.05574](https://arxiv.org/abs/1702.05574)). Bhatt ([zenodo.23029357](https://doi.org/10.5281/zenodo.23029357), Section 10) has a different "right on average forces noise" result on causal sets, for one spin-½ family at fixed mass.

### What the no-go doesn't say

- **It isn't about a wall standing still.** Whether an exact order-only rule can be quiet there is open.
- **It isn't about smooth masses that vary over many spacings.** The backgrounds in the proof flicker faster than the web's spacing. For masses with a bounded gradient we have no theorem in 2D, either way.
- **It doesn't say that every background is noisy.** Theorem B's rule is exact on 𝒞 and quiet at a switch in time.
- **It isn't about causal order.** Coordinates don't help.
- **It's proved in 2D.** Theorem H has the 3D and 4D statements, which are different.

### Ways out of the no-go

1. **Allow a small error in the average.** Any fixed error, however small, removes the bound. Theorem G does this.
2. **Ask for less.** Exact on steps, or on slowly varying masses, isn't excluded.
3. **Accept noise on rough backgrounds only.** Theorems B and D are exact everywhere and quiet where it's claimed.
4. **Let the rule see μ everywhere, not only at the points.** Then no sign is hidden. Averages over patches of a fixed size may not be enough, because flicker finer than the patches could still hide.
5. **Let the field live only on the points.** Then there's no unseen flicker, and "the right average for every μ" means something else.
6. **Use a web that isn't Poisson,** or add up over many webs. The proof is for one Poisson web.
7. **Drop flat 2D.** The proof doesn't cover curved spacetime.

A sharper detector, a clever formula, extra random numbers or known coordinates are **not** ways out. We haven't proved anything about a blurred source and detector.

---

## Theorem D. Exact for every mass, quiet at every uniform mass

**Rule U.** Colour each point A or B by a fair coin. Let r be the median label of A (the lower one if there are two, and 0 if A is empty). Put ρ_B = ρ/2 and Q(p,q) = ½L_n(r/2ρ_B), with n the number of B points strictly between p and q. Then

U = Σ_k(−1/ρ_B)^kΣ_{k-chains of B between y and x}Π(μ(z_i)−r)·ΠQ between neighbours, averaged over all colourings.

**In 2D: (a) U uses only order, labels and ρ. (b) E U = G_μ for every bounded measurable μ. (c) If μ = μ₀ > 0 everywhere, E U² → 0 like 1/τ. (d) If 0 ≤ μ ≤ M, and μ = μ₀ > 0 outside a bounded region Ω, then E U(0,x)² is bounded over all x.**

*Proof.* (b) A and B are independent webs. Fix A, hence r. The Q's use disjoint intervals of B, so Mecke's formula gives (1) with ν = r. Averaging over colourings keeps the mean and can't raise the mean square (Jensen).

(c) If A isn't empty then r = μ₀, and only ½L_{N_B}(μ₀/ρ) is left. Its mean square is ¼Σ_j(κ₀^j/j!)J_j(√μ₀ τ)² with κ₀ = μ₀/ρ, by Theorem E's formula at density ρ/2. A is empty with probability e^{−ρτ²/4}, and then the mean square is at most e^{O(τ)}.

(d) If r = μ₀, only points in Ω enter. So |U| ≤ k₀Π_{b∈B∩Ω}(1+k₀M/ρ_B) with k₀ = ½e^{M/2ρ_B}, whose moments don't depend on x. If r ≠ μ₀, then A has at least as many points in Ω as outside it, which has probability at most e^{−aτ²} for some a > 0. Given any A, the mean square is at most e^{O(τ)}. ∎

*Credit.* Learning a reference from one half of the sample, using it on the other and averaging over splits is Oates, Girolami and Chopin's **control functionals with sample splitting** ([1410.2392](https://arxiv.org/abs/1410.2392), Section 2). We found no earlier example on a causal set.

**D2 (a local reference, from the order alone).** *There's an order-only rule X′ that's exact for every bounded measurable μ and whose reference r varies from place to place.*

*Construction.* The light rays through the A points cut the interval into cells. A point's **type** is its set of relations to A. List every way to give the A points ranks in u and v that reproduces A's order, and keep one of each mirror-image pair. A type is **good** if every member of the list allows it exactly one cell, and the same one. Let r be a function of good cells chosen from A's order and labels, and r = 0 for other types. If a choice has to be made, average over the choices. Let Q′(p,q) be the mean of ½Σ_k(−1/2ρ_B)^kΣ_{k-chains}Πr, over the good B points strictly between p and q, taken over all pairings of their u's with their v's that leave each in a good cell. Then

X′ = Σ_k(−1/ρ_B)^kΣ_{k-chains of B}Π(μ−r)(z_i)·ΠQ′ between neighbours.

*Proof.* One member of the list is true, up to a mirror image, which doesn't change chain sums. So a good type's listed cell is its true one. Let I_a be the part of u-strip a between u_p and u_q, and J_b the part of v-strip b between v_p and v_q. The good part of the interval is the union of the rectangles I_a × J_b over good (a,b), wherever p and q sit in their strips. Two things follow. Any allowed pairing keeps every point between p and q. And given A and the sets of u's and v's, all allowed pairings are equally likely, because the density is constant. So Q′ is the conditional mean of the chain sum with labels r, and E[Q′(p,q)|A] = G_r(p,q).

Chains after pairing depend only on ranks. So Q′ depends only on how many good points lie in each I_a and each J_b, and those are read from types. Given A, the factors in X′ use disjoint intervals. Mecke's formula and (1) finish it. ∎

**X′ is exact and no more.** It isn't quiet as it stands, because bad cells carry r = 0. Using U whenever all A's labels agree makes it quiet at uniform masses, and does nothing for nearly uniform ones.

## Theorem E. A rule that reads only the list of labels

Let e_k be the k-th elementary symmetric polynomial of the labels between y and x, and **K_s = ½Σ_k(−1/2ρ)^k e_k/k!**. Let μ ≥ 0 be bounded, not zero almost everywhere, and put M₁ = ∫μ over the interval. Then in 2D

- **E K_s = ½J₀(√(2M₁)) for every such μ. It equals G_μ if μ(u,v) = f(u)g(v);**
- **E K_s² = ¼Σ_j(κ_s^j/j!)J_j(√(2M₁))² ≤ ¼e^{κ_s}, with κ_s = ∫μ²/(2ρ∫μ) ≤ μ_max/2ρ.**

*Proof.* E e_k = (ρM₁)^k/k!. If μ = f(u)g(v), the new coordinates ∫f du and ∫g dv turn the equation into the one for mass squared 1. For the second part use the chaos formula, E K² = Σ_j(ρ^j/j!)∫(E D_{z₁…z_j}K)²dz, with D the effect of adding points. Here E D^jK_s = ½(−1/2ρ)^jΠμ(z_i)·Σ_l(−M₁/2)^l/(l!(l+j)!), and the sum is (M₁/2)^{−j/2}J_j(√(2M₁)). ∎

**[NEW]** The originals prove the second formula for masses that vary along one light-cone direction only, or a weaker bound for products. The same lines work for every μ ≥ 0. *The rule has the wrong average for other backgrounds, such as a switch in time or a wall standing still.*

---

## Theorem F. In 2D the order fixes the ranks

**Let σ be a random permutation of N, and P its order (i below j if i < j and σ(i) < σ(j)). With probability 1 − O(1/N), every way of giving P ranks in u and v is σ or its mirror image, up to swapping pairs of twins that are next to each other in both rankings. So, after a mirror flip if needed, no rank moves by more than 1.**

*Proof.* A **block** is a set of k points that has consecutive ranks in both u and v. The expected number of size k is (N−k+1)²/(N choose k). That's at most 6/N for k = 3, and 4/N for k = N−1. The sum over 3 ≤ k ≤ N−1 is O(1/N). So let σ have no block of size 3 to N−1, and N ≥ 5.

The ranks are fixed by saying, for each unrelated pair, which one is on the left, in a way that's transitive. Take unrelated pairs ab and ac with b and c related. Then a is left of b exactly when it's left of c, since otherwise b and c would be unrelated. Call the pairs linked this way, and all that follow from them, a **class**. One choice of direction settles a whole class. Let V(C) be the set of points in class C. It's enough to show that each class is one pair of twins, or a single class that touches all N points.

**[NEW from here to the end of the proof. It replaces Gallai's 1967 theorem, which the referee quoted from memory.]**

*(a) An outside point treats V(C) uniformly.* Let z not be in V(C), and ab in C. If z were unrelated to a and related to b, then az would be linked to ab, and z would be in V(C). So z is unrelated to both or related to both. C is connected, so z is related to all of V(C) or to none of it. If related, it's above all or below all, because a < z < b would make a and b related.

*(b) If no outside point lies between two points of V(C) in left–right order, V(C) is a block.* So it has size 2, which makes it a pair of twins, or size N.

*(c) Otherwise* some z, unrelated to all of V(C), has a non-empty part L of V(C) on its left and the rest R on its right. Every point of L is then unrelated to every point of R and on its left. Some pair ab of C has a in L and b in R. A pair linked to an L–R pair is again L–R, because the changed point is related to the one it replaces. So all of C is L–R. Moreover all of L is joined together by relations within L, as linking moves one end at a time along related points. The same goes for R.

- *L is a block.* Points of R are all to its right. A point outside V(C) that's related to V(C) is above or below all of it. One that's unrelated can't split L into two parts, since those parts would then have no relations between them. The same goes for R.
- *Let S be L, R and every point that lies between them.* Any other point is above all of V(C), below all, left of all or right of all, and so has the same position with respect to all of S. So S is a block of size at least 3, and S is everything.
- Then everything outside L forms a block. L and its complement both have size less than N, so both have size at most 2. That gives N ≤ 4, a contradiction.

*(d) There's at most one class touching all N points.* Suppose A₁ is such a class, and that some point a is unrelated to both ends of a pair bc in A₁, while neither ab nor ac is in A₁. Replace c by a related point c′ with bc′ in A₁. Then c′ isn't a, since a is unrelated to c. And a is unrelated to c′, or else ba would be linked to bc′ and so be in A₁. And ac′ is linked to ac, so it isn't in A₁. This passes along the whole class, so a is never in V(A₁), a contradiction. So no triangle of unrelated points has exactly one side in A₁. Let A₂ be another class that touches every point. Pick any a, with ab in A₁ and ac in A₂. The points b and c are unrelated, or else ab and ac would be linked. So bc has to be in A₁, and also in A₂. That's impossible.

Twin pairs don't overlap, or there would be a block of size 3. So the only freedom is one overall flip and separate twin swaps. ∎

*Check:* [orders.py](orders.py) confirms the class structure for all 12,300 such orders with N = 5 to 8, and for 308 random ones with N = 20 and 60. A similar fact is known: see El-Zahar and Sauer, and Winkler, as credited in [zenodo.25509850](https://zenodo.org/records/25509850). We haven't opened the first two.

## Theorem G. The rebuilt rule: nearly right, with noise at most √N

**Rule M.** Work out ranks in u and v from the order (average over the choices). On the N × N grid of ranks, give each cell the label of the nearest point. Make the grid monotone: in one of the four directions (rows or columns, forwards or backwards), replace each entry by the largest one after it. Use the direction that changes the grid least in total. With w the result, let M = ½Σ_k(−1/2ρ)^k((N−k)!/N!)Σ_{i₁<…<i_k, j₁<…<j_k}Πw(i_l,j_l).

**Let 0 ≤ μ ≤ M₀ ≤ ρ/4. (a) |M| ≤ 2.4 + 0.8√N always. (b) If μ is continuous almost everywhere, and monotone in one light-cone direction, the same way in every row, then E|M − G_μ|² → 0 as ρ → ∞ at fixed y and x. (c) At a uniform mass E M = G_μ at every density.**

*Proof of (a).* Suppose w doesn't increase with j. The other cases follow by swapping i with j, or reversing both. (N−k)!/N! is the mean of s^{−k} for s with density s^N e^{−s}/N!. So M = ½E_s f(N,N), where f = 1 on the edges and, with ε = 1/(2ρs),

f(i+1,j+1) = f(i+1,j) + f(i,j+1) − f(i,j) − εw_{ij}f(i,j).

Fix i. Let d_j = f(i,j+1) − f(i,j), a_j = 2 − j/N and E = Σa_jd_j², which starts at 0. One step sends d_j to d_j − εw_jf_j. Use 2f_jd_j = f_{j+1}² − f_j² − d_j² and add by parts, with a_{j−1}w_{j−1} − a_jw_j ≥ w_j/N. The new E is at most

E(1+εM₀) + 2εM₀ − (ε/N)Σ_{j≥1}w_jf_j² + 2ε²M₀(M₀ + Σ_{j≥1}w_jf_j²).

If s ≥ N/4 then εM₀ ≤ 1/2N and the sums cancel or help, so E → (1+1/2N)E + 1/N + 1/2N² at worst. After N steps E ≤ 1.5e^{1/2} < 2.5, and |f(N,N)| ≤ 1 + √(2.5N). For s < N/4 use |f| ≤ (1+1/√(8s))^{2N}. That part contributes at most (√N/2 + 0.354)^{2N}/N! ≤ (e/4)^N e^{1.416√N} ≤ 3.7. So |M| ≤ ½(1 + 1.59√N + 3.7).

*Proof of (b).* By Theorem F the ranks are right up to a flip and moves of 1, except with probability O(1/N). Let δ be the largest distance, in scaled ranks, from a cell to its nearest point, plus the largest gap between scaled ranks and scaled coordinates. Then δ → 0 in probability. Say that μ doesn't increase with v. The grid made monotone in that direction lies between the infimum of μ over the 2δ-ball at (u,v) and the supremum of μ(u′,v−2δ) over |u′−u| ≤ 2δ. Both tend to μ wherever μ is continuous. So that grid tends to μ in L¹. The direction chosen changes the grid no more than this one does, so its grid tends to μ in L¹ too. ½f(N,N) is the wave's series on that grid, with weight N²/(2ρs) → V/2 per step, and it's continuous in L¹. So M → G_μ in probability. And |M| ≤ ½L_N(−M₀/2ρ) ≤ ½I₀(√(2M₀N/ρ)), whose fourth moment stays bounded. So the mean square error tends to 0.

*(c)* M = ½L_N(μ/2ρ), as in Theorem A. ∎

**Limits.** (a) allows an error that grows like √N. Nothing proves that the error stays below the signal. If μ goes up and then down in both light-cone directions, M tends to the wave of the *wrong* mass. Rebuilding coordinates is well published (see [PRIOR-WORK.md](../search/PRIOR-WORK.md)), so don't present this as a surprise.

---

## Theorem H. Three and four dimensions

**H1 (KNOWN in part).** *Let D ≥ 3 and μ₀ > 0 be constant. No order-only rule that uses just the points between y and x, with E|K| finite, has E K = G_{μ₀} on any open range of volumes.*

*Proof.* Given n points, their random order doesn't depend on V. So E K = e^{−ρV}Σ(ρV)^n k̄_n/n! is analytic in V near V = 0. Inside the light cone G_{μ₀} is τ^{2−D} times a power series in τ² (D odd), or a power series in τ² (D even), with τ² ∝ V^{2/D}. That isn't analytic at 0. ∎ [Gravity 13](../../../papers/gravity/gravity-13/README.md) has this for D = 4 and bounded rules.

**H2 (exact on rough classes).** *Let D = 3 or 4, and let 𝒞 be the smooth μ with values in [μ₀−A, μ₀+A], with μ₀ > 0. Fix ρ and a timelike pair y ≺ x. If a data rule is exact on 𝒞 for that pair, then sup_{μ∈𝒞}E_μ K² = ∞, while |G_μ(y,x)| stays bounded on 𝒞.*

*Proof for D = 4.* The massless wave G₀ is the measure δ(t−r)/4πr on the light cone. For |μ| ≤ M every G_μ is G₀ plus a function bounded on the interval, uniformly in μ. Let S be the 2-sphere where the future cone of y meets the past cone of x. The product G₀(y,z)G₀(z,x) is a measure on S of total mass 1/8π. Let μ_w = μ₀ + Aψ_w, with ψ_w smooth, between 0 and 1, equal to 1 on S and zero further than w from S. By (1),

G_{μ_w} − G_{μ₀} = −A∫G_{μ₀}(y,z)ψ_w(z)G_{μ_w}(z,x)d⁴z.

**[NEW, simpler than the original]** The G₀G₀ part is −A/8π exactly. Every other part has at least one bounded factor. So it's at most a constant times the cone measure and the volume of the tube, and tends to 0 with w. Use the same web and the same random numbers for both backgrounds. K differs only if a point falls in the tube, which has probability p → 0. By Cauchy–Schwarz |G_{μ_w} − G_{μ₀}| ≤ √p(‖K‖_{μ_w} + ‖K‖_{μ₀}). The left side tends to A/8π, so the norms can't stay bounded.

*Proof for D = 3.* **[NEW: the referee gave only the idea.]** Here G_{μ₀} = cos(√μ₀ τ)/2πτ. Fix δ > 0 and let R be the part of the interval with τ(y,z)² > δ and τ(z,x)² > δ. Cut R into small cells of diameter at most η, with φ_c as in Theorem C. Use (2), which holds in any dimension, with the one-cell sets T = {c}. The one-point term of Ĝ({c}) is −A∫_cφ_cG_{μ₀}(y,z)G_{μ₀}(z,x)dz.

In every other term two points of the chain share a cell. All points between them in the chain are then within √2η of the first, so some neighbouring pair is that close. Let H = 1/2πτ, so |G_{μ₀}| ≤ H. H and its repeated compositions are integrable, with sums that converge. On R, H(y,·), H(·,x) and all compositions starting at y or ending at x are at most some C_δ. A short link can't start at y or end at x. So a term with one point fixed at z in c, and a short link elsewhere, is at most C_δ² times the integral of H over the ball of radius √2η, times convergent factors. Hence |Ĝ({c}) − one-point term| ≤ |c|·o(1), uniformly in c, as η → 0. By (2) and P(h_c = 1) ≤ ρ|c|,

liminf E_ξE K² ≥ (A²/ρ)∫_R G_{μ₀}(y,z)²G_{μ₀}(z,x)²dz.

Near S the integrand is about 1/((2π)⁴s₁s₂), with s₁ = τ(y,z)², s₂ = τ(z,x)² and volume element proportional to ds₁ds₂. So the right side tends to infinity as δ → 0. ∎

**We don't claim H2 for D ≥ 5.** The referee's wording did, but the wave there is more singular than a measure and neither argument was written for it.

**H3 (accuracy in 4D, rough masses).** *Let 𝒞₊ contain all continuous μ with values in [μ₀, μ₀+Δ]. For every ρ, every timelike pair and every data rule, right on average or not, sup_{𝒞₊}E|K − G_μ| ≥ Δ/16π.*

*Proof.* Use μ₀ and μ_w as in H2, with Δ for A. The two laws of the data are within total variation p → 0, so E₀|K−G_{μ₀}| + E_w|K−G_{μ_w}| ≥ (1−p)|G_{μ_w}−G_{μ₀}| → Δ/8π. ∎

**H4 (a limit on the gradient removes this).** *Let 𝒞_g be the μ with values in a fixed bounded range and gradient at most g, in the rest frame of the pair. (i) As ρ → ∞, sup_{𝒞_g}E|K−G_μ| ≥ (1−o(1))·g/(24√3 π²τ√ρ) for every data rule. (ii) Some rule told the positions has sup_{𝒞_g}E|K−G_μ| → 0. So does any class of bounded masses that share one modulus of continuity.*

*Proof.* (i) A bump of width w around S can be at most gw high. The argument of H3 gives gw/16π·(1−ρπ²τ²w²) at leading order, because the tube has volume about π²τ²w². The best w is 1/(πτ√(3ρ)). (ii) Give each place the label of the nearest web point in the interval, and let K be the exact wave for that mass. The distance to the nearest point tends to 0 in probability, uniformly over the interval. By (1), |G_μ−G_ν| ≤ C sup|μ−ν|, and everything is bounded. ∎

**[NEW]** A data rule sees only points between y and x, and those miss three quarters of that tube. So the floor in (i) can be doubled, to g/(12√3 π²τ√ρ). The value in (i) also covers rules that see the whole web.

**What H doesn't say.** H3 bounds the error of each run, not the error of the average. H2 and H3 need features far thinner than the web's spacing. Nothing here rules out a good approximate rule in 4D for smooth masses, or finds one. Whether an *order-only* rule achieves H4(ii) is open. The frozen rule's 4D results in [four-d](../four-d) aren't covered here. [Referee 3](../referee-3/REPORT.md) has checked them.

---

## Smaller results that stand unchanged

I read these but wrote no new proof. The proofs are in the files named.

| Result | Where | Limit |
| --- | --- | --- |
| **The approximate question as first frozen has a trivial yes.** Cut off the step-by-step rule's value. So ask for an error that's small at all τ | build Theorem 1, blind Theorem 11 | |
| **Accuracy floor in 2D.** At fixed τ, √ρ times the worst root mean square error over 𝒞 is at least 0.317·A·(∫g(y,z)²g(z,x)²dz)^{1/2} in the limit ρ → ∞, for any data rule. I recomputed the constant | blind Theorem 12 | Needs flicker finer than the spacing. It isn't growth |
| **Step-by-step rule at uniform mass** has E K² = W with λ = μ₀²/ρ | blind Theorem 9, Gravity 13 | |
| **Label-list rule is the only one of its kind** that's exact for all μ = f(u) | blind Theorem 4 | |
| **Any rule can be written as a recursion.** An exact one can't use only small intervals | blind Theorem 10 | Needs E\|K\| bounded on smaller intervals |
| **Noise of the frozen rule in any D**, with any bounded kernels, is subexponential if B = o(τ) | blind Theorem 15 | Says nothing about the average |
| **Rule X** (a local reference, told left from right) is exact | build Theorem 4 | Needs left and right |
| **Averaging for a wall standing still** keeps exactness and can't add noise | blind Theorem 16 | Needs left and right. Quietness isn't proved |

## Verdicts on the repairs

| Repair | Verdict | Note |
| --- | --- | --- |
| Referee 1: leave out the cells holding x and y | **HOLDS** | It is needed: with one cell, a rule that reads x's label beats the uncorrected bound ([nogo.txt](nogo.txt)). The follow-on sentence in blind Theorem 5, on the factor q^(−⟨\|T\|⟩), must also count only hidden cells |
| Referee 1: signal-relative form | **HOLDS** | Now stated with the supremum of the signal over the whole interval |
| Referee 1: factor x/(e^x−1) | **HOLDS as an estimate** | Leading order, one family of chequers, cells small against 1/√μ₀. Never call it proved |
| Referee 1: bounded gradient in 4D, and the floor | **HOLDS** | The floor is for ρ → ∞. The masses must also be bounded |
| Referee 1: infinite noise for "D ≥ 3" | **HOLDS WITH CHANGE** | D = 4 is right. D = 3 needed a proof, now written. D ≥ 5 isn't shown |
| Referee 1: short bound for steps | **HOLDS** | The label of x counts as the start of the chain |
| Referee 2: Theorem 6, corner cells | **HOLDS** | |
| Referee 2: "the bound can't be improved" | **HOLDS WITH CHANGE** | True for the average over random signs. Not shown for the worst μ in the class |
| Referee 2: Corollary 8 | **HOLDS** | Written out in full as C3 |
| Referee 2: Proposition 4′ | **HOLDS** | Say "average over the choices" where a choice is made. My run agrees within half a standard error, with bad cells present ([orderonly.txt](orderonly.txt)) |
| Referee 2: the order fixes the ranks | **HOLDS** | It no longer rests on Gallai's theorem |

## Who checked what

Every reader was an AI agent.

| Part | Written by | Checked by | Not yet checked by anyone |
| --- | --- | --- | --- |
| A, B2 | Blind agent | Referee 1 (proof and own simulation), third reader | |
| B1 | Referee 1 | Third reader | |
| C1 | Blind agent and builder, separately | Referee 1 (blind's), referee 2 (builder's), third reader (repairs, merger) | Step 2's explicit bounds |
| C2 | Both, and Gravity 13 | Both referees, third reader | The bound ¼ |
| C3 | Builder, referee 2 | Third reader | My written-out version |
| D | Builder | Referee 2 | |
| D2 | Builder (sketch), referee 2 | Third reader | |
| E | Blind agent and builder | Both referees, each for their own version | The formula for every μ ≥ 0 |
| F | Referee 2 | Third reader | The new proof without Gallai |
| G | Builder, referee 2 for (b) | Referee 2 for (a) and (c), third reader for all | |
| H1, H3 | Blind agent | Referee 1, third reader | The shorter remainder bound |
| H2 | Referee 1 | Third reader | All of the D = 3 proof |
| H4 | Referee 1 | Third reader | The factor of 2 |

**Before any of this goes in a paper,** a fresh referee should read the parts marked [NEW]. If time is short, read C1's step 2 first, since the no-go rests on it. The originals' softer argument at that point has been refereed.

## Checks run for this file

[orders.py](orders.py) (Theorem F), [orderonly.py](orderonly.py) (D2), [bounds.py](bounds.py) (C2 against its exact series, the constants in C, H and the accuracy floor), [nogo.py](nogo.py) (step 2's bound (i), the one-cell example, B1 for one and two switches), [labels.py](labels.py) (Theorem E for a background that isn't a product). Outputs are in the matching `.txt` files.

## What this leaves open

1. Is there an order-only rule in 2D that's exact and quiet for a wall standing still?
2. For masses with a bounded gradient, does exactness force any growth in noise at all? The proof here gives nothing at fixed cell size as τ → ∞.
3. In 4D, is there an order-only rule whose error goes to zero uniformly over masses with a bounded gradient?
