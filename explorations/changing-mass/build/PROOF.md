# Proofs

*One AI agent, 28 December 2026. Nobody else has checked these yet. "GR13" is [Gravity 13](../../../papers/gravity/gravity-13/README.md).*

## Setting

Two dimensions, light-cone coordinates u, v with dt dx = du dv. The web is a Poisson sprinkling of density ρ. The interval from y = (0,0) to x = (L_u, L_v) has volume V = L_u L_v = τ²/2, and holds N points. The background μ is measurable with |μ| ≤ W on the interval.

The true wave G_μ(p,q) for □ + μ, with □ = 2∂_u∂_v, is the Born series with g_0 = ½ on p ≺ q:

  G_μ(p,q) = ½ Σ_k (−½)^k ∫_{p≺z_1≺…≺z_k≺q} Πμ(z_i) dz.

It obeys G_μ = G_r − G_r(μ−r)G_μ for any two backgrounds μ, r. For constant μ = m² it is g = ½J₀(mτ).

**Chain sum.** For points B of density ρ_B with labels, C_B(μ; p,q) = ½Σ_k(−1/2ρ_B)^k Σ_{k-chains of B strictly between} Πμ. By Mecke's formula E C_B = G_μ, for every μ (KNOWN: Johnston; GR13 Theorem 1 for constant μ).

**Splitting.** Colour each point A or B by a fair coin. A and B are independent sprinklings of density ρ/2. A rule that depends on the colouring becomes a fixed function of order and labels when we average over all 2^N colourings. That keeps the mean and can only lower the mean square (Jensen). So bounds proved for a random colouring hold for the averaged rule.

---

## Theorem 1. The question as frozen has a trivial yes

**Let C be the chain sum on the whole web, and K = C cut off to the range [−(N+1), N+1]. Then K uses only order, labels and ρ. For every bounded background E K² ≤ E(N+1)², a polynomial in τ. And E|K − G_μ|² → 0 as ρ → ∞ at fixed y, x, μ.**

*Proof.* The first two parts are clear, N being Poisson of mean ρτ²/2. For the third, G_μ is a fixed number, and N → ∞ in probability. When |G_μ| ≤ N+1 the cut-off can only bring C closer to G_μ. Otherwise |K − G_μ| ≤ N + 1 + |G_μ|, on an event {N + 1 < |G_μ|} whose probability goes to 0 while N is bounded there. And Var C → 0: exactly as in GR13 Appendix A(iii), E C² = M with M = G_μ² + ρ^{−1}G_μ²μ²∗M (a composition along chains). So Var C is at most (1/ρ)·const at fixed τ, because |G_μ| ≤ ½I₀(√W τ). ∎

**What this rule is worth: nothing.** Once the chain sum's noise has grown it returns noise, cut off. So R2 (approximate) and R3 don't exclude useless rules. The test that does is **R2u: at fixed density, the error K − G_μ stays small at every τ, and gets smaller at every τ as the spacing shrinks.** Exactness (R2 exact) also excludes it.

---

## Theorem 2. One order-only rule that is exact for every background and quiet at every uniform mass

**Rule U.** Colour the points. Let r be the median label of A (an actual label, the lower one if N_A is even; 0 if A is empty). Let ρ_B = ρ/2, δ = μ − r, and for p ≺ q with n points of B strictly between them let Q(p,q) = ½L_n(r/2ρ_B). Put

  U = Σ_k (−1/ρ_B)^k Σ_{y≺z_1≺…≺z_k≺x, z_i∈B} Πδ(z_i) · Q(y,z_1)Q(z_1,z_2)…Q(z_k,x),

averaged over all colourings.

**(a)** U uses only order, labels and ρ. **(b)** E U = G_μ exactly, at every density, for every bounded measurable μ. **(c)** If μ = m² > 0 is uniform, U = ½L_{N_B}(m²/ρ) for every colouring with a point in A. So E U² ≤ ¼Σ_j (κ^j/j!)J_j(mτ)² + e^{−ρτ²/4}E C_B², with κ = m²/ρ. The last term is for colourings with no point in A, and it dies away, since E C_B² ≤ e^{Cτ}. So E U² → 0 like 1/τ, for every uniform mass at once. **(d)** Let 0 ≤ μ ≤ W, with μ = m² outside a bounded region Ω. Then E U(0,x)² is bounded for all x.

*Proof.* (a) Clear.

(b) Fix A, hence r. B is independent of A. By Mecke, inserting z_1…z_k gives ρ_B^k∫dz. The open intervals (z_i,z_{i+1}) are disjoint, so the Q's are independent, and E Q(p,q) = ½J₀(√r τ(p,q)) = G_r(p,q) (GR13 Theorem 1; the identity is polynomial in r, so it also holds for r < 0). So E[U|A] = Σ_k(−1)^k∫Πδ ΠG_r = G_μ. Absolute convergence: replace every factor by its absolute value and |L_n(x)| by L_n(−|x|), whose mean is finite; the result is the Born series with kernel ½I₀.

(c) If A isn't empty, r = m² and δ = 0. Use GR13 Theorem 1(ii) at density ρ/2, where μ/2ρ_B = m²/ρ.

(d) Let F be the event that r = m². On F, δ is zero outside Ω, |Q| ≤ k_0 = ½e^{W/2ρ_B}, and so |U| ≤ k_0Π_{b∈B∩Ω}(1 + k_0W/ρ_B). Its moments don't depend on x. On the complement of F, A has at least as many points in Ω as outside it. That event depends on A only and has probability at most e^{−cτ²} for large τ. Given any A, |U| ≤ the chain sum with weight k_0 on each step and W/ρ_B at each stop. That has a mean square at most e^{Cτ} with C = C(W,ρ), by GR13 (Appendix A(iii), with −m²/ρ replaced by W/ρ_B). And e^{−cτ²}e^{Cτ} → 0. ∎

**So exactness for every background doesn't force the chain sum, and doesn't force growing noise at uniform masses.** The chain sum and U are both exact everywhere, and at m² uniform one grows like e^{στ} while the other dies away.

**How much freedom an exact rule has.** Take rules that are polynomials in the labels, K = Σ_S w_S(order)Π_{i∈S}μ_i with S running over sets of points. Let S have k points in positions Z. Then K is exact for every background if and only if, for each k and n and almost every Z,

  E[w_S | n points, S at Z] = ½(−1/2ρ)^k · 1[Z is a chain].

(Mecke gives E K = Σ_k(ρ^k/k!)∫Πμ(z_i)E[w | extra points at Z]; a symmetric multilinear form in μ fixes its symmetric kernel; and a power series in ρV fixes each n.) So w_S is fixed on average and nothing else is. The conditions number (n choose k)²k! at most (polynomials of degree n−k in the u's and in the v's, for each relative order of S), against (n choose k)n! labelled patterns. The ratio is 1/(n−k)!. *(This is for rules that also know left from right. Order alone has fewer patterns.)* Only the terms with k close to n are forced.

---

## Theorem 3. Masses that vary along one light-cone direction

**Let e_k be the elementary symmetric polynomial of the labels between y and x, and K_s = ½Σ_k (−1/2ρ)^k e_k(μ_1,…,μ_N)/k!. If μ depends on u only, or on v only, then E K_s = G_μ exactly. If also 0 ≤ μ ≤ W, then**

  **E K_s² = ¼Σ_j (κ^j/j!) J_j(X)² ≤ ¼e^{κ},  X² = 2L_v∫μ du,  κ = ⟨μ²⟩/(2ρ⟨μ⟩) ≤ W/2ρ.**

*Proof.* Let c = 1/2ρ. Given N, E e_k = (N choose k)⟨μ⟩^k. So E K_s = ½Σ_k(−cρV⟨μ⟩)^k/k!² = ½J₀(X), X² = 4cρV⟨μ⟩ = 2L_v∫μdu. In the variable s = ∫μdu the equation 2∂_u∂_vφ = −μφ becomes 2∂_s∂_vφ = −φ, so G_μ = ½J₀(X) too. (Where μ = 0 nothing changes with u.) Adding points z_1…z_j to the web changes K_s by D^jK_s = ½(−c)^jΠμ(z_i)·Σ_l(−c)^l e_l/(l+j)!, with mean ½(−c)^jΠμ(z_i)(X/2)^{−j}J_j(X). Put this in the chaos formula (GR13 eq. 2) and use (X/2)² = cρV⟨μ⟩. ∎

A jump in mass across a light ray, and any slow or fast variation along u, are covered. The rule doesn't even use the order, only the labels. It is **wrong** for other backgrounds.

---

## Theorem 4. A better reference, for a rule that knows left from right

This rule also needs to know left from right. That means it knows each point's rank in u and its rank in v. (See Proposition 4′ for order alone.)

**Shuffle average.** Let p ≺ q, and let r be a function that is constant on each cell of the grid of light rays through the points of A. Let n points of B lie strictly between p and q. Let i ↦ a_i be the A-strips of their u's in increasing order, and j ↦ b_j those of their v's. Define

  Q_r(p,q) = ½Σ_k (−1/2ρ_B)^k ((n−k)!/n!) Σ_{i_1<…<i_k, j_1<…<j_k} Π r(a_{i_l}, b_{j_l}).

**Lemma 4.** E[Q_r(p,q) | A] = G_r(p,q).
*Proof.* Given n and A, the u's and the v's of the B points are independent uniform samples. So given the set of u's and the set of v's, the pairing is a uniformly random permutation σ. The chain sum C_B(r) over these points is Σ_k over i_1<…<i_k with σ increasing on them. A given increasing pattern j_1<…<j_k has probability (n−k)!/n!. So Q_r = E[C_B(r) | A, set of u's, set of v's], and E[C_B(r)|A] = G_r. ∎

For constant r, Q_r = ½L_n(r/2ρ_B), because Σ_{patterns} 1 = (n choose k)².

**Rule X.** r(cell) is the label of the point of A nearest to that cell in rank (or any other rule that uses only A). Then as in U,

  X = Σ_k (−1/ρ_B)^k Σ_{chains in B} Π(μ−r)(z_i) · ΠQ_r.

**Theorem 4. E X = G_μ exactly, at every density, for every bounded measurable background. At a uniform mass X = U.**
*Proof.* Theorem 2(b), with Lemma 4 for the mean of Q_r. Given A, Q_r(p,q) depends only on the points of B strictly between p and q, so the factors are again independent. ∎

**A fast formula.** (n−k)!/n! is the mean of s^{−k} when s has the density s^n e^{−s}/n!. So Q_r is the mean over s of D(s) = ½f(n,n), where f(i,0) = f(0,j) = 1 and

  f(i+1,j+1) = f(i+1,j) + f(i,j+1) − f(i,j) − r(a_i,b_j)f(i,j)/(2ρ_B s).

This is an ordinary finite-difference wave equation on the ranks.

### Proposition 4′. Order alone is enough for exactness

The order fixes left and right up to an overall flip, except inside small blocks (two unrelated points with the same relations to everything else, for example).

**There is a rule X′ that uses only order, labels and ρ, and has E X′ = G_μ exactly for every bounded measurable background.** *(Not simulated.)*

*Construction.* Given A, list all ways σ of giving A ranks in u and v that reproduce its order. Keep one of each flipped pair. The relations of a further point z to the points of A form its type. Each σ allows a set of cells for each type. Call a type *good* if every σ in the list allows one cell only, and the same one. Let r be a function on good cells, chosen from A's order and labels (averaged over choices if there are ties), and r = 0 on all other cells. For p ≺ q let Q′_r(p,q) be the mean of C_B(r) over all pairings of the u's with the v's of the *good* B points strictly between p and q that leave every one of them in a good cell and inside the interval. Then put Q′_r in the formula for X.

*Proof.* The true ranks of A are one of the σ's or its flip, and a flip doesn't change C_B(r). So for good points the listed cell is the true one. Given A, the good B points strictly between p and q form a sprinkling of a union of parts of cells, independent of the rest. Given their number, their u's and v's, the pairing is uniform over the allowed ones. So E[Q′_r|A] is E[C_B(r)|A] = G_r, because bad cells carry r = 0. The sum over chains depends on a good point only through its cell and on the ranks of good points relative to each other. Averaging over pairings within the same strips makes the result depend only on the number of points in each strip and column (and on which cells the interval cuts, which p and q's own types fix or leave open: in that case average over the allowed cells of p and q *after* restricting r to the cells for which nothing changes). ∎

> **Weak point, marked by me.** The last bracket is the delicate step: an end point p that is itself of a bad type sits in one of two cells, and then the strip counts inside (p,q) have to be handled as said. I haven't tested X′ in a program. A referee should treat Proposition 4′ as a proof sketch. Theorem 2 needs none of this and is order-only.

---

## Theorem 5. The rebuilt wave never grows exponentially

**Lemma 5.** Let n ≥ 1, 0 ≤ w_ij ≤ W for 0 ≤ i,j < n, with w_ij not increasing in j for each i, and W ≤ ρ/4. Then

  |Q| = |½Σ_k(−1/2ρ)^k((n−k)!/n!)Σ_{i_1<…,j_1<…}Πw| ≤ 2.4 + 0.8√n.

By symmetry the same holds if w is monotone, up or down, in i for each j, or in j for each i.

*Proof.* Write Q = ½E_s f(n,n) as above, with ε = 1/(2ρs). Let f_j be the values at step i, d_j = f_{j+1} − f_j for 0 ≤ j < n, a_j = 2 − j/n, E = Σ_j a_jd_j². At i = 0, f = 1 and E = 0. The recursion is d_j → d_j − εw_jf_j, with f_0 = 1. So

  E′ = E − 2εΣa_jw_jf_jd_j + ε²Σa_jw_j²f_j².

Use 2f_jd_j = f_{j+1}² − f_j² − d_j² and b_j = a_jw_j. Since a and w don't increase, b_{j−1} − b_j ≥ w_j/n. Summing by parts,

  Σb_j(f_{j+1}² − f_j²) ≥ −b_0 + (1/n)Σ_{j≥1}w_jf_j².

So E′ ≤ E + 2εW − (ε/n)Σ_{j≥1}w_jf_j² + εW E + 2ε²W(W + Σ_{j≥1}w_jf_j²). If s ≥ nW/ρ then 2ε²W ≤ ε/n, and the sums over j ≥ 1 cancel or help. Then εW ≤ 1/2n and E′ ≤ (1 + 1/2n)E + 1/n + 1/2n². After n steps E ≤ e^{1/2}·1.5 < 2.5. So |f(n,n)| ≤ 1 + Σ|d_j| ≤ 1 + √(2.5n).

Since W/ρ ≤ ¼ this covers s ≥ n/4. For s < n/4 use |f| ≤ Σ_k(n choose k)²(W/2ρs)^k ≤ (1 + 1/√(8s))^{2n}. Its share of the mean is at most
∫_0^{n/4}(√s + 1/√8)^{2n}e^{−s}ds/n! ≤ (√(n/4) + 0.354)^{2n}/n! ≤ (e/4)^n e^{1.416√n} ≤ 3.7.
So |Q| ≤ ½(1 + 1.59√n + 3.7). The other cases follow by swapping i and j, or by reversing both, which maps chains to chains. ∎

**Rule M.** Work out ranks in u and v from the order (choose any solution, and average over the choices). On the N × N grid of ranks, give each cell the label of the nearest point. Then make every row monotone by replacing each entry with the largest one after it, in whichever of the four directions (rows or columns, forwards or backwards) changes the grid least in total. Let M be ½E_sf(N,N) with these labels and the full density ρ.

**Theorem 5. Let 0 ≤ μ ≤ W ≤ ρ/4. (a) |M| ≤ 2.4 + 0.8√N always, so E M² ≤ 12 + 0.7ρτ². (b) If μ is continuous except on finitely many smooth curves, and monotone in one of the two light-cone directions, then E|M − G_μ|² → 0 as ρ → ∞. (c) At every uniform mass, E M = G exactly at every density.**

*Proof.* (a) Lemma 5, and (x+y)² ≤ 2x² + 2y². (b) At fixed interval, ranks divided by N tend to coordinates uniformly, for the true choice of left and right. The nearest point's distance tends to zero, so the grid tends to μ in L¹. The monotone step changes the grid by an amount that tends to zero in the true direction, so also in the direction chosen. s/N → 1 in the mean. f is a Born series with bounded kernels, continuous in the L¹ norm of the background. |M|² is bounded by a series that converges uniformly at fixed τ (|M| ≤ ½I₀-type bound with N/ρ), so means converge too. Other choices of left and right that fit the same order differ by an overall flip, which changes nothing, and by turning blocks round. (A block is a set of points that all have the same relations to every point outside it. I'm using the standard structure of two-dimensional orders here, and haven't written it out.) A block takes up consecutive ranks in both directions, and a random permutation of N has one of size between εN and (1−ε)N with probability tending to 0. So, after a flip if needed, ranks move by o(N). (c) M = ½L_N(m²/2ρ). ∎

This includes a step in mass across any timelike straight line, across any spacelike one, and any slow change that keeps going the same way. **It is a bound, not a claim of accuracy:** (a) alone allows errors that grow like τ. The simulations show errors that *fall* with τ.

---

## Theorem 6. Exact for all backgrounds, including rough ones, forces exponential noise

Here the rule may use **anything**: the coordinates of the points, any frame, extra random numbers, and a different formula for every pair y, x. The only restriction is that it sees the background only at the points of the web.

Fix m > 0 and 0 < Δ. Let 𝒞 be the smooth backgrounds with values in [m² − Δ, m² + Δ].

**Theorem 6. Suppose E K = G_μ(y,x) for every μ in 𝒞. Then for every τ and every ε > 0 there's a probability law on 𝒞 for which**

  **E G_μ² ≤ ¼J₀(mτ)² + ε  but  E K² ≥ M_Δ(τ) − ε,**

**where M_Δ = g² + (Δ²/ρ)g²∗M_Δ, g = ½J₀(mτ). By GR13's Appendix A(iii) with c = Δ²/2ρ,**

  **M_Δ(τ) = c I₀(σ_Δτ)/(4√(4m⁴+c²)) + O(1),  σ_Δ² = 2m²(√(1 + Δ⁴/16m⁴ρ²) − 1),  σ_Δ ≈ Δ²/4mρ for small Δ²/m²ρ.**

*Proof.* Cut the interval into light-cone squares c of side η. Take smooth χ_c between 0 and 1, supported in c and equal to 1 on all but a fraction η of it. Let ξ_c = ±1 be independent fair signs, independent of the web, and μ = m² + ΔΣ_cξ_cχ_c.

*Step 1, an inequality.* Let N(c) be the number of web points in c, and π = P(N(c) ≥ 1) = 1 − e^{−ρη²}. For a finite set S of cells let φ_S = Π_{c∈S}ξ_c 1[N(c) ≥ 1]/√π. These are orthonormal: a sign that appears once averages to zero, and E φ_S² = 1. So by Bessel's inequality E K² ≥ Σ_S(E Kφ_S)² (if E K² is infinite there's nothing to prove). If N(c) = 0 for some c in S then K doesn't depend on ξ_c, and averaging over ξ_c gives 0. So the indicators can be dropped, and since K is exact,

  E[KΠ_{c∈S}ξ_c 1[N(c)≥1]] = E[KΠ_Sξ_c] = E_ξ[G_μΠ_Sξ_c] =: Ĝ(S).

Hence **E K² ≥ Σ_S Ĝ(S)²(1 − e^{−ρη²})^{−|S|}.**

*Step 2, the size of Ĝ.* Let S = {c_1,…,c_k} with every point of c_i before every point of c_{i+1}. Averaging over the signs in S gives an integral of the k-th mixed derivative of G_μ in the values s_i ∈ [−1,1] of those signs:

  Ĝ(S) = E 2^{−k}∫ds (−Δ)^k∫_{c_1×…×c_k}G_μ(y,z_1)G_μ(z_1,z_2)…G_μ(z_k,x)Πχ(z_i)dz_i.

As η → 0, E|G_μ(p,q) − g(p,q)|² → 0 uniformly in p, q: expand in the signs with kernel g. The j-th term's mean square is an integral over 2j points of a product of 2j signs, which vanishes unless the points fall in the same cells in pairs, so each term tends to 0 with η. The terms are bounded by those of a convergent series that doesn't depend on η, so the sum does too. Fixing k signs changes the background on an area kη². All G's are bounded by ½I₀(√(m²+Δ)τ). So Ĝ(S) = (−Δη²)^k(Πg + o(1)), uniformly.

*Step 3, the limit.* 1/π ≥ 1/ρη². So for each k_0, E K² ≥ Σ_{k≤k_0}Σ_{chains of cells}(Δ²η²/ρ)^k(Πg² + o(1)), a Riemann sum for Σ_{k≤k_0}(Δ²/ρ)^k∫_{chains}Πg². Let η → 0, then k_0 → ∞. That is M_Δ. And E G_μ² → g² by step 2. ∎

**Corollary 7 (no-go).** *No rule that is exact on 𝒞 has noise that stays within a subexponential factor of the true wave. That is, for no function A(τ) with ln A(τ) = o(τ) does E K(y,x)² ≤ A(τ)(1 + sup_{y⪯p≺q⪯x}G_μ(p,q)²) hold for every μ in 𝒞.*

*Proof.* Average over the law above. The G_μ are bounded and equicontinuous in (p,q), so the L² convergence of step 2 is uniform and the average of the right side tends to at most A(τ)(1 + ¼) + ε. The left is at least M_Δ − ε. ∎

**Corollary 8 (one background).** *If K(y,x) sees only the background between y and x, and is exact on 𝒞 for every x, then there's one single μ in 𝒞 and a sequence x_j on the time axis with τ_j → ∞ for which E K² ≥ e^{sτ_j}(1 + sup_{p≺q⪯x_j}G_μ²), for any chosen s < σ_Δ.*

*Proof.* Build μ outwards. Suppose it's fixed on the interval I_j up to a point just beyond x_j. Put mass m² outside I_j, and random signs in the cells of I_{j+1} outside I_j. Repeat the proof with g replaced by the wave G̃ of the patched background. Keep only chains whose first cell c_1 lies next to the light cone of y, at v just beyond I_j. There G̃(y,z_1) is close to its value ½ on the light cone. The future of z_1 doesn't meet I_j, so all later factors are g. The bound becomes a positive constant (depending on j) times M_Δ at time τ_{j+1} − O(1). And sup G̃² is finite, because outside I_j the patched wave is the uniform-mass wave plus a bounded source. (G̃ differs from g by −g(μ−m²)G̃, an integral over I_j with bounded G̃.) So for τ_{j+1} large enough some choice of signs has the property. ∎

**What does it say?** The web samples the background at points spaced by ℓ. Variations finer than ℓ are visible only point by point. To be exactly right on average for all of them, a rule has to weight each point's label by at least 1/ρ, at every stop, and that is the chain sum's noise with Δ in place of m². Rules U and X do obey the bound. **It isn't special to causal order, or to relativity.**

**How exactness matters.** Σ_SĜ(S)² over non-empty S tends to 0 with η. So the bound says nothing about a rule whose average is wrong by a fixed ε, however small: subtracting a bias of that size can remove every term. Theorem 5's rule escapes that way.

**Slowly varying backgrounds, CONJECTURE.** If 𝒞 is narrowed to |∂μ| ≤ Λ, the same inequality with cells of side η ~ ℓ and signs of size Δ ~ Λℓ gives a forced growth above that of the true wave, at a rate of order σ ~ Λ²ℓ⁴/m. Compare m³ℓ²/4 for the chain sum. I haven't controlled the error terms at fixed η as τ → ∞. Rule X with nearest-point labels has residual label errors of size Λℓ, so its growth should have the same form.

**Four dimensions, CONJECTURE (leading-order calculation only).** Take a smooth source and a smooth detector, and the same random signs on cells of side η. The terms with two cells contain the square of the cell-averaged retarded wave δ(t−r)/4πr, which is about (1/4πrη)² within η of the light cone. So Σ over pairs is about (Δ⁴/ρ²)∫φ²h²·(dr/4πη), which grows like 1/η. So in 4D a rule that's exact for all smooth backgrounds in 𝒞 would have **unbounded** noise already at fixed τ. The higher Born terms need bounding before this is a theorem.
