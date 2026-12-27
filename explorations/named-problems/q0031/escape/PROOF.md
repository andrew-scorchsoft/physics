# Proofs

> **Superseded on 27 December 2026.** Use the proofs in [Gravity 13](../../../../papers/gravity/gravity-13/README.md). [A second referee](../../final-checks/referee-mass/REPORT.md) couldn't break the main theorems, but asked for these changes: Theorem 3 needs λf(0) ≠ 1. Theorems 2 to 4 give growth along a sequence of times (a lim sup), and need R > 0. The "exactly when" in Theorem 5(c) isn't proved below, but the referee's report proves it.

[Another AI agent](../../referee-escape/REPORT.md) checked these. The theorems hold, and we've made its small repairs. Nobody has re-read the repairs, and no specialist has checked anything. "Step 1" to "Step 5" and (H) mean `../no-go/PROOF.md`.

**Setting.** Poisson sprinkling of density ρ (set to 1 unless shown), dimension D ≥ 2. K is a retarded kernel that depends only on the order between two elements. The field with a potential is φ = K(J − Vφ/ρ), so its response is G_V = K(1 + VK/ρ)⁻¹. For constant V = m² this is a mass. Write u = value of a weight when nothing lies between, V(ζ) for interval volume, and D_A for the alternating sum over adding the points A.

**Averages (KNOWN).** Links of one chain use disjoint intervals, so E G_V is exactly the repeated insertion of E K. In 2D with K = ½ that's exactly the massive average. **Corrected:** we first said this holds for any massless average. For 4D links it holds only as the density goes to infinity. At fixed density the average itself grows, at about 0.61 m³ℓ² for small mℓ.

## Theorem 1. Any bounded function of the count grows when repeated

**Let U = k(n) be any bounded function, not identically zero, of the number n of elements between. No decay is assumed. Then the mean square of (1−U)⁻¹ grows exponentially in proper time.**

So if K = k(n) is any bounded count kernel, G_V with constant V ≠ 0 grows, for every V.

*Proof.* The proof of Theorem A uses (H) only through bound (2) on K_m(u,v) = E D_A U, where A is a chain of m points inside (u,v). We replace (2).

- Given that the m points are present, adding j of them raises n by j. So D_A U = Δ^m k(N) with N Poisson of mean v = V(u,v), and K_m = k̄^{(m)}(v), where k̄(v) = e^{−v} Σ k(n) vⁿ/n!.
- k̄ is entire, and |k̄(v+z)| ≤ M exp(|v+z| − v − Re z). On |z| = r ≤ v/2 the exponent is at most r²/v. Cauchy's estimate with r² = mv gives, for v ≥ 4m,

  |K_m| ≤ M m! (mv)^{−m/2} e^m ≤ e√m M (m/v)^{m/2}.   (2′)

  Always |K_m| ≤ 2^m M.
- Step 3, m = 1 and 2: outside a set of small measure v → ∞ uniformly, so K_m → 0 by (2′). Inside that set K_m is bounded.
- Step 3, m ≥ 3: τ(u,v) ≥ const·mE, so v ≥ const·(mE)^D ≥ const·m²E². Then |K_m| ≤ const·√m (const·mE²)^{−m/2}, and Σ_m K_m b^m → 0 as E → ∞ for every b.
- k̄ is analytic and not zero, so (N) holds. Steps 0, 4 and 5 are unchanged. ∎

The same proof covers a sum of a bounded count function and weights obeying (H), if the average of the sum is not identically zero.

## Theorem 2. Functions of one local weight: growth exactly when the function has a singularity

**Let U obey (H) or be a bounded count function, with u = U(empty) ≠ 0. Let F(s) = Σ F_k s^k have radius of convergence R > 0, and let F(U) = Σ F_k U^k (a finite sum between any two elements). Then**

- **if F is entire, E|F(U)(x,0)|² grows more slowly than e^{στ} for every σ > 0;**
- **if R is finite, it grows exponentially: lim sup ln(E|F(U)|²)/τ > 0.**

*Entire case.* For every ε > 0, |F_k| ≤ C_ε ε^k. So |F(U)(x,0)| ≤ C_ε S, where S sums (εM)^k over all chains of k steps. S is the constant-weight recursion with a = εM. Its mean square obeys m = ḡ² + ḡ²∗m exactly (`../../blind-noise/REPORT.md`, Result 1). By scaling, ḡ = a f(a^{1/D}τ) with f ≤ const·e^{cs}. Hence ∫ḡ² e^{−λt}d^Dx = a Ψ(λa^{−1/D}) with Ψ(3c) finite. Take λ = 3c a^{1/D}. For small a this integral is below 1, so ∫m e^{−λt} is finite. m is increasing in τ (all its terms are positive, and a longer interval contains a boosted copy of a shorter one), so m grows no faster than e^{λτ}. λ → 0 as ε → 0. ∎

*Singular case.*

1. **Amplitudes.** Let R_t = Σ_{k≥1} t^k U^k. For fixed points z₁…z_n, E D^n R_t is entire in t, and E D^n F(U) = Σ_k F_k [t^k] E D^n R_t.
2. **Test steps.** Let S₊ be the steps with volume in [β/2, β], energy in [E, E²] and direction within 30° of +x. Let S₋ be its mirror image and W its volume. W → ∞ as E → ∞ with β fixed. Average over steps lying alternately in S₊ and S₋, with x = z_{n+1} averaged too. Let Φ_n(t) be the average of E D^n R_t and a_n = Σ_k F_k [t^k]Φ_n. By Cauchy–Schwarz and the chaos expansion (1),

   ∫ E|F(U)(x,0)|² dx ≥ W^{n+1}|a_n|²,   (3)

   over the x that n+1 steps can reach. These have τ ≤ c_E n and volume at most a power of n.
3. **Renewal.** A chain either stops at z_i or jumps over it, and the amplitude factorises at every stop. By mirror symmetry,

   Σ_n Φ_n(t) w^{n+1} = 1/(1−B(w,t)) − 1, with B = Σ_{j≥1} w^j β_j(t).

   β₁(t) is the average of Σ_k t^kŪ^{∗k} over S₊. As β → 0 it is u t(1 + o(1)), uniformly for |t| ≤ 2/R. β_j for j ≥ 2 collects the terms that jump all j−1 points between two stops. By Step 3 (or (2′)) Σ_j |β_j(t)| b^j → 0 as E → ∞ for every b, uniformly for |t| ≤ 2/R.
4. **Transfer of singularities.** Choose β small and then E large, so that B = uwt(1 + tiny) + tiny for |t| ≤ 2/R and |w| ≤ 3R/|u|. By Rouché, 1 − B has exactly one zero t = τ(w) in |t| < 2/R when |w| is a little above R/(2|u|), and s(w) = 1/τ(w) is within a small relative error of uw and one-to-one.
   - A(w) = Σ a_n w^{n+1} equals the integral of F(1/t)/(1−B) − F(1/t) over a circle |t| = r′ just above 1/R, while |w| is below about R/|u|.
   - Let Ã(w) be the same integral over |t| = 2/R. It is analytic for |w| from a little above R/(2|u|) up to 2R/|u|, because the zero then stays inside the circle.
   - Where both hold, Ã − A is the residue at τ(w), so F(s(w)) = c(w)[A(w) − Ã(w)] with c = τ ∂B/∂t, which is analytic.
   - Suppose |a_n| ≤ C q^n with q < (1−δ)|u|/R. Then A is analytic past |w| = R/|u|, so F is analytic on a full ring that contains |s| = R. That contradicts the radius R.

   So **lim sup |a_n|^{1/n} ≥ (1−δ)|u|/R**, for all large E.
5. W → ∞ with E, so choose E with W(|u|/2R)² > 1. Then the right side of (3) grows exponentially for infinitely many n. ∎

## Theorem 3. At most one value of the mass escapes

**Let K = f(U) with f entire and not constant, and U as in Theorem 2. (So K itself is safe.) Then the response with coupling λ, K(1−λK)⁻¹, has a mean square that grows exponentially for every λ ≠ 0, with at most one exception. If f is a polynomial there is no exception.**

*Proof.* The response is F(U) with F = f/(1−λf). It is entire only if f never takes the value 1/λ. By Picard's little theorem a non-constant entire function misses at most one finite value, and a polynomial misses none. Otherwise F has a pole, since f ≠ 0 there, and Theorem 2 applies. ∎ (If f(0) = 1/λ the recursion cannot be started at all.)

- **Johnston 4D:** f(s) = cs. No exception.
- **2D, C(exp(L) − 1), C = e^γ/2:** the missed value is −C. The exception is m² = ρ/C = 2e^{−γ}ρ = 1.1229ρ, and there G = C(1 − exp(−L)).
- **2D, the published form C exp(L)** ([2604.24812](https://arxiv.org/abs/2604.24812), eq. 46): the missed value is 0, so no finite mass is an exception.

## Theorem 4. The exception never has an exact mass shell

**Take U = L, the link matrix, D ≥ 2. If F is entire, the average of F(L), as far as it is F(L̄(p)), has no pole at any p² = −m² ≠ 0. So any function of L whose average has a massive mass shell grows.**

*Proof.* L̄(p) = const·∫ τ^{D−1} (pτ)^{1−D/2} K_{D/2−1}(pτ) e^{−cτ^D} dτ. The factor e^{−cτ^D} with D ≥ 2 beats the growth of the Bessel function on every sheet, for D = 2 because the exponent is quadratic. So L̄ continues along every path that avoids p² = 0, and is finite there. F(L̄) is then finite too. A pole at −m² needs a singularity of F at the finite point L̄(−m²), so F is not entire. ∎

**Why massless is different.** Its mass shell is p² = 0, where L̄ is infinite. The singularity sits at s = ∞, and an entire function is allowed one there.

## Theorem 5. Localised potentials

**(a) V bounded and zero outside a bounded region Ω of spacetime.** For any bounded K and any source J on finitely many elements, |φ(x)| ≤ M‖J‖₁ (1 + M v/ρ)^{N(Ω)} for every x, with v = sup|V| and N(Ω) the number of elements in Ω. *Proof:* take the elements y₁, y₂, … of Ω in time order and let S_j = ‖J‖₁ + (v/ρ)Σ_{i≤j}|φ(y_i)|. Then |φ(y_j)| ≤ M S_{j−1}, so S_j ≤ (1 + Mv/ρ)S_{j−1}. N(Ω) is Poisson, so every moment is finite and **does not depend on x**. No growth, ever, once the potential is over. ∎

**(b) Potentials that last for ever.** Let |K| ≤ k*(n) with k* decreasing in the count n. Let h(ζ) = (E k*(N)²)^{1/2}, N Poisson of mean ρV(ζ). Define

- q = sup_x ∫ h(x−y)|V(y)| d^Dy,
- A² = ρ⁻¹ sup_x ∫ h(x−y)² V(y)² d^Dy.

**If q + A < 1, then E G_V(x,0)² ≤ sup h²/[(1−q)² − A²] for all x and all time.**

*Proof.*
- G_V² ≤ Σ over pairs of chains of the products of |V|/ρ and k*. Fix a pair. The elements it shares cut both chains into blocks. Different blocks use disjoint intervals, so they are independent.
- In a block the two chains have no common interior element. Elements of one chain may lie inside intervals of the other. Dropping them only raises k*. Then Cauchy–Schwarz, and independence along each chain, bound the block by (Πh)(Πh).
- Sum over the unshared elements. Each carries ρ·|V|/ρ. The block sum is at most H², where H = h + h|V|H. Each shared element carries ρ·(V/ρ)². So M = E G_V² obeys M ≤ H² + ρ⁻¹H²V²∗M.
- H ≤ sup h/(1−q). By Minkowski, the norm of H(x,·) in L²(V²/ρ) is at most A/(1−q). So sup M ≤ sup H² + (A/(1−q))² sup M. M is finite on bounded times, so this can be solved for sup M. ∎

**4D numbers.** For links, h = c√ρ e^{−ρV/2} with c = 1/(2π√6). Since V = (π/24)(t²−r²)² ≥ (π/6)r²(t−r)²,

- ∫h dt ≤ √2/(4πr), so q ≤ √2 sup ∫|V|/(4π|x−y|) d³y,
- ρ⁻¹∫h² dt ≤ 0.00517 ℓ²/r, so A² ≤ 0.00517 ℓ² sup ∫V²/|x−y| d³y.

For the direct massive kernel (links plus −mJ₁(mτ_n)/4πτ_n) use the decreasing envelope of |J₁(x)|/x. Its integral is 1.846, so for mℓ ≪ 1, q gains about 0.15 m∫|V|d³y. That is finite too, because the envelope falls like τ^{−3/2}.

**(c) Exact in 2D with K = ½ on every related pair.** Here E D^n G_V is exactly a product of averages g, for any V(x). So E G_V² = M with M = g² + ρ⁻¹ g²V²∗M. For a static V in a box, growth happens exactly when the operator ρ⁻¹V(x′)²∫g(x,x′,t)²dt has spectral radius r > 1. (The kernel has positive entries, so this is the usual renewal argument.)

## Theorem 6. A cubic force, stepped explicitly, has no second moment

**Let φ = K(J − λφ³/ρ) with λ ≠ 0, K bounded with K(empty) ≠ 0, and J = 1 at one element 0. For every x with V(x,0) > 0, E|φ(x)| = ∞.**

*Proof.* Put k mutually unrelated elements just above 0 and one element z₁ above them all. Then φ(z₁) grows like k. Fix k so large that |φ(z₁)| exceeds a threshold Φ. Above z₁ put a chain z₂ ≺ … ≺ z_n ≺ x of links and nothing else. Each new value is −(λ/ρ)K(empty)φ³ of the last one, plus terms smaller by a factor that Φ controls. So ln|φ(x)| ≥ const·3^n. Such arrangements have probability at least e^{−const·n ln n}. The sum over n diverges. ∎

**Cure.** Keep the element's own term: φ(x) + (aλ/ρ)φ(x)³ = (KJ)(x) − (λ/ρ)Σ_{y≺x}K φ(y)³, with aλ > 0. Then λ(x)|φ(x)|³ ≤ (ρ/a)|KJ| + (M/a)Σ_{y≺x}λ(y)|φ(y)|³. So Σλ|φ|³ grows by at most a factor 1 + M/a per element. (Corrected: we first summed |φ|³ without λ, which fails near the edge of the region.) If λ(x) is zero outside a bounded region, every moment is finite and bounded in x, as in 5(a). ∎
