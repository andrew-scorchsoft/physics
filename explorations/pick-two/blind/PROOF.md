# Blind check: how nearly can a set of directions look the same after a boost?

Written without seeing anyone else's answer. Labels: PROVED means a written proof is below. NUMERICAL means computed only. No fresh referee and no specialist has checked these proofs, and we did not search for earlier versions of Q1, Q2 or Q4, so nothing here is claimed to be new.

**Conventions.** Space has d dimensions (d = 1, 2, 3). X is the set of nonzero future-pointing causal vectors. A frame is fixed. E(p) is the energy of p in that frame and v(p) in [0,1] is its speed. b is the pure boost of rapidity h > 0 in a direction u chosen uniformly on the sphere S^(d-1) (for d = 1, ±1 with chance 1/2 each). TV(m,n) = sup over events A of |m(A) − n(A)|. D̄(ν) is the average of TV(ν, bν) over u. Write t = tanh(h/2).

The one formula used throughout: E(bp)/E(p) = y = cosh h + v sinh h cosθ, where θ is the angle between u and p. For any fixed p, cosθ has the law of one coordinate of a uniform point on the sphere. The same holds for b⁻¹, since −u is also uniform.

---

## Q1. Total variation

**Theorem 1 (PROVED).** For every probability measure ν on X, with no smoothness assumed,

D̄(ν) ≥ ∫ P(|cosθ| < t/v(p)) dν(p) ≥ P(|cosθ| < t).

| spacetime | infimum of D̄ | attained? |
|---|---|---|
| 1+1 | 0 | no |
| 2+1 | (2/π) arcsin(tanh(h/2)) | yes |
| 3+1 | **tanh(h/2)** = 1 − 2/(1+e^h) | yes |

*Lower bound.* For each b take the event S_b = {p : E(b⁻¹p) < E(p)}. Then 1 − TV(ν,bν) ≤ ν(S_b) + bν(S_b^c). Now ν(S_b) = ∫ 1[E(b⁻¹p) < E(p)] dν. Also bν(S_b^c) = ν{q : E(q) ≥ E(bq)}, putting p = bq. Average over u. Each term is at most ∫ P(E(bq) ≤ E(q)) dν(q). Since cosh h − 1 = t sinh h, E(bq) ≤ E(q) means cosθ ≤ −t/v. For d ≥ 2 the law of cosθ has no atoms, so 1 − D̄ ≤ 2∫P(cosθ ≤ −t/v)dν = 1 − ∫P(|cosθ| < t/v)dν. For d = 1 the bound is just 0 at v = 1. For d = 3, cosθ is uniform on [−1,1], which gives ∫ min(1, t/v) dν ≥ t. For d = 2, P(|cosθ| < t) = (2/π) arcsin t. ∎

*Attained for d ≥ 2.* On the null cone the boost-invariant measure is λ = E^(d−2) dE dΩ. Take ν = f(E)λ with f any non-increasing function and ∫ f E^(d−2) dE dΩ = 1. (One example is f = constant for E ≤ E₀ and 0 above. Another is f ∝ exp(−E/T).) The density of bν is f(E(b⁻¹p)). It is at least f(E(p)) on S_b and at most f(E(p)) on S_b^c. So the overlap ∫min equals ν(S_b) + bν(S_b^c) exactly, and every inequality above is an equality. ∎

*Timelike vectors only.* For d ≥ 2, the infimum is the same but is not attained, because v < 1 makes the first bound strictly larger. It is approached by boosting any fixed optimiser towards the null cone, for example by uniform measure on a hyperbolic ball of radius R → ∞. (The numerics show this. Proof: put mass on p = (√(k²+m²), k), let m → 0 with the optimal null density in k. The density relative to d^dk/E converges almost everywhere and in L¹ for each b, so TV converges.) If every speed is below tanh(h/2) then D̄ = 1. In 3+1, D̄(ν) ≥ ∫ min(1, t/v) dν.

*1+1.* Uniform measure on a rapidity interval of length 2R has D̄ = h/(2R) → 0. Zero is not attained. D̄(ν) = 0 would make ν invariant under a boost b, but bⁿp leaves every compact subset of X for every p in X, and this contradicts Poincaré recurrence. ∎

**Who attains it (3+1; PROVED).** Exactly the ν = f(E)λ on the null cone with f non-increasing (almost everywhere).
1. Strictness for v < 1 forces ν onto the cone.
2. Equality forces ν ≤ bν on S_b for almost every b. Averaging gives P(p ∈ S_b)·ν ≤ μ∗ν, where μ is the law of b and P(p ∈ S_b) is a positive constant. Repeating gives ν ≤ C³ μ∗μ∗μ∗ν. The law of a product of three independent such boosts, applied to a fixed p, has a density (each step moves p on a 2-surface, and the surfaces at successive steps are transverse almost everywhere). So ν = fλ.
3. Equality now says f(p) ≤ f(q) for almost every pair with q = b⁻¹p and E(q) < E(p).
4. A step with y just below 1 turns the direction by an angle near a fixed α > 0, with any azimuth. Two such steps reach every direction within 2α, so finitely many reach every direction, at an energy cost as small as we like. So any p₀ can be joined to any q₀ of lower energy by allowed steps. At chains where the steps are transverse the end-point map is a submersion, so sets of positive measure near p₀ and q₀ are joined by a positive measure of chains.
5. Hence f(p₀) > f(q₀) at density points is impossible. So f is non-increasing in E and does not depend on direction.

In 2+1 we claim only that such ν are optimal. When α/2π is rational, step 4 can fail, so we do not claim they are the only ones.

**In words.** The best strategy for telling the two frames apart is "which one saw the lower energy?", and no ν can hide from it.

## Q2. Affinity

Let A(ν) be the average over u of ∫√(dν · d(bν)). The averaged squared Hellinger distance is 1 − A (with the usual factor 1/2).

**Theorem 2 (PROVED).** A(ν) < φ(h) for every ν and every h > 0, and φ(h) is the supremum. Here φ(h) = E[(cosh h + sinh h cosθ)^(−(d−1)/2)]:

| spacetime | supremum | attained? |
|---|---|---|
| 1+1 | 1 | no |
| 2+1 | P_{−1/2}(cosh h) = 2K(tanh(h/2)) / (π cosh(h/2)), K with modulus k = tanh(h/2) | no |
| 3+1 | **h / sinh h** | no |

*Upper bound.* Put s = −(d−1)/2 and w = (E(b⁻¹p)/E(p))^s. Then √(dν·dbν) ≤ ½(w dν + w⁻¹ dbν). Average over u and substitute p = bq in the second term. Both terms become ∫E[y^s]dν, so A(ν) ≤ ∫ E[(cosh h + v sinh h cosθ)^s] dν. The function y^s is convex and cosθ has mean 0, so this expectation is non-decreasing in v, and strictly increasing for d ≥ 2. Its value at v = 1 is φ(h). For d = 3 it is ∫dy/y over [e^−h, e^h] divided by 2 sinh h, which is h/sinh h.

*Not attained.* For d ≥ 2, equality forces v = 1 almost everywhere, and in every d it forces w dν = w⁻¹ d(bν) for almost every b. That says E^(−2s)ν is invariant under almost every such b. The set of b that preserve it is closed, so it contains all boosts of rapidity h, and these generate SO₀(d,1). For d ≥ 2 the only invariant Radon measures on the cone are multiples of λ. So ν = c E^(−(d−1)) E^(d−2) dE dΩ = c dE/E dΩ, which has infinite mass. For d = 1, ν itself would be invariant, which Q1 rules out.

*Approached.* For d ≥ 2 take ν ∝ (dE/E) dΩ on 1 ≤ E ≤ e^L. Directly, A = E[y^s (1 − |ln y|/L)₊] ≥ φ(h)(1 − h/L). For d = 1, a rapidity interval of length 2R gives 1 − h/(2R). ∎

φ is the Harish-Chandra spherical function at the bottom of the tempered spectrum, so this is what representation theory would suggest. The proof above does not need that.

**Numerics (q1_q2_check.py).** Two million samples per case in all three dimensions, at h = 0.3, 1 and 2, for 10 families in 2+1 and 3+1 and 5 in 1+1. No case broke either bound beyond sampling error (about 0.0005). The claimed minimisers gave tanh(h/2) to that accuracy: 0.4624 and 0.4621 against 0.4621 at h = 1. A density that rises and then falls gave 0.491, and a direction-dependent one gave 0.499. The φ formulas agree with quadrature to 1e-8.

---

## Q3. Networks with a symmetry group

**Setting.** Γ is a connected, infinite, locally finite graph. H acts on it by automorphisms. ρ: H → G = SO₀(3,1) is a homomorphism. Each edge e carries x(e) in X, with x(ge) = ρ(g)x(e). B_r(o) is the set of vertices within r steps of o. F(v) is the uniform probability measure on the vectors of the edges at v, so F(gv) = ρ(g)F(v).

**Theorem 3 (PROVED, no transitivity needed).** Suppose liminf (1/r) log|B_r(o)| = 0. Then ρ(H) either fixes a timelike direction (so it is conjugate into SO(3)), or preserves a set of one or two null directions. In particular it is not dense and not Zariski dense.

*Proof.*
1. For each K and ε there are arbitrarily large r with |B_{r+K}|/|B_r| ≤ 1+ε. Otherwise |B_r| would grow exponentially. So there are r_j with |B_{r_j−k}|/|B_{r_j}| → 1 for every fixed k.
2. Let ν_r be the average of F(v) over v in B_r(o). If d(o,go) = k then ρ(g)ν_r is the average over B_r(go), which has the same size and contains B_{r−k}(o). So TV(ν_r, ρ(g)ν_r) ≤ 1 − |B_{r−k}|/|B_r| → 0 along r_j, for every g in H.
3. Send each vector to its direction. Directions form the closed ball B̄ = H³ ∪ S², which is compact and on which G acts continuously. A weak limit μ of the images of ν_{r_j} is a probability measure on B̄ preserved by ρ(H).
4. If ρ(H) has compact closure, it fixes a point of H³ (Cartan's fixed point theorem; here just the centre of the smallest ball around an orbit).
5. Otherwise take g_n → ∞ in ρ(H). By the KAK decomposition, after passing to a subsequence there are null directions a⁺ and a⁻ with g_n x → a⁺ for every x in B̄ other than a⁻. For continuous f, ∫f dμ = ∫f(g_n x)dμ. By dominated convergence the limit is μ(B̄∖{a⁻})f(a⁺) plus a term that depends only on g_n a⁻. So μ is supported on at most two points. By compactness any limit of g_n a⁻ lies in B̄, and because g_n a⁻ is null the points are null. ρ(H) preserves the support of μ.
6. The stabiliser of a point of H³, or of one or two null directions, is a proper Zariski-closed subgroup of SO(3,1). So ρ(H) is not Zariski dense, and so not dense. ∎

**Direct link to Q1 (PROVED).** Dense images can be ruled out by Theorem 1 alone, with a rate. Suppose ρ(H) is dense. Fix h and ε. Choose g_1, …, g_m in H with ρ(g_i) close to boosts of rapidity h in directions spread evenly enough over the sphere, and let k be the largest d(o, g_i o). The events in the proof of Theorem 1 are spherical caps, so the averages over i approximate the averages over u uniformly in p. The average of TV(ν_r, ρ(g_i)ν_r) is therefore at least tanh(h/2) − ε. So for every r

|B_{r−k}| / |B_r| ≤ 2/(1+e^h) + ε.

Growth is exponential, at a rate of at least (1/k) ln((1+e^h)/2), up to ε.

**Theorem 4 (PROVED, using cited theorems; finitely many vertex orbits).** Assume also that H has finitely many orbits on vertices. Let W be the span of all the edge vectors and ρ_W(H) the action on W. Then ρ_W(H) is finitely generated and virtually abelian. If W is all of R⁴, then ρ(H) has a finite-index subgroup conjugate into either
- boosts along one axis together with rotations about that axis (≅ R × SO(2)), or
- the null rotations fixing one null vector (≅ R²).

*Proof.*
1. W is spanned by finitely many edges, all inside some ball. A finite-index subgroup of the stabiliser H_o fixes that ball edge by edge. So ρ_W(H_o) is finite.
2. Take R with H·B_R(o) = V. By the usual connectedness argument, H is generated by S = {g : d(o,go) ≤ 2R+1}. S meets finitely many cosets gH_o, so ρ_W(S) is finite and ρ_W(H) is finitely generated.
3. A product of n elements of S moves o by at most (2R+1)n. So the word ball of radius n in ρ_W(H) has at most |B_{(2R+1)n}|·|ρ_W(H_o)| elements, and ρ_W(H) has subexponential growth (along a subsequence, which is enough because word growth always has a limit rate).
4. *Tits alternative* (Tits 1972): a finitely generated linear group is virtually solvable or contains a non-abelian free group. The second has exponential growth, so ρ_W(H) is virtually solvable.
5. *Milnor*: a finitely generated soluble group of subexponential growth is polycyclic. *Wolf*: a polycyclic group of subexponential growth is virtually nilpotent. So ρ_W(H) is virtually nilpotent.
6. If W contains a timelike vector, a finite-index subgroup lies in SO₀(W), which sits inside SO₀(3,1) ≅ PSL(2,C). If ρ_W(H) is infinite, step 5 gives a finite-index nilpotent subgroup Δ of it, and Δ has a central element z ≠ 1. Then Δ lies in the centraliser of z. That is ≅ C (null rotations) if z is parabolic, C* if z is semisimple and not of order 2, and C*⋊Z/2 if z has order 2. Each is abelian after passing to index at most 2. C* is the group of boosts along and rotations about one axis.
7. Causal vectors spanning a W with no timelike vector all lie on one null line. Then ρ_W(H) acts on W by positive scalars and is abelian. ∎

**What is allowed, and what is sharp.**
- *Continuous-looking boosts along one axis are possible with quadratic growth (PROVED).* Take Γ the standard graph of Z² and ρ onto a dense subgroup of R × SO(2). This exists because two generic elements together with (0,1) generate a dense subgroup of R². Give the edge (g, g+s_i) the vector ρ(g)v_i with v_i generic. These vectors span R⁴.
- *If W ≠ R⁴ the image can look bigger, but only where no edge can see it.* If every edge vector lies along one time axis, extra elements of H that act trivially on Γ can map densely to SO(3).
- In 2+1 the same holds with SO₀(2,1): a rotation group, boosts along one axis, or null rotations. In 1+1, SO₀(1,1) ≅ R is abelian and dense images do occur, for example on Z².

**Exponential growth (PROVED).** Growth alone then forbids nothing. Let Λ be any infinite finitely generated subgroup of SO₀(3,1), let Γ be its Cayley graph, H = Λ, and give the edge (g,gs) the vector gv_s. The image is Λ. Λ can be dense: take a finitely generated dense subgroup of SO(3) plus one boost. Its closure contains K a_h K a_h K, which has interior, so it is everything.

But exponential growth is not sufficient. What matters is whether the graph is amenable (has finite sets with relatively small boundary). *Theorem (Soardi–Woess 1990 for transitive graphs, Salvatori 1992 for finitely many orbits):* if Γ is a graph and G' a closed subgroup of Aut(Γ) with finitely many orbits, Γ is amenable if and only if G' is amenable and unimodular. *Lemma 3.3 of Benjamini–Lyons–Peres–Schramm:* a closed G' is amenable if and only if the vertices carry a G'-invariant mean. So on an amenable graph with finitely many orbits, apply the mean to v ↦ ∫f dF(v) for f continuous on B̄. This gives a ρ(H)-invariant μ, and steps 4–6 of Theorem 3 apply. An amenable graph of exponential growth (such as a Cayley graph of the lamplighter group) is therefore still excluded. **With finitely many orbits, a dense or Zariski-dense image needs a non-amenable graph.**

**Weakening transitivity.**
- *Finitely many orbits:* everything above holds.
- *No condition on orbits:* Theorem 3 still holds, since it uses only growth. Theorem 4 needs finitely many orbits.
- *No symmetry group at all (PROVED).* **Theorem 5.** Let Γ be any connected locally finite graph with vectors in X on its edges and lim (1/r)log|B_r| = 0. Fix one free ultrafilter on the natural numbers. Then Γ determines a probability measure μ_Γ on B̄ that does not depend on the root and satisfies μ_{gΓ} = gμ_Γ for all g in SO₀(3,1). So Γ carries, covariantly and with no dependence on the root, either a timelike direction, or a pair of null directions, or a single null direction.

  *Proof.* Let ν_r(o) be as before and ν̄_R(o) the average of ν_r(o) over 1 ≤ r ≤ R. For neighbours o and o', TV(ν_r(o), ν_r(o')) ≤ 1 − |B_{r−1}(o)|/|B_{r+1}(o)| ≤ log(|B_{r+1}(o)|/|B_{r−1}(o)|). The sum over r telescopes to at most 2 log|B_{R+1}(o)|, so TV(ν̄_R(o), ν̄_R(o')) → 0. Take the ultrafilter limit on B̄. Covariance is clear. For the last sentence there are three cases.
  (a) μ gives positive mass to H³. Call that part m. Let R(x) be the least radius of a ball about x holding at least 3/4 of m. Any two such balls meet, so the set where R(x) ≤ inf R + 1 is bounded. Take its circumcentre.
  (b) μ lives on S² and every atom is below 1/2. Then x ↦ ∫β_ξ(x)dμ(ξ), with β the Busemann functions, is convex with slope 1 − 2μ({η}) > 0 at infinity along each ray to η. So it has a compact set of minima. Take its circumcentre.
  (c) Otherwise there is one atom of at least 1/2, or there are exactly two of 1/2 each. ∎
- *Random graphs.* Theorem 5 applies to almost every sample of any random graph, stationary or not, whose growth is subexponential. The ultrafilter limit need not be Borel measurable. A measurable version would need a weak-* limit in place of the ultrafilter, and we have not written that out. Separately, for *any* growth, the law of a random rooted network cannot itself be Lorentz invariant (PROVED): the mean of F(o) would be an invariant probability measure on X, which Theorem 1 rules out. For a stationary random network the mean distribution of edge vectors obeys D̄ ≥ tanh(h/2) whatever the growth.

**Scope.** Theorem 5 says a slowly growing network picks out a direction. It does not say how strongly, or that the direction could be measured. Any one finite-valence network with a chosen root trivially has a preferred frame there. The content is that the direction does not depend on the root.

**Sources opened (26 December 2026).**
- Tits alternative: statement read in Breuillard and Gelander, *A topological Tits alternative*, arXiv:math/0403043, introduction and Theorem 1.1. Tits, J. Algebra 20 (1972) 250–270 was not opened, because the download failed.
- Milnor and Wolf: statements and proofs in Bartholdi, *Amenability of groups and G-sets*, arXiv:1705.04091, Corollary 4.5 (Milnor) and Theorem 4.8 (Wolf). The combined statement for linear groups is also in Grigorchuk, *Milnor's Problem on the Growth of Groups and its Consequences*, arXiv:1111.0512.
- Soardi–Woess–Salvatori: Benjamini, Lyons, Peres and Schramm, *Group-invariant percolation on graphs*, Theorem 3.4 and Lemma 3.3 (https://rdlyons.pages.iu.edu/pdf/invar.pdf). Also stated as Theorem 1.2 in Terlov and Timár, arXiv:2502.02560, which cites Soardi and Woess, Math. Z. 205 (1990) 471–486, Corollary 1. The original was not opened.
- Standard facts used without opening a source: KAK, SO₀(3,1) ≅ PSL(2,C), and existence of circumcentres in H³.

---

## Q4. How much total mass is needed

Λ is a measure on H³, the timelike directions. Null directions lie in no ball, so they do not help. We need Λ(B_d(x)) ≥ c whenever dist(x,o) ≤ h. Let V(r) = π(sinh 2r − 2r) be the volume of a ball. If h ≤ d the answer is exactly N = c, using one point mass at o. Now let h > d.

**Theorem 6 (PROVED).**

N ≥ c · max{ V(h)/V(d), f(h) }, where f(h) = 2 / (1 − √(1 − sinh²d/sinh²h)).

Also f(h) ≥ 2 sinh²h/sinh²d, and f(h) ≈ 4 sinh²h/sinh²d ≈ e^{2h}/sinh²d for large h.

*Proof.* Let m be any measure on B_h(o) with m(B_d(y)) ≤ 1 for all y. Integrating the condition against m and swapping the order gives c·m(B_h) ≤ ∫m(B_d(y))dΛ(y) ≤ N.
- With m = volume/V(d) this is the first bound.
- For the second, let m be uniform on the sphere S_h. The part of S_h within d of y is a cap of angular radius θ. For x on S_h with dist(x,y) ≤ d, the hyperbolic sine rule in the triangle o, x, y gives sinθ = sin(angle at y)·sinh dist(x,y)/sinh h ≤ sinh d/sinh h, and θ < π/2 because h > d. So the cap is at most a fraction (1 − √(1 − sinh²d/sinh²h))/2 of the sphere. ∎

*(Why θ < π/2: with y at distance s, cosθ = (cosh h cosh s − cosh d)/(sinh h sinh s) > 0.)*

**Near sharpness (PROVED at both ends).**
- *Large d.* N/c ≤ f(h)/(1 − e^{−2ℓ}) + 1 suffices, with ℓ = 2 artanh(tanh²d) ≈ 2d − ln 2. Put mass cf(h) uniformly on the shell of radius s, where cosh s = cosh h/cosh d. This is where the largest cap occurs, so centres at distance h get exactly c. As the distance r of the centre falls, cosθ(r) = (cosh r cosh s − cosh d)/(sinh r sinh s) first falls and then rises. So every r from h down to h − ℓ' gets at least c, where tanh(ℓ'/2) = tanh²d/tanh h ≥ tanh²d. Repeat from h − ℓ', with f(H−ℓ) ≤ e^{−2ℓ}f(H), and finish with one point mass at o once the remaining radius is at most d. The factor tends to 1 as d grows, and the extra +1 is negligible once sinh h ≫ sinh d.
- *Small d.* Spreading volume evenly over B_{h+d} gives N/c ≤ V(h+d)/V(d). This is V(h+d)/V(h) ≤ e^{2d}(1+o(1)) times the lower bound at large h, and it tends to 1 as d → 0 for fixed h.

**In between (NUMERICAL, q4_lp.py).** Averaging Λ over rotations keeps all the conditions, so the exact minimum is a one-dimensional linear programme over shells. Solving it and its dual gives the exact minimum, usually to better than 1%.

In a scan of 190 pairs (d from 0.05 to 1.25, h from 1.05d to 6d, h < 5) the exact minimum was never more than 1.5 times the bound in Theorem 6. The worst case was near d = 0.35, h = 2.1.

The dual weights from the programme are themselves a better lower bound at any given h and d.

| d | h | volume | sphere | exact minimum |
|---|---|---|---|---|
| 0.1 | 4 | 1.11e6 | 2.97e5 | 1.24e6 to 1.25e6 |
| 0.5 | 4 | 8462 | 10970 | 1.44e4 |
| 1 | 4 | 911 | 2156 | 2262 |
| 2 | 6 | 3494 | 12370 | 12390 |

**In words.** To look uniform to accuracy d out to rapidity h, the number of directions must grow like e^{2h}. That is the exponential growth of hyperbolic volume, the same thing that drives Q3.
