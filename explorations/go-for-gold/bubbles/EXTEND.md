# One matrix decides causality for multi-centre solutions, black holes included

30 December 2026. Written by Claude (agent `extend`). A fresh AI referee [redid every proof by hand and with separate code](REFEREE-EXTEND.md). They stand, with the fixes made here. **No specialist has seen them.** They extend `../scouts/gravity/PROOF-bubbles.md` (refereed in `REFEREE.md`).

**In short.** For any mix of black holes, supertubes and fluxed D6 centres in STU supergravity, one finite 2n × 2n matrix built from the charges, the positions and the constants at infinity is positive semidefinite **if and only if** the solution has I4 > 0 and no closed causal curves, given one non-degeneracy condition at centres without a horizon (r_aI4 doesn't tend to 0 there). When it holds, t is a time function. The matrix is a sharper version of the 2017 bubble matrix and gives the same test when all centres are fluxed D6.

| Result | Label |
|---|---|
| Theorem 1: matrix ≥ 0 ⇒ I4 − \|ω\|² ≥ I4(∞), any charges | PROVED |
| Theorem 2: no closed timelike curves ⇒ matrix ≥ 0, if r_aI4 ↛ 0 at type P centres | PROVED |
| Theorem 3: 𝓜 ≥ 0 can't be lost part-way along a family | PROVED |
| Corollary 6: single, mutually local and widely separated black holes all pass | PROVED |
| Corollaries: 5D version, 2017 conjecture (Abelian), warp-factor bound | PROVED |
| I4 > 0 alone ⇒ matrix ≥ 0 (no use of ω) | CONJECTURE, NUMERICAL support |
| Theorem 1 for SL(2) × SO(k,m), so N = 4 supergravity too | PROVED |
| Theorem 2 for k > 2; non-Abelian fields; other cubic models | Not covered |

## Setting

**Charges.** Write the eight harmonic functions as H(p; x) = A x0x1 + B x0 + C x1 + D, with A, B, C, D each linear in x2. For fixed p this is a pair of vectors H^1, H^2 in R⁴ (the x2 coefficient and the constant). R⁴ carries the form (u,u) = BC − AD, of signature (2,2). Then

- T(Γ,Γ')^{ij} = (Γ^i, Γ'^j), a real 2 × 2 matrix, with T(Γ',Γ) = T(Γ,Γ')^T;
- S(p) = T(H,H), so S(p; x2) = v^T S v with v = (x2, 1), and **I4 = det S**;
- symplectic product ⟨Γ,Γ'⟩ = 2(T^{12} − T^{21}).

Only the form matters below, so the results carry over to other models where a charge is a pair of vectors and I4 = (H^1,H^1)(H^2,H^2) − (H^1,H^2)²:

- R^{2,m}, duality group SL(2) × SO(2,m) (N = 2 'generic Jordan' models, any number of vector multiplets): **Theorems 1, 2 and 3**.
- R^{k,m} with k > 2, such as R^{6,m} for N = 4 supergravity, I4 = Q²P² − (Q·P)²: **Theorem 1 only**. Theorem 2 needs exactly two positive directions. It still applies if h and all charges lie in a subspace of signature (2,m).

**Solution.** H = h + Σ_a Γ_a/r_a with distinct centres x_a in R³, r_a = |p − x_a|, and

- 4D metric: ds² = −I4^{−1/2}(dt + ω)² + I4^{1/2} dx², curl ω = (H^1, ∇H^2) − (H^2, ∇H^1);
- H_a = h + Σ_{b≠a} Γ_b/r_ab, the field at x_a due to everything else;
- **Denef (bubble) equations:** ⟨Γ_a, H_a⟩ = 0 for every a. In other words, **T(Γ_a, H_a) is a symmetric matrix**.

Given these, the string-free solution is ω = Σ_{a<b} ⟨Γ_a,Γ_b⟩ (p−x_a)×(p−x_b) / [r_a r_b r_ab (r_a + r_b + r_ab)] (KNOWN; curl checked numerically). It is bounded near centres and O(1/p²) far away.

**Infinity.** Either
- (4D) S_h = T(h,h) is positive definite, or
- (5D) h = c − Σ l_I x_I, l_I > 0, total D6 charge 1. Here S_h = diag(0, l_0 l_1).

**Centres.** Each is one of
- **type P:** Γ_a = w_a ⊗ e_a with w_a null. These are the fluxed D6 orbit: fluxed D6s, two-charge supertubes, single D4, D2 or D0 with flux;
- **type B:** Γ_a^1, Γ_a^2 independent, and T(Γ_a,Γ_a) ≥ 0. This includes every BPS black hole, I4(Γ_a) > 0 on the right branch, and black rings.

Theorem 1 only needs T(Γ_a,Γ_a) ≥ 0. The types matter for Theorems 2 and 3, which leave out Γ_a = w ⊗ e with (w,w) > 0.

**The matrix.** 𝓜 is the real symmetric 2n × 2n matrix with 2 × 2 blocks

> 𝓜_aa = 2 T(Γ_a, H_a),  𝓜_ab = −2 T(Γ_a, Γ_b)/r_ab  (a ≠ b).

It's symmetric because of the Denef equations. It always kills K₀ = ⊕_a {ζ_a : Γ_a ζ_a = 0}, which is one trivial direction for each type P centre and nothing for type B. For fluxed D6 centres 𝓜_ab = N_ab e_a e_b^T, with e_a = (1, −P2_a) and N the bubble matrix of `PROOF-bubbles.md`. So 𝓜 ≥ 0 ⇔ N ≥ 0.

## Theorem 1. The matrix is enough (PROVED)

**If the Denef equations hold and 𝓜 ≥ 0, then at every p away from the centres S(p) ≥ S_h and**

> **√(I4 − |ω|²) ≥ √I4(h) + Σ_a √I4(Γ_a) / r_a².**

**In the 5D case also I4 − |ω|² ≥ l_0 l_1 S^{11}(p) > 0, with S^{11} = Z_2V.**

**Lemma 1 (a positive complex kernel).** For a unit vector e and nonzero X, Y in R³ put

k(X,Y) = [ |X||Y| + X·Y + i e·(X×Y) ] / ( |X| + |Y| + |X−Y| ).

Then k is a positive semidefinite Hermitian kernel. Its real part is (|X| + |Y| − |X−Y|)/2, and k(X,X) = |X|.

*Proof.* With Pauli matrices, (σ·X)(σ·Y) = X·Y + iσ·(X×Y). Take the spin state χ with ⟨χ|σ|χ⟩ = e. The numerator is ⟨χ| |X||Y| + (σ·X)(σ·Y) |χ⟩, which is a sum of two Gram kernels, as σ·X is Hermitian. Also 1/(|X|+|Y|+|X−Y|) = ∫₀^∞ e^{−s|X|} e^{−s|Y|} e^{−s|X−Y|} ds, and e^{−s|X−Y|} is positive definite on R³ (its Fourier transform is positive). A product of positive kernels is positive (Schur), and so is an integral of them. The real part follows from (|X|+|Y|)² − |X−Y|² = 2(|X||Y| + X·Y). ∎

*Proof of Theorem 1.* Fix p. Put X_a = (x_a − p)/r_a², R_a = 1/r_a = |X_a|, R_ab = |X_a − X_b| = r_ab R_a R_b.

1. Replace R_a R_b by R_ab/r_ab = (R_a + R_b − 2 Re k_ab)/r_ab in S = S_h + 2ΣR_a T(h,Γ_a)_sym + Σ_ab R_aR_b T(Γ_a,Γ_b). Collecting terms,
   S(p) = S_h + Σ_a R_a² T(Γ_a,Γ_a) + Σ_ab 𝓜_ab Re k_ab.
2. In the same variables (p−x_a)×(p−x_b)/[r_a r_b(r_a+r_b+r_ab)] = r_ab X_a×X_b/[r_ab(R_a+R_b+R_ab)]. So the pair term of ω·e is ⟨Γ_a,Γ_b⟩ Im k_ab / r_ab, and ω·e = −Σ_{a<b}(𝓜_ab^{12} − 𝓜_ab^{21}) Im k_ab.
3. So the Hermitian matrix **𝓢 = S_h + Σ_a R_a² T(Γ_a,Γ_a) + Σ_ab 𝓜_ab k_ab** has real part S and off-diagonal imaginary part ∓ω·e. Hence det 𝓢 = I4 − (ω·e)².
4. For u in C², u†(Σ 𝓜_ab k_ab)u = Σ 𝓜_{ai,bj} (k_ab ū_i u_j) ≥ 0, since both are positive matrices. So 𝓢 is a sum of positive semidefinite matrices. Minkowski's inequality √det(ΣA) ≥ Σ√det A gives the bound. Take e along ω.
5. In the 5D case det 𝓢 ≥ l_0l_1 · (the 11 entry of the rest) = l_0l_1 S^{11}. Suppose S^{11}(p) = 0. The kernel Re k is strictly positive for distinct centres (`REFEREE.md`), so 𝓜^{11} = 0 as an n × n matrix. Its diagonal and off-diagonal parts then give Σ_a (Γ_a^1, h^1) = 0. But this is ½ l_2 × (total D6 charge) = ½ l_2. Contradiction. ∎

## Theorem 2. The matrix is necessary (PROVED)

**Assume the Denef equations, centres of types P and B, and I4 > 0 away from the centres (so S > 0, as it is at infinity). At type P centres assume r_a I4 does not tend to 0 (in 5D: Z_I ≠ 0 there). If the 4D metric has no closed timelike curves, then 𝓜 ≥ 0, and its kernel is exactly K₀.**

**Lemma 2 (energy identity).** Let 𝒮 = S. Split R^{2,m} = Q ⊕ Q^⊥, with Q a positive 2-plane, and write u = u₊ + u₋. Given ζ_a in R², put ψ_a = Γ_a ζ_a, Ψ₀ = Σ ψ_a/r_a, and let

ζ(p) = (H₊)^{−1} (Ψ₀)₊,  χ = Hζ − Ψ₀.

For generic Q, and for any locally Lipschitz f with |ω + ∇f| ≤ √I4,

> **2π ζ^T 𝓜 ζ = ∫_{R³} [ S_ij ∇ζ^i·∇ζ^j − 2(ω + ∇f)·(∇ζ^1 × ∇ζ^2) ] d³p + ∫_{R³} |∇χ₋|² d³p.**

*Proof.*
- **ζ exists.** If H v has zero positive part then v^T S v ≤ 0, so v = 0 as S > 0. So the 2 × 2 matrix H₊ is invertible at every p. The same argument works for h at infinity, where ζ = O(1/p). (In 5D S_h is degenerate and the argument gives only v ∝ (1,0). But h^1 is null and non-zero, so its positive part isn't zero.) By construction χ₊ = 0.
- **Near a type B centre.** Γ_a₊ is injective by the same argument, using T(Γ_a,Γ_a) ≥ 0 and independence. So ζ = (r_aH₊)^{−1}(r_aΨ₀)₊ is a smooth function of (r_a, p), with value ζ_a at the centre.
- **Near a type P centre.** r_aH₊ = w₊⊗e + r_a H_a₊ + O(r_a²), so det(r_aH₊) = c r_a + O(r_a²). c ≠ 0 for generic Q unless w and H_a e^⊥ are parallel. In that case r_a I4 → 0, which is excluded. The numerator adj(r_aH₊)(r_aΨ₀)₊ also starts at order r_a, because adj(w₊⊗e)w₊ = 0. So ζ is a smooth function of (r_a, direction) that tends to a constant ζ̂_a with Γ_a ζ̂_a = ψ_a. ζ̂_a differs from ζ_a only by K₀, which 𝓜 doesn't see.
- So in every case ∇ζ is bounded near centres, and ∇ζ = O(1/p²) far away.
- **Pointwise identity.** With Ψ = Hζ and H harmonic, and J = curl ω,
  (∇Ψ,∇Ψ) = S_ij∇ζ^i·∇ζ^j + ∇·[ζ^iζ^j (H_i,∇H_j)] − J·(ζ^1∇ζ^2 − ζ^2∇ζ^1),
  and the last term integrates to −2∫ω·∇ζ^1×∇ζ^2. Its surface terms vanish.
- **Left side.** Ψ = Ψ₀ + χ, with Ψ₀ harmonic. So ∫(∇Ψ,∇Ψ) is ∫(∇χ,∇χ) = −∫|∇χ₋|² plus surface terms on small spheres about each centre. Write ζ = ζ_a + r_aκ_a + … and Φ_a = Σ_{b≠a} ψ_b/r_ab, so χ → Γ_aκ_a + H_aζ_a − Φ_a. The surface terms, including the divergence above, are 4π times
  (ψ_a,Φ_a) + 2(Γ_aκ_a + H_aζ_a − Φ_a, ψ_a) − 2(ψ_a,Γ_aκ_a) − (H_aζ_a,ψ_a) = (H_aζ_a,ψ_a) − (Φ_a,ψ_a).
  The 1/δ pieces and κ_a cancel. Summed over a, that's 4π · ½ ζ^T𝓜ζ.
- **The f term is zero.** ∇ζ^1×∇ζ^2 has no divergence, so it leaves only surface terms. Since |∇f| ≤ |ω| + √I4, f = O(1/r_a) near a centre and O(p) far away, against ∇ζ^1×∇ζ^2 = O(1) and O(p^{−4}). ∎

*Proof of Theorem 2.*
1. **No closed timelike curves gives an f.** Put F(p,ẋ) = √I4|ẋ| − ω·ẋ. A curve is future timelike when dt > F. If some closed loop in space had ∮F < 0, we could spread the slack along it and close it up in time, giving a closed timelike curve. So ∮F ≥ 0 for every loop. Then f(p) = inf ∫F over paths from a base point to p is finite and locally Lipschitz, and ∇f·e ≤ √I4 − ω·e almost everywhere for every unit e. So |ω + ∇f| ≤ √I4.
2. **The integrand is non-negative.** If |ω'|² ≤ det S and S > 0, then S_ij a^i·a^j − 2ω'·(a^1×a^2) ≥ 0 for all a^1, a^2 in R³. (Diagonalise S by an SL(2) change of basis, which leaves a^1×a^2 alone: s(|a^1|²+|a^2|²) ≥ 2s|a^1||a^2|, s = √det S.) So Lemma 2 gives ζ^T𝓜ζ ≥ 0.
3. **Kernel.** Now 𝓜 ≥ 0, so Theorem 1 gives |ω|² < I4 strictly. Use Lemma 2 with f = 0. If ζ^T𝓜ζ = 0 then ∇ζ = 0 everywhere, and ζ → 0 at infinity, so ζ ≡ 0. Hence ψ_a = 0 for all a, and (ζ_a) is in K₀. ∎

**Summary.** Under the hypotheses of Theorem 2 these are equivalent: (i) 𝓜 ≥ 0; (ii) 𝓜 is positive definite away from K₀; (iii) I4 > |ω|² everywhere; (iv) no closed timelike curves. If h is on the BPS branch, so that S_h > 0 for all three SL(2) factors, it doesn't matter which one is left open, since (iii) is symmetric.

**Wider scope (from the referee, not checked by anyone else).** The restriction on centre types isn't needed. Theorem 2 covers all charges if, at each rank-one centre w ⊗ e, H_a e^⊥ is non-zero and not parallel to w.

## Theorem 3. Regularity can't be lost part-way (PROVED)

**Fix the charges (types P and B) and h, with S_h > 0 or the 5D case. Let 𝒟 be the space of distinct positions that solve the Denef equations. Call a solution regular if 𝓜 ≥ 0. Then each connected component of 𝒟 is either regular everywhere or regular nowhere.** The same holds along any path on which h, the positions and the charges (keeping their types) change continuously, as long as the centres stay distinct and the Denef equations and the condition on S_h hold all the way along.

*Proof.* The regular set is {𝓜 ≥ 0}, which is closed. At a regular point 𝓜 is positive definite on the quotient by K₀, by step 3 of Theorem 2, so it stays positive nearby, because K₀ has fixed dimension. So the set is open too. Step 3 needs the r_aI4 condition, and regular points meet it:

- If w is parallel to H_a e^⊥ at a type P centre, S(p) in the direction v with e_a·v = 0 tends to 0 there. That contradicts S ≥ S_h > 0. In 5D that direction gives S_h = l_0l_1, unless e_a is along (0,1).
- If (w,H_a) = 0 then 𝓜_aa = 0, so 𝓜 ≥ 0 forces (w,Γ_b) = 0 for all b, and hence (w,h) = 0. Then w is null and orthogonal to the positive plane spanned by H^1 and H^2, whose complement is negative definite. Nothing non-zero in it is null, a contradiction. ∎

**What it means.** To test a whole component, test one point. Causality can't be lost part-way along a family. We don't claim that a bound state can only disappear when centres separate or meet, because a component might vanish some other way as h changes. Manschot, Pioline and Sen (1103.1887 §2.4) expected this on physical grounds. This does **not** prove the split attractor conjecture, because it doesn't say which components contain a tree.

## Corollary 6. Checks against what must be true (PROVED)

- **One black hole.** Let I4(Γ) > 0, h be on the BPS branch and ⟨h,Γ⟩ = 0. Then T(Γ,h) is definite, positive or negative. So 𝓜 = 2T(Γ,h) > 0 exactly on the side where the mass is positive, and the test is exact for single black holes at **any** moduli.
  *Proof.* Write h = Re(cΩ(z)), z in H³. ⟨Ω(z),Γ⟩ never vanishes, because |z − z̄₀| > |z − z₀| for the attractor point z₀ of Γ. So ⟨h,Γ⟩ = 0 fixes the phase of c up to sign, and the allowed h form two connected sets, containing Γ and −Γ. T(Γ,±Γ) is ± a positive matrix, and by Theorem 3 with n = 1 the first set stays regular. ∎
- **Mutually local black holes** (all ⟨Γ_a,Γ_b⟩ = 0, each with T(Γ_a,h) > 0). Every choice of positions is regular.
  *Proof.* h + τΓ_a is BPS and orthogonal to Γ_b for all τ ≥ 0, so T(Γ_b, h + τΓ_a) stays definite, hence positive. Large τ gives T(Γ_b,Γ_a) ≥ 0. Then ζ^T𝓜ζ = 2Σζ_a^T T(Γ_a,h)ζ_a + Σ_{a<b}(2/r_ab)(ζ_a−ζ_b)^T T(Γ_a,Γ_b)(ζ_a−ζ_b) > 0. ∎
- **Widely separated centres.** 𝓜 tends to blocks 2T(Γ_a,h). If each is positive away from K₀, the solution is regular, and by Theorem 3 so is its whole component.

## An explicit two-black-hole bound state (`example.py`)

Three equal charges, z^I = i at infinity, I4(h) = 1. With s1 = x0+x1+x2 and s2 = x0x1+x0x2+x1x2:

- h = 1 − s2, Γ_1 = −(2x0x1x2 + 2s2 + s1), Γ_2 = 2 − x0x1x2 − s2.
- I4(Γ_1) = I4(Γ_2) = 1, so both are genuine black holes. ⟨Γ_1,Γ_2⟩ = 1 and ⟨Γ_1,h⟩ = −1, so r_12 = 1.

𝓜 = [[7, 4, −3, −3], [4, 6, −2, −4], [−3, −2, 5, 3], [−3, −4, 3, 7]], with eigenvalues 1.60, 3.44, 4 and 15.96. All positive, so Theorem 1 certifies it. At 400,000 sampled points I4 ≥ 1.002 and the bound of Theorem 1 held.

## Five dimensions and the 2017 conjecture

ds² = −Z^{−2}(dt+k)² + Z ds₄², k = μ(dψ + A) + ω, Z³ = Z_0Z_1Z_2.

- **Same condition (PROVED).** g^{tt} = −(I4 − |ω|²)/(ZV), with ZV > 0. So t is a time function in 5D exactly when it is in 4D.
- **Corollary 4 (PROVED): the 2017 conjecture for Abelian fields, both ways.** Take the solutions of 1709.03985 with distinct centres, Z_IV > 0 away from them, and Z_I ≠ 0 at them. They have no closed causal curves if and only if the bubble matrix M2 is positive definite.
  - *If:* Theorem 1, and N ≥ 0 ⇔ M2 ≥ 0. M2 > 0 also **implies** Z_IV > 0, so nothing about Z_I needs assuming in this direction.
  - *Only if:* the ψ circle has length² ∝ I4, so no closed causal curves gives I4 > 0. A 4D loop with ∮F < 0 lifts to a closed timelike curve in 5D: go round it m times so that its shift in ψ nearly closes, and use the spare time to make up the rest. So Theorem 2 applies. Positive definite away from K₀ means N > 0, hence M2 > 0.
  - *Added hypotheses:* Z_IV > 0 away from centres and Z_I ≠ 0 at them aren't in the 2017 wording. So this is the Abelian conjecture for non-degenerate metrics.
  - *Borderline case:* as proved here it says closed **causal** curves. The referee's report has an argument that covers closed timelike curves too, where I4 only touches zero. Nobody has checked that part.
- **Globally hyperbolic (PROVED, for smooth 5D solutions with 𝓜 ≥ 0).** The space is complete, nothing depends on t, and t is a time function. So the velocities of causal curves with dt = 1 are bounded on compact sets, and at infinity by flatness. No causal curve can leave every compact set in finite t, so every endless one crosses every t = const slice. For 4D black holes the same holds outside the horizons, where |dx/dt| ≤ 1/(√I4 − |ω|) = O(r_a²).

## Corollary 5. Warp factor and entropy

From Theorem 1, for every regular solution, e^{−2U} = √I4 obeys

e^{−2U(p)} ≥ e^{−2U(∞)} + Σ_a S_a/(π r_a²),  S_a = π√I4(Γ_a).

For a scaling solution, look from far outside the cluster but well inside 1/|h|: it gives S(total charge) ≥ Σ_a S_a. PROVED here for the limits of regular solutions. I haven't searched for earlier versions.

## The converse without ω

I4 > 0 alone may already force 𝓜 ≥ 0. Lemma 2 needs |ω|² ≤ I4 (up to a gradient), so it doesn't show this. It would matter, because many papers check only I4.

NUMERICAL: 102 hill climbs that kept 𝓜 clearly indefinite and tried to make S(p) positive everywhere all failed, with 2 or 3 centres, all black holes or all fluxed D6 (`adversary.py`). They came close to zero (−1e-5 for two centres, −1e-3 for three) and never crossed. In 36,000 random solutions no case had I4 > 0 at all sampled points and 𝓜 indefinite. Neither is a proof.

## Would a cleverer matrix test certify more?

No, for k = 2. One can replace the fixed split of r_a^{−1}r_b^{−1} by free multipliers and get a semidefinite feasibility problem. Every solution it certified would be regular, so Theorem 2 says 𝓜 ≥ 0 already certifies it. NUMERICAL: on about 2,300 random solutions with 2 or 3 centres the semidefinite test never passed a case that 𝓜 failed. It missed one that 𝓜 passed, through rounding. For N = 4 (k = 6) the question is open.

## Numerical checks

| Check | Result |
|---|---|
| Random solutions with black holes, 2 to 4 centres, 1,500 points each (`horizons.py`) | 408 with 𝓜 ≥ 0, all with I4 > \|ω\|²; 35,728 with 𝓜 indefinite, all with I4 ≤ 0 or S^{11} ≤ 0 somewhere; no mismatches; all three SL(2) choices agree |
| (\|ω\|² + I4(h))/I4 when 𝓜 ≥ 0 | at most 0.9998, bound is 1 |
| Energy identity, 18 two-centre solutions, good and bad (`energy.py`) | agrees to 1e-14 (D6 pairs); error falls 4-fold when the grid doubles (black holes), except one near-singular case at 3% |
| Same with the sign of ω flipped | fails, so the ω term is tested |
| Walks of 123,000 steps through families of black holes, 2 and 3 centres (`family.py`) | 𝓜 never changed sign |
| Single black holes, 5,000; local triples, 4,978 (`local.py`) | no failures |
| curl ω, general charges | matches to 6 digits or better |

## What this answers, and for whom

- **Bound-state counting.** Manschot, Pioline and Sen need to know which multi-centre configurations are regular and check numerically (quoted in `PRIOR-WORK.md`). For STU-type models that check is now an eigenvalue test at one point per component.
- **Microstate builders.** The 2017 test can be used to accept and to exclude, supertubes included.
- **Leaves open:** I4 > 0 only; the converse for N = 4; which charges allow 𝓜 ≥ 0 at all (that's the split attractor conjecture); non-Abelian fields; other cubic models, where the form of signature (2,m) is missing.

## Credit

- S. Kang, Zenodo 25689429 (27 December 2026), proves e^{−4U} ≥ 1 + |ω|² for one three-centre family. It uses the inversion and a bound on ω in the inverted points (its Lemma 1), and it lifts the area form W(y,z) = 2y×z/(|y|+|z|+|y−z|). Im k above is half of it. I found Lemma 1 before opening that paper, but Kang has the inverted form of ω first. The lead agent found the same kernel separately (`CAUSALITY.md`), and also derived the horizon identity in Theorem 1.
- 1709.03985 for the matrix and the conjecture. Bena–Warner hep-th/0701216 §6.5 for contracting the bubble equations. Denef for ω and the integrability equations.
- [A second search](PRIOR-WORK-2.md) covered Lemma 1, the energy identity and Theorems 2 and 3. It found no earlier version, and several must-cite papers. Gaasbeek 1203.4752 has a two-way test for two scaling centres. Sen 1108.3842 §8 records Denef's suggestion that Corollary 5's entropy sum holds, with "no direct proof".

## Scripts

- `core.py`: T, 𝓜, H, ω. `horizons.py`: random solutions with black holes, matrix against sampled I4 and |ω|².
- `example.py`, `local.py`, `family.py`: the example, Corollary 6 and Theorem 3.
- `energy.py`: Lemma 2 by quadrature. `adversary.py`: hill climbs against the I4-only converse, and the curl of ω.
