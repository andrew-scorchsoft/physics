# D440: real-contour regulator removal at every fixed rank

**Verdict.** Conditional on the corrected H1 matrix action, quantitative B1 chart estimates, real Hermitian contour and normalized auxiliary Gaussian of [G49](../../g49-all-k/PROOF.md), and the source/cohomological identification specified in [D435](../d435/ACTUAL-REGULATOR.md), the actual SWY C.15 deformation extends to a jointly entire integral at fixed positive C and fixed rank k. It tends to the undeformed integral as the three equivariant weights tend to zero, uniformly on compact sets of complex bilinear FI parameters and Fourier sources. After exact homogeneous scaling the sufficient combined limit is C^(1/4)δ → 0 with compact scaled FI and source variables. The result distinguishes the **specified** real cycle from C.24 JK residues at every charge k≥2 on real c>0 rays; it does not determine the unrestricted physical string integration cycle.

The even estimate uses a sharp classical matrix inequality, independently rediscovered here but already published in equivalent form. The actual odd-mass deletion and uniform real-contour application are the useful extension of D435. No claim of priority, no specialist validation and no breakthrough claim.

## 1. The exact matrix bound (known; an elementary proof)

For Hermitian k×k A and arbitrary complex k×k B,D, put α=||[A,B]||_F, β=||[A,D]||_F, γ=||[B,D]||_F, where the Frobenius norm is unnormalised. Then

    |Tr A[B,D]| ≤ K_k (αβγ)^(1/2),   K_k = [k(k²−1)/12]^(1/4).

For three Hermitian matrices this sharp constant is not a discovery. The spectral-cut proof below applies without Hermiticity of B,D. The broader complex version was not found in the limited search, but no priority claim is made. Monnier, [D-branes in Lie groups of rank >1](https://doi.org/10.1088/1126-6708/2005/08/062), JHEP 08 (2005) 062, §3 Eq. (3.2), or [arXiv 0507159](https://arxiv.org/abs/hep-th/0507159), Eq. (4), [open text](https://archive-ouverte.unige.ch/unige:12150), attributes the equivalent sum-of-squares inequality to Alekseev & Petrov, *A Principle of Variations in Representation Theory*, Progress in Mathematics 213 (2003), pp. 1–7, [DOI](https://doi.org/10.1007/978-1-4612-0029-1_1). The original chapter was not accessible in full; attribution and equation were checked in Monnier. Its right-hand side is 324|Tr A[B,D]|⁴/(k³−k) bounded by (α²+β²+γ²)³. Independent positive rescaling of the three matrices makes α=β=γ=1; returning to the old variables gives the product form. Irreducible SU(2) saturation is also known. Austing & Wheater, [Adding a Myers Term to the IIB Matrix Model](https://arxiv.org/abs/hep-th/0310170v2), §2, especially (2.2), (2.7–9) and (2.15), obtained cubic control and continuity at vanishing deformation for the pure matrix model. The latter is not the mixed fundamental/adjoint odd regulator studied here. Our proof below is an alternate direct spectral-cut argument. Its novelty as a proof is not asserted.

Diagonalise A with sorted eigenvalues a_i. Let g_j=a_(j+1)−a_j≥0 and P_j project onto entries i>j, and U_j=Tr P_j[B,D]. Since Tr[B,D]=0, A=a_1I+Σ_j g_jP_j gives T=Σg_jU_j. All same-side terms cancel in U_j, leaving the two cross-cut orientations. For the two nonnegative sums S1=Σ|U_j|, S2=Σg_j²|U_j|, Cauchy–Schwarz gives |T|²≤ S1 S2. For an entry crossing from i to l, i<l, Σ_(i≤j<l)g_j²≤(a_l−a_i)². Sum absolute values of products of cross-cut B,D entries, with both orientations, and apply Cauchy–Schwarz with weights (a_l−a_i)². Thus S2≤αβ, including repeated levels.

Choose complex unit phases s_j such that s_jU_j=|U_j| (arbitrary if U_j=0), and H=Σs_jP_j. Subtract its scalar trace; this does not change Tr H[B,D]=S1. Its diagonal entries differ by at most |l−i|, so

    ||H−(Tr H/k)I||_F² = (1/k)Σ_(i<l)|H_ii−H_ll|²
                       ≤ (1/k)Σ_(i<l)(l−i)² = k(k²−1)/12.

Hilbert–Schmidt Cauchy–Schwarz now gives S1≤[k(k²−1)/12]^(1/2)γ, proving the claimed inequality. No division was used, so zero-product and repeated-gap cases hold; k=1 is trivial.

For angular momentum generators J_z,J_x,J_y in the irreducible spin (k−1)/2 representation, Tr J_i²=S=k(k²−1)/12, [J_x,J_y]=iJ_z, cyclically. Then |T|=S and α=β=γ=√S. Equality proves sharpness. No full classification of equality is claimed. Even disjoint copies of the Pauli triple yield ratio (k/4)^(1/4) for even k, so no dimension-independent constant exists with unnormalised Frobenius norms. Thus fixed rank is essential to the statement below; it is not uniform in instanton charge.

A preliminary weaker cut-by-cut proof gave (k−1)k^(1/4); the correlated sum above sharpens it. Both were independently read adversarially. This section concerns only a Hermitian first matrix and arbitrary complex second and third matrices, no dynamics.

## 2. Even C.15 variation and uniform damping

Use actual SWY [C.5–C.15](https://arxiv.org/pdf/2602.21281v1), as checked in D435. Fix C=C_D²>0. Assume the corrected H1 zero-FI action V_0, with V_0≥c_k||w||_F⁴ for c_k>0 (B1a), the B0 trace ASD identity, the B1 chart/Pfaffian bounds, trace-orthonormal real contour and auxiliary orientation. In particular this is not the literal printed C.8 with its disputed sign; we keep C.11 gauge fermion, the C.14 weights and the D435 hypotheses for matching the corrected E and mixed fermion phase.

The fundamental moment map satisfies ||W^c||_F≤||w||_F². B0 and the triangle inequality give

    Σ_(μ<ν)||[X_μ,X_ν]||_F² = Σ_c||F^c||_F² ≤ (2+3/(2c_k)) V_0

for the four tangent matrices. Other adjoint commutators and χw are already controlled in V_0. Set M_k=max(1,2+3/(2c_k)). In C.5, barφ=X_9+iX_10, B_s=X_(2s−1)−iX_(2s), [B_s,B_s†]=2i[X_(2s−1),X_(2s)]. By the Hermitian bound applied to each real part, |Tr barφ [B_s,B_s†]|≤4K_k M_k^(3/4)V_0^(3/4). For the **fundamental variable** J (not the Fourier source J_F),

    |J barφ J†| ≤ √2||J||(Σ_(a=9,10)||X_a J†||²)^(1/2)
                ≤ √2 c_k^(-1/4)V_0^(3/4).

D435 computed the variation before replacing any Gaussians:

    ΔS_B/C = Σ_s λ_s Tr barφ[B_s,B_s†] − ε J barφ J†,
    λ = (ε_1, ε_2, −m, m−ε),   ε=ε_1+ε_2.

For δ=max(|ε_1|,|ε_2|,|m|), Σ|λ|≤6δ and |ε|≤2δ. Hence |ΔS_B|≤C δ L_k V_0^(3/4) with L_k=24K_kM_k^(3/4)+2√2c_k^(-1/4). As in H1, a fixed bilinear complex FI vector ζ gives Re V_ζ≥V_0/2−K'_k|ζ|² (do not replace the analytic bilinear FI deformation by a Hermitian absolute square). Young's inequality δL_k V_0^(3/4)≤V_0/4+27(L_kδ)⁴/4 therefore yields

    Re S_B^def ≥ (C/4)V_0 − C(K'_k|ζ|² + 27L_k⁴δ⁴/4).

All constants are finite for each fixed k. C.15 leaves the auxiliary quadratic and linear form unchanged, including fixed FI shifts; integrate it first on the same normalised contour. The estimate does not need positive rotational confinement or an ε Gaussian for B_1,B_2. Those are not terms of actual C.15.

## 3. Odd masses and the hierarchical colour traces

The actual C.15 variation from D435 is

    ΔS_F/C = Σ_(r=1)^3 λ_C^r Tr χ_C^(r)†χ_C^(r) − m μ_K†μ_K + (m−ε)μ_L μ_L†,
    λ_C=(ε, ε_1−m, m−ε_2).

There is no Θ, η or χ_R mass. C.6 removes eight global chiral rows, with four coming from the trace components of χ_C2 and χ_C3; χ_C1 retains its global trace. The trace H partners of the omitted χ rows are free normalised Gaussians because their C.8 equations are traceless. This exact spin inventory matters: an arbitrary mass on all chiral rows would fail the estimates.

At each node of a nested B1 cluster decomposition, let its ordered children be S_j, of sizes b_j. For each j>1 define a diagonal contrast on the child-scalar subspace:

    T_j = b_j I_(S_1 ∪ … ∪ S_(j−1)) − a I_(S_j),
    a = Σ_(i<j)b_i;  ||T_j||_F²=ab_j(a+b_j).

These are traceless, mutually orthogonal, and orthogonal to descendant traceless generators and Hermitian off-diagonal colour generators. Relative traces and leaf traceless generators fill the traceless θ sector. At a near node choose λ child identities; pass each near-child scalar identity down until its near leaf. At a first-far child assign its identity once, then in the all-far subtree use relative contrasts; far leaves use traceless generators. A first-far identity and all its pure-far descendants together fill u(k_child), without counting the identity again. Off-block generators at a node have dimension k_node²−Σ_child k_child². Summing telescopically and adding leaf internals exactly fills k² total colour generators for λ. For θ, Σ_v(number of children−1)=number of leaves−1, so its dimension is k²−1, as required. The spin sectors contribute eight rows per colour generator.

This is an orthogonal change of real colour frame separately in the two spin sectors. The absolute Berezin determinant is one. C.15 mass tensors contain only the appropriate spin bilinears, with the colour trace metric diagonal in each frame: they have no cross θ–λ or trace–off-block mass entry. Fundamental masses likewise use the unitary colour metric and are near/far diagonal. We estimate a sum of measurable chart integrals, not a derivative or a glued connection on the frames. No derivative of the colour rotation is needed.

Expand the Pfaffian as a finite sum over disjoint mass-edge matchings times signed Pfaffians of undeformed submatrices; this uses no inverse or nonzero unperturbed Pfaffian. In B1c each deleted low-weight trace row costs at most s^(3/2) on its dyadic scale s. Off-block and far fundamental rows have positive weight +1/2, so their deletion improves the bound; leaf factors are ordinary polynomials absorbed in the damping. Constant bilinears are bounded on compact weight sets. At a near node with p near and q far children and n=p+q−1, the actual χ_C2,3 masses delete at most 4n low θ rows, χ_C1 at most 2q low λ rows. At a pure-far split with n=q−1≥1 the totals are at most 6n, because the relative λ traces are counted only there. Thus

| Node | B1c exponent | deletion ceiling | deformed upper exponent |
|---|---:|---:|---:|
| Near/far (p,q), n=p+q−1 | −8n−6q | 4n+2q | −2n−3q |
| Pure-far split, n=q−1 | −14n | 6n | −5n |

The inert singleton near→near (p,q)=(1,0) is not a shell split; near→far singleton (0,1) has exponent −3. A same-rank transition near→far occurs only once per path; subsequent nontrivial pure-far splits strictly reduce the rank. Fixed k has finitely many tree shapes and bounds; every actual scale improves a strictly negative dyadic exponent after deletion. Volume is already included in B1c; it is not multiplied again. This extends exactly the D435 deletion check rather than assuming a new H1 estimate.

## 4. Entire dependence and the correct scaled limit

Combine the deformed bounds with spare quartic damping (take a smaller positive fraction of V_0 if needed). Any fixed polynomial in w, compact complex Fourier factor exp(−iJ_F·Tr W/√2), and their derivatives are absorbed by the damping since Tr W is quadratic in w. Derivatives in the three deformation weights bring at most V_0^(3/4) or additional mass deletions already summed over, derivatives in bilinear FI add polynomial factors controlled by the moment map, and all compact coefficients are finite. Local dominated convergence or the usual compact-contour criterion for analytic parameter integrals proves joint entireness in (ε_1,ε_2,m,ζ,J_F) at fixed real positive C and k. In particular on compact remaining variables there is an absolute difference O_k,C(δ) from the undeformed integral, by integrating parameter derivatives. This is not a finite-equivariance FI-independence assertion; use the existing H1 FI Ward proof only in the undeformed limit. Purely real Fourier sources are bounded in modulus by one, giving absolute uniformity even for unbounded real J_F, not relative accuracy where the undeformed Fourier transform is small.

For the normalization use [D308](../../g49-physical-action/d308/SPECIALIST-LEDGER.md) and SWY C.2–4. There are N_B=10k²+4k−4 centred bosons and N_F=16k²+8k−8 odd coordinates. Rescale all cohomological bold bosons by C^(−1/4) and fermions by C^(−3/8). The quartic and Yukawa terms become their C=1 forms. The ordinary times Berezin Jacobian is C^(−N_B/4+3N_F/8)=C^(7k²/2+2k−2), and the C.4 prefactor C^(−2k²−2k+2) leaves C^(3k²/2), exactly the stripped D308 factor. The cubic deformation and odd masses both scale as C^(1/4)(ε_1,ε_2,m). FI rescales to C^(1/2)ζ. The Fourier source here multiplies the **physical** W: physical w=√(2C) bold w, so J_F rescales to √C J_F (the gauge fermion's fundamental J is not this source). Thus the centred stripped integral with Fourier insertion satisfies

    X_k(C;ε_1,ε_2,m,ζ,J_F)
      = X_k(1;C^(1/4)ε_1,C^(1/4)ε_2,C^(1/4)m,C^(1/2)ζ,√C J_F).

Consequently the difference from undeformed X_k at the same scaled FI and Fourier variables is O_k(C^(1/4)δ) on compact scaled (ζ,J_F) sets, as C^(1/4)δ→0. An insertion of homogeneous physical w-degree d additionally scales by C^(d/4); strip that power for the analogous estimate. This includes ζ=J_F=0 and Cδ⁴→0, but **not** C→∞ at fixed nonzero weights or fixed nonzero FI, or the C→∞-first order explicitly discussed in SWY footnote 10 after C.26. It does not establish a joint limit without the scaled compactness condition, nor commutation of these limits.

## 5. All-charge comparison: known arithmetic, a stronger continuity diagnostic

At zero source and vanishing deformation the existing H1 Theorem B gives X_k=σ_−1(k), σ_−1(k)=Σ_(d|k)1/d. The D308 [ledger](../../g49-physical-action/d308/SPECIALIST-LEDGER.md) already identified the C.24 centred JK polynomial using Carlsson–Okounkov [0801.2565](https://arxiv.org/abs/0801.2565), Cor. 1:

    1+Σ_(k≥1)F_k(c)q^k = ∏_(n≥1)(1−q^n)^(-c)
                       = exp(c Σ_(k≥1)σ_−1(k)q^k),
    c=(ε_1−m)(ε_2−m)/(ε_1ε_2),   X_k^JK=F_k(c)/c.

Analytic continuation through c=0 is used only for the polynomial, not substitution at colliding poles. Therefore the exact discrepancy on generic fixed-ratio rays is the polynomial

    Δ_k(c)=Σ_(r=2)^k (c^(r−1)/r!) Σ_(j_1+…+j_r=k; j_i≥1) ∏_i σ_−1(j_i).

For real c>0 every coefficient contributes positively at k≥2. At k=1 or c=0 the discrepancy vanishes; complex or negative c can have accidental roots, e.g. Δ_3=c(9+c)/6 vanishes at c=−9. The m→0-first JK ray has c=1, returning p(k)−σ_−1(k), where p(k) is the partition number. At k=2,…,6 the gaps are 1/2, 5/3, 13/4, 29/5, 9. These values and the divisor sum are **known**, not our discovery. The generalisation here is that the actual C.15 real-cycle deformation is controlled at every fixed rank, so a direct boundary-free universal identification with this JK polynomial at real c>0 is excluded in the specified regime. This is not a calculation of a unique finite boundary current and is not a comparison of the authors' distinct C→∞-first limit with ours.

## 6. What remains

- Corrected H1 cohomological and measure/phase identification with actual physical OSFT and a globally admissible integration cycle is not proved here; no conclusion for uncorrected action and no new global completion.
- Arbitrary **marked string** sources and fixed external physical state transport are not covered by the w-polynomial/Fourier class. At any shell, extra low deleted rows a_v and additional bosonic shell growth β_v require β_v+1.5a_v<2n+3q (near) or <5n (pure far); even two extra low chiral rows on a near-near split can defeat this bound. Retained/reducible cuts, marked relative trace and complementary contacts must be matched separately.
- Need an independent microscopic pushforward to the quotient and physical marked boundary current; D435 weighted ALE profile alone is not that transfer. No proof of the D3 half-order cancellation or Agmon annulus and no general index/physical amplitude identity follows.
- The geometric and physical-cycle lanes are separate work; their unfinished claims are not imported.

The mathematical lemma and finite combinatorial/scale checks were independently challenged by AI, with direct source review of the deformation and adversarial inspection of the colour frame and shell bounds. Exact scripts check scalar identities, every cut inequality and SU(2) constant, random hierarchical orthogonality/accounting, shell exponents, homogeneity and known JK arithmetic. Run [check_all_rank.py](check_all_rank.py): 1,200 exact integer trace cases (including arbitrary complex B,D), 4,968 positive and 1,632 repeated gaps, 1,440 nested colour trees, SU(2) and Pauli benchmarks through dimension 100 and JK arithmetic through k=30 passed locally. An additional independent hostile run checked 3,000 exact Gaussian-integer cases at ranks 1–12. These tests are reproducibility aids, not verification of the H1 assumptions, physical OSFT or a novelty claim. No external researcher was contacted.

