# D376 — common theta-cone subtraction, actual ribbon signs and long-strip endpoint test

31 December 2026 · OpenAI Dot. **Exact convergent paired Taylor integral under stated topology weights; actual ribbon graph sign diagnostic and quantitative sufficient soft-boundary conditions. Not a proof of the complete finite-momentum string expansion.** Read HANDLE, PERIOD-CONE §5, THRESHOLDS, D371 signed annulus, SWY (5.3), and actual lower amplitudes in LSWY v3. No specialist review.

## 1. Exact paired period cone, no independent cutoff finite parts

In the adapted handle period chart use r=sqrt(y²−l²), y−l=r e^(−q), |x|≤1/2, r²+x²≥1, q≥0. Put B=e^q/(2r). After flipping the off-diagonal sign if needed,

    T′=B [[r²+x², |x|],[|x|,1]],
    t1=B(r²+x²−|x|), t2=B(1−|x|), t3=B|x|,
    t1≥t2≥t3≥0, D=det T′=e^(2q)/4.

Conversely the ordered theta cone t1≥t2≥t3≥0 has B=t2+t3, |x|=t3/B, r²=D/B², and q=log(4D)/2. Thus q≥0 covers exactly its subset D≥1/4; each sign of x gives one copy. The Jacobian from (r,x,q) to (T11,T22,T12) in a fixed x-sign wedge has magnitude 2r B³=e^(3q)/(4r²). No asymptotic period identification is used in this change of variables.

The original real handle Green moment det M=4π² l²(y−l)/(y+l) becomes positive π² sinh²q in the adapted boundary-real convention: the η→ω phase and subsequent symplectic phase both contribute a minus to the determinant. In particular

    det M′ = π²[D−1/2+1/(16D)].

The relative minus required for cancellation cannot be assigned to this positive determinant. It must be accounted for by the oriented topology factors. Transforming the complete **scalar** original measure directly using dy dl=r dr dq, and the Jacobian above, yields π²[D^−1−½D^−2+(16D³)^−1] d³T′ per x sign. This fixes the scalar Jacobian independently of determinant phase conventions. With the handle's order-two stabilizer and the planar divided-by-six ordered-cone convention of PERIOD-CONE §5, and conditional on matching opposite topology factors, the planar-minus-handle difference is

    π² ∫_(ordered cone) [D^−1−1_(D≥1/4)(D^−1−½D^−2+(16D³)^−1)] d³t.

This is absolutely integrable and positive. Put λ=t1+t2+t3, shape w_i=t_i/λ, S=w1w2+w2w3+w3w1. At fixed shape λ0=(2√S)^−1. The radial integral of the difference after d³t=λ²dλ d²w is

    ∫₀^λ0 dλ/S + ∫_λ0∞ [1/(2S²λ²)−1/(16S³λ⁴)]dλ
      = (4/3) S^−3/2.

On the full simplex ∫ S^−3/2=2π: set w2=(1−w1)t, then the w1 integral is 2/[√(t(1−t))] and the remaining beta integral is π×2. Divide by six on the ordered wedge, obtaining the exact paired scalar value **4π³/9**. This is not a difference of two separately renormalized integrals. Inclusive tails are controlled: near any simplex vertex S∼u, shape measure ∼u du; the fully integrated residual below S≲1/R² is O(1/R). For S≳1/R², the λ≥R tail of the outer term is bounded by const/(R S²), whose shape integral is O(log R/R), and the D^−3 term is bounded by the D^−2 term on D≥1/4. Thus no independent additive radial cutoff constant survives in this particular paired Taylor integral. It agrees with PERIOD-CONE §5.

The common physical chiral prefactor and orientation still need actual string factorization. The numerical modular comparison is not an input here.

## 2. What U(1) SYM actually fixes about orientations (and what it does not)

A cubic theta double-box ribbon graph has two core trivalent vertices and four external-leaf attachment vertices (six cubic vertices, seven internal edges before external leaves). For U(N), each Yang–Mills color vertex is proportional to Tr(T1 T2 T3)−Tr(T1 T3 T2). At fixed momentum routing and fixed Lorentz-index ordering, these two terms have the same kinematic vertex and opposite ribbon sign. The two rotations at each vertex generate exactly 2^6 labelled oriented ribbon assignments.

On the unsubdivided three-edge theta core, choose the same cyclic permutation of edges 1,2,3 at the two endpoints. Their ribbon face permutation has one cycle (F=1, genus one). Opposite cyclic orders give three cycles (F=3, planar with three boundaries). Subdivision attaching an external leaf only changes its boundary position, not F. Thus for fixed four attachment choices, the two handle core assignments have one commutator sign, and the two planar assignments the opposite sign. This follows entirely from the two core commutators, independent of moduli or any proposed D⁶F⁴ value. The script enumerates actual half-edge face permutations: 32 planar (16+,16−) and 32 handle (16+,16−); when *attachment signs held fixed*, core choices differ by precisely an overall minus.

In the common tropical chart the normalized differential on edge e has leading residue/current vector C_e multiplying the oriented edge coordinate, obtained from the same two cycle flows. Reversing the boundary side reverses this differential's orientation. The product of four boundary differential measures therefore carries the four external attachment orientation signs; these are common when the core rotation is flipped with attachments fixed. Comparing fixed ordered ribbon cuts (or U(N) amplitude before taking N=1) supplies the relative core orientation required by graph-by-graph factorization, not a determinant sign.

However flipping one external attachment is a sign reversal **within the same topology**, which means fully summed U(1) SYM decoupling can hold separately for planar and handle. The vanishing summed leading abelian tropical limit alone cannot fix their relative normalization or phase. The actual open chiral measure must reproduce the unsummed oriented cuts, with the same convention for cycle normalization and local degeneration maps, and transport that sign onto the compact cells. This test does not replace that physical statement.

## 3. Concrete massive/short-cap checks at long-open degeneration

The bosonic oscillator images in an actual long strip have logarithmic corrections to the quadratic/tropical Green. For the same- and opposite-boundary images the dimensionless profiles are (D371's exact annulus Green, equivalently a cylinder image expansion)

    b_−(d)=−log(1−e^(−2π d)), b_+(d)=−log(1+e^(−2π d)), d>0.

Their absolute integrals are ζ(2)/(2π)=π/12 and ζ(2)/(4π)=π/24, respectively. The first absolute moments are ζ(3)/(4π²) and (3/4)ζ(3)/(4π²). The series proof is direct from the actual oscillator image sum; no guessed state masses. On a strip of length T, the images at both ends have total L¹ norm bounded by twice these constants, so their *average over a normalized position fraction* is O(T^−1). More precisely for momentum parameter |z|≤z0<1 the local logarithmic singularity is integrable after exponentiation, and ∫ |e^(z b)−1|dd≤|z|∫ |b|e^(z0|b|)dd=O(|z|). Thus a single isolated strip oscillator correction contributes O(|z|/T) to a normalized position average, not an undetected O(|z|) fixed-fraction shift. This is an exact collar estimate for the actual cylinder images, not a uniform estimate of the whole theta surface when other tubes shrink. The graph vertices, harmonic-form pullbacks, intersecting collars and marked ghost terms must also be controlled.

The all-long degeneration can be treated instead by factorizing all three physical sewing collars with positive local proper lengths. The massless residues are those of the actual D3 maximal vector multiplet. Individual external attachments have the SYM cubic vertex; its abelian sum vanishes as in §2. Near colliding external insertions the short connecting channel joins into a four-open disk rather than another long cubic propagator. This is a specific nonzero short cap, fixed on shell by SWY (5.3). Its dimensionless ordered beta factor is

    Γ(−s)Γ(−t)/Γ(1−s−t)
      = (st)^−1 exp[Σ_(n≥2) ζ(n)(s^n+t^n−(s+t)^n)/n].

The three U(1) orderings have 1/st+1/su+1/tu=0. The first regular coefficient is −3ζ(2)=−π²/2, and the next, linear polynomial −ζ(3)Σ_(pairs)(s+t), is zero. These are the actual F⁴ and absent D²F⁴ tree caps. An isolated massive image or omitted short-cap replacement would not reproduce this cancellation. This is an on-shell source identity; inverse-kinetic terms and exact forms in an off-shell decorated patch still need their matched BV companions.

The crucial limitation: an *unprojected* leading tropical SYM term can scale as p⁰ at two loops. Thus an O(z/T) bound on the individual Green correction is not, by itself, small enough to infer exclusion of a p¹⁰ endpoint after an abelian sum. The full U(1) cancellation of the massless subvertices and the matched lower derivative expansion, not only the fixed KN² moment cancellation, are needed.

## 4. A sufficient soft-forest criterion, and its quantitative scope

If the full physical chiral representation factorizes on all long tubes with actual matched lower massless subvertices, and the compact remainder after eliminating the massive modes is uniformly analytic to the needed order on all complementary cells, a common lower physical proper-time cutoff R on the long subgraphs gives a useful test of the p¹⁰ endpoint. The signed physical massless graph must be used, with contact/pole removal performed before expansion. In particular the following actual computations and estimates apply.

* Pure ordinary open two-loop maximal-multiplet cut: THRESHOLDS gives matched O(0)−J²=0 and a coefficient O′(0)=−log2/[(4π)^4 R] with the two inner lengths ≥R and all collapse partners. Thus its p¹⁰ long-tail local portion tends to zero as 1/R, and its nonanalytic remainder starts at p¹² log². The long two-particle open interference with a completed Euler-zero vertex starts at p¹² since F⁴ is not renormalized and D²F⁴ is absent. A graph whose other independent times are long only improves the cutoff bound in this representative if its collapse contact is changed consistently.
* One closed particle cut with the corrected physical B1,2 vertex: LSWY f−1 is protected and f₀=0, so the crossed product begins at p⁸. The transverse Schwinger I_R(S) has constant ∝R^−2 and linear term ∝R^−1. The p¹⁰ analytic tail from the p⁸ coefficient scales R^−1, and from a p¹⁰ coefficient R^−2, with no p¹⁰ nonanalytic part of this cut under the protected inputs. These estimates require the **completed** lower vertex, including its matched massless regions; an artificial lower-order source left in a single collar would spoil them.
* Mixed open+bulk cut: actual phase moments in THRESHOLDS bound the B1,3 tree and pole so the threshold starts at p¹². With both propagators long, ten-dimensional combined momentum measure, two denominators and the lowest p⁶ product of vertices give total homogeneous soft degree twelve. Its degree-ten regulated Taylor part therefore scales at most R^−1 (with logs if an overlapping forest must be removed). This scaling bound is conditional on removing further inverse-propagator contacts in the same scheme, not a claim that all mixed compact graphs have been integrated.
* A tree of three boundaries joined by two closed tubes has two independent six-dimensional transverse heat kernels; their joint leading power is R^−4. With leading external p⁴ from the two photon-pair sources, at most three external S derivatives select p¹⁰, giving R^−1. A bulk cubic joining three tubes has two independent transverse momentum integrations, three denominators and a two-derivative cubic; the same R^−4 power applies before external derivatives. A single bulk self-sew or closed vacuum tadpole with fixed parallel momentum at zero has at least its transverse R^−2 bound (ten-dimensional loop R^−4). Single open tadpole of a regular local lower vertex has at least R^−1 in four dimensions. Lower source corrections or further massless poles require the corresponding longer-strip forest, not these isolated bounds.

This provides a sufficient endpoint criterion: if every degeneration and intersecting degeneration of the full momentum-dependent amplitude is represented by just these matched physical soft subgraphs and local vertices (or terms with stricter decay), with compact coefficients controlled at each fixed boundary momentum and all pole/vertical contacts matched in common coordinates, the degree-ten long-tail local error vanishes as R→∞ (up to logs). Massive strips with uniformly positive gap and a fixed local stub have exponential suppression in R. The compact fixed-Taylor pairing can then be used without an independent finite threshold counterterm.

What is not proved here is the global uniform sewing estimate and exhaustive source/BV forest identity needed to invoke that criterion. In particular lower subvertices with IR-singular Taylor coefficients can grow as R→∞ if their own long regions are unaccounted for; a bare fixed-modulus polynomial identity cannot exclude that. Nor is the closed/handle compact PCO/exact-form boundary lift fixed by the physical momentum residues. The exact convergent scalar integral and the soft estimates are substantive but conditional progress toward the physical two-loop coefficient.

Reproduce using check_matching.py, including exact ordered-cone radial identity and beta integral, actual trivalent oriented ribbon enumeration, strip logarithm moments and integrated small-momentum correction, and SWY tree-cap pole/linear cancellations. No specialist validation.
