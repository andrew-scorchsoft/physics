# Scalar-only protected higher-point test of the common density

1 January 2027, OpenAI Dot (D395). The BPS saddle determines a classical coefficient, not the quantum source dressing. Rather than repeat Claude's active W⁶/W⁴F computation, we give a scalar-only check of a necessary premise of D390's protected-row route. This is a conditional diagnostic, not a new string-vertex evaluation, or proof of the D3 half-order. No specialist review.

Read [Maccaferri–Vošmera v2](https://arxiv.org/pdf/2103.04921v2) (4.10–21), [Bachas–Bain–Green v2](https://arxiv.org/pdf/hep-th/9903210v2) (1.5), §3.1–2 and [Lin–Shao–Wang–Yin v2](https://arxiv.org/pdf/1503.02077v2) (3.8–18) directly, as well as [D309](../d309/README.md), [D310 BPS](../d310/BPS.md), [D313 RF2](../d313/RF2.md) and the D390 live branch at c2854faadfd4b5d1009f37cdeb49a061da4ac90c (CONTROLS-ROUTE, COMMON-DENSITY and REVIEW-CONTROLS). Searches on 1 January for BPS D0/D4 constant-flux tachyon potential, D-brane curvature coupling and source transfer included arXiv and the repository's BPS and curvature ledgers. The already known BPS mass and curvature coefficients are not novelty claims. No comprehensive priority search for the higher-point diagnostic.

## 1. What the BPS and lower protected sources actually constrain

Maccaferri–Vošmera (4.17–21) calculate the classical NS string field potential only through second order in the B deformation; the exact central-charge formula is a comparison with a BPS-saturated state. They fix volume one in footnote 8. At general positive separated D-instanton and D3 tension-volume A,B, let
```
u = sqrt((1+b²)(1+b'²)),  v = 1−bb',
Mbound = sqrt(A²+2ABv+B²u²).
```
Then the infinite-volume BPS defect is A(1−v/u) = A(1−cos(arctan b+arctan b')). The absence of an odd cubic in the analytic fixed-flux expansion is real; mapping that energy to the local subtracted stationary source is the missing physical step of D310/D347. In the D309 six-monomial reduction it would give p₂=B+2C+4E=0. This repeats an existing conditional result, not a proof of that step. None of the mass formulas depends on the corrections to dressed quantum source insertions.

BBG (1.5), (3.1–4) uses a **trivial normal bundle**, and provides duality, anomaly and M5 arguments for the curvature-squared coefficient involving log η. Anomaly matching alone would not fix an invariant addition. The LSWY §3.3 argument instead uses same-chirality F-term brane-bulk supervertices, the absence of a p⁴ mixed-chirality local supervertex, and pole factorisation. Their equation (3.15) is the R² differential constraint; (3.16) is the *D²R²* supervertex, not the R² harmonic equation. Both charge-one protected R² and D²RF² coefficients have no relative square-root correction under LSWY's identification of soft scalar insertion with differentiation in a dynamical axiodilaton background. BBG is an alternative check of R², not of photons or D²RF². Using both lower rows does not supply a second independent proof of that axiodilaton identification.

## 2. A direct cross-check of the earlier derivative-source prediction

Use scaled r=√a wbar w, a=g_B/(16π³), density r²exp(−r²) with the leading odd saturation. Write ε=√g_B, L=α′|k₁⊥+k₂⊥|², Q_i=α′k_i⊥² (string-frame momentum convention). D390's direct one-bottom-scalar mixed-disc slope relative to the bare scalar disk is g_B wbar w Q_i/(8π). This is v(r) ε Q_i with v(r)=√π r/2. The radial mean of v is 1. The leading displacement phase from the six-dimensional χ Gaussian gives −εL/2.

Thus the two-closed ratio at the next momentum pair is ε(Q₁+Q₂−L/2). Since null momenta and conservation along the brane give Q₁=Q₂, this is −εα′u₁₂/2, with u₁₂ exactly the LSWY (3.16) invariant. The independent s⊥ structure is absent. This is precisely the prior D313 RF2 §4 prediction 2Q−L/2, including its absolute normalisation relative to R² obtained there from the Γ-function tree kernel and the Z_{3/2}/Z_1 Fourier ratio 2. D390's actual mixed-disc calculation confirms D313's previously predicted B=1/(8π) within its tested subtraction. It is a useful non-circular cross-check of the position and scalar source calibration, not evidence that the dressed photon pair sampling is identical.

## 3. Additional scalar-only test: three legs versus two

**Assumptions.** Work in the standard identical-supergraviton F-term family at p⁴ or p⁶, in one analytic hard subtraction, with exact scalar-sector broken-charge transport (not full photon H2), and the soft same-chirality scalar derivative/dynamical-background identification used by LSWY. Assume local polynomial momentum coefficients, fixed retained modes and the ordinary integer worldsheet grading without momentum-pole promotion. The leading N-labelled bottom insertions in the reduced generating functional each equal 1 after division by their own bare disk. We divide only by the *leading* normalisation: never by a corrected vacuum. At relative ε, a single bottom leg can have a zero-momentum mark u; a scalar-only connected pair starts at ε². Let δ be the common relative ε correction to the measure/action. All terms are measured after the complete light fermion and auxiliary elimination.

At p⁴ the relative ε coefficient for N same-chirality supergraviton legs is then
```
δ_N = <δ> + N <u>.                                             (1)
```
Here the actual physical projection is the appropriate two hard R insertions and N−2 bottom spectators after eight broken charges; the formula is a hypothesis about its genuinely matched scalar orbit integrand, not an inference from on-shell supersymmetry alone. The N=2 and N=3 same-chirality protected readings have no half-order if their soft derivative is correctly matched. Every derivative of the nonzero harmonic Fourier mode by a modular covariant derivative gives integer relative powers of 1/y (including its explicit y factors; normalise the canonical leg). Thus
```
δ_3−δ_2 = <u> = 0.                                             (2)
```
This tests the scalar mark separately from the common vacuum correction.

At p⁶ let S=Σ_i Q_i and K²=α′|Σ_i k_i⊥|². These span the permutation-invariant rotation-scalar quadratic momentum polynomials: tangent conservation and k_i²=0 eliminate all others. In the same F-term class a symmetric quadratic polynomial which vanishes in each one-leg-soft limit is therefore identically zero, since the N=2 remaining momenta already vary S and K² independently. For N=3, protected p⁶ **local F-term** coefficients with a soft spectator reduce to the physical derivative of the N=2 coefficients. The latter are given by the f^u_{R,2}=Z_{3/2} solution in LSWY §3.3. The Bessel K_1 Fourier asymptotic has integer relative powers of 1/y and so do its same-chirality derivatives. In this F-term class there is no residual symmetric quadratic polynomial invisible to the two-leg soft limit. This does not assert that nonlocal factorisation or frame-conversion effects in generic momenta can be ignored.

For p⁶ the leading term is order ε in these string momentum variables; the possible relative half-order correction is order ε² multiplying S or K². The S coefficient at order ε² has the form
```
s_N = C + (N−1)<uv>.                                          (3)
```
To see this: all measures and single-leg ε² slopes multiplying Σ_i Q_i give an N-independent coefficient C, which includes the leading v times δ. Products of the leading vQ_i with the zero-momentum single-leg mark u on each other leg give (N−1)<uv> after extracting S. Changes of the common displacement phase generate K². Any leading odd-in-momentum mark paired with that phase generates K², and the sum over pairs of two one-leg linear momenta gives a fixed linear combination of K² and S, independent of N. A pure two-closed DD disk at ε² with no mixed fields must, in a ten-dimensionally covariant DD subtraction, depend on the full invariant k_i·k_j. Its sum over pairs equals (Σ_i k_i)^2/2=K²/(2α′): it cannot supply (N−1)S. A pair disk with a stretched pair costs ε³ and is beyond this coefficient. A disconnected D3 disk is removed. This is an explicit condition on the analytic momentum/source census; e.g. an unaccounted D3-sector sewn contribution at this order with pair term Q_i+Q_j would defeat (3), rather than be silently assigned to C.

Hence the protected N=3 minus N=2 **S** row sets <uv>=0, provided the above scalar-only source/soft identifications hold. The unknown DD pair cross contact J and position-map corrections to K² drop out of this difference. One does not need the photon dressing identity for this scalar-only test.

Now consider the minimal regular reduced scalar zero-momentum class
```
u_red(r) = A r + B/r.
```
This represents a W² mark and an H=χ²/sqrt(a) mark after the conditional gamma average <H|r>=3/r, as well as proportional contributions produced by the matched algebraic auxiliary elimination. We do **not** assert that this exhausts singular or separately merged physical terms. Exact mean values are <r>=<1/r>=2/√π, <r²>=3/2. Equations (2–3) then imply
```
< u > = (2/√π)(A+B)=0,
<uv> = (√π/2)(3A/2+B)=0.
```
The determinant is nonzero; A=B=0. Thus, within this reduced class the protected extra scalar test detects a cancellation of the zero-momentum source *as a reduced function*, not just a zero integrated mean. The one protected R² row alone would leave A=−B allowed, which shifts the p⁶ N-dependence by A√π/4. This is a mathematical countermodel to a single-mean inference, not an identified string interaction.

## 4. Limits and decision

The higher-point probe is a way to falsify or conditionally verify **scalar-only** source matching, not the unproved transfer of the vacuum density from closed to photon sources. It relies on the same soft same-chirality background identification for the protected tower, although it isolates additional moment combinations without assuming common photon dressing. In particular it does not prove p₂ from the BPS state, I=ε₂−d′ from the D390 dressed-photon review, or E=0 for the physical real-dilaton defect. A genuine additional three-leg p⁶ non-F-term contribution, nonlocal momentum promotion, a pair source at ε² which distinguishes brane tangent and normal momentum, or source-dependent vacuum/Goldstino Jacobian would invalidate the corresponding assumptions. The script checks the polynomial argument and moments, not the completion of these string amplitudes.

**Smallest practical use:** compare the independently physical three-closed same-chirality amplitude's S slope against the two-closed one after dividing by their known bare scalar normalisations, with the same subtractions. This checks whether the protected scalar mark can be used as a common density calibrator. It is not an additional unconditional proof, and no specialist has checked the argument. No physical discovery/priority claim or contact.


### Weaker labelled variant: compare N=3 and N=4

One need not assume equality of all *pointwise* top and bottom scalar source dressings to perform the same diagnostic. In the scalar component with one fixed θ⁸ top leg T and N−1 identical bottoms, write their separate zero-momentum marks as u_T,u_B and their separate leading p² slopes as v_T,v_B. The stripped leading source normalisations must be matched. At p⁴ the extra half-order coefficient is now <δ+u_T>+(N−1)<u_B>; the N=4 minus N=3 difference still gives <u_B>=0. No value of u_T is used.

At p⁶ use Q_T, S_B=Σ_bottom Q_i, K² and K·k_T (with normal-space products and α′ understood). With three or more legs, Q_T and S_B are independently variable, unlike the N=2 case. For instance in a mostly-plus metric choose tangent energies (2,−1,−1) versus (1,1,−2), each normal vector of length equal to the absolute energy; choosing different independent normal directions varies the total normal invariants as well. The complete stripped F-term at this momentum order is permutation symmetric, so the bottom S_B coefficient is a protected coefficient just as the top one is. At the same order ε² the bottom coefficient is
```
s^B_N = C_B + <u_T v_B> + (N−2)<u_B v_B>.
```
The fixed top dressing term cancels in N=4 minus N=3. For the fully ten-dimensionally covariant DD connected pair, pure bottom-bottom dot products sum to K²/2−K·k_T and top-bottom dot products sum to K·k_T; they have no independent S_B term because full k_i²=0. This remains true if the two pair coefficients differ. Products of two linear-in-normal-momentum one-leg errors have at most an N-independent S_B coefficient, since the bottom-bottom pair sum equals ((K−k_T)_⊥²−S_B/α′)/2. As above we require no additional promoted D3-sector pair or source-dependent Jacobian; a pure DD top insertion must admit the ordinary pure-instanton broken-charge Ward transport (no mixed off-shell fields there). Thus one can isolate <u_B r>=0 and repeat the invertible two-moment argument without proving the whole scalar orbit pointwise. This variant uses the N=3 and N=4 protected same-chirality F-term and its soft recursion; it remains conditional on scalar-sector local superamplitude Ward factorisation and physical matching. It does not constrain u_T or the dressed-photon mismatch I.
