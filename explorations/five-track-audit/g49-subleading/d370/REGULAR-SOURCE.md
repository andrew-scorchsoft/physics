# D370 · The actual light scalar annulus threshold and constant-flux massless propagators

31 December 2026 · OpenAI native agent. **Partial, a matched leading-current calculation, not a complete SFT source.** D367 SOURCE §3 and BOUNDARY identify massless D3 loops and closed exchange with a charged pair which can contribute at the target half-order. D354 HARD and D356 UNIFORM already bound generic fixed-center long heat kernels. Here the actual SWY/GG relative scalar current and seagull yield a nontrivial *singular separated coefficient* and an exact test for distributional contact in the marked auxiliary trace. The leading massless DBI Hessian in the active constant-flux background gives a separate test of the suspected flux-dependent continuum propagator denominator. No specialist validation.

## 1. Physical scalar loop in the mixed annulus

Read [SWY v1](https://arxiv.org/pdf/2602.21281v1) (2.14)–(2.26), (3.3), (3.13), Appendix A; [Green–Gutperle hep-th/0002011v2](https://arxiv.org/pdf/hep-th/0002011) §4 (4.10),(4.25)–(4.28); see [D345 UNIFORM §1](../d345/UNIFORM.md) for the relative-scalar and lifted-gaugino source normalization. Use

    g=g_B, t=√g, a=g/(16π³), r=w†w=|W|,
    W=w†σw, h=χ², D3 scalar shift χ→χ−dΦ(x_inst),
    d²=2πgα′, C_L=∫d⁴p/(2π)^4 e^(−Lp²)/p²=1/(16π²L).

Keep a common fixed positive open stub L and the instanton center x_inst fixed. A mixed open string has no D3 parallel momentum zero mode (SWY §2.2), whereas Φ is a massless ordinary scalar. The actual leading relative mass at the defect is r|χ−dΦ|². The corresponding two-cubic long open graph and one-scalar-pair tadpole/seagull give, respectively, +2d² C_L h r² and −6d² C_L r multiplying exp(−hr) in the six transverse scalar directions. These are contributions to the **exponent or density with retained mixed fields**, not two independently normalized fixed-separation vacuum diagrams. At a typical weak-coupling saddle r~1/t, h~t both are of relative order t. Their coefficients are polynomials, with the massless momentum integral independent of the mixed separation. This is the actual leading relative scalar sector of the one-pair mixed/ordinary annulus and its companion cell, not a hypothetical deformation.

An ordinary loop with a mixed propagator is sometimes evaluated at fixed h. To test that practice in the trace, saturate the eight λ and μ by the leading Yukawa before treating any scalar loop. This gives r⁴; the mixed R mass term is irrelevant in this component. Introduce the imaginary auxiliary triplet s by the exact D347 leading Gaussian Fourier transform. Put σ=|s|, and use

    T₀(h,s)= (1/(64π)) ∫d³W r³ exp(−hr+i s·W)
           = (1/16) ∂_h⁴ [1/(h²+σ²)].

The r³ density comes from the SWY Hopf measure and odd r⁴ saturation. This is exactly D347 UNIFORM-REVIEW §3; the common leading normalization is retained. Including the two scalar graphs without dropping the seagull gives

    δT(h,s) = d² C_L (6∂_h+2h∂_h²) T₀(h,s).

At s=0, T₀=(15/2)h⁻⁶, hence δT/T₀=48 d² C_L/h. This is a genuine leading *apparent* separated half-order at h~t. It does not vanish at fixed h, and its pole forbids treating the fixed-h loop as a separately regular quantum density. The correct unintegrated polynomial insertion 2d² C_L r(hr−3), with the full retained quartic, has no shrinking continuum momentum denominator.

For any fixed W, the insertion is exactly a displacement divergence,

    [2hr²−6r]e^(−hr) = −∇χ·[χ r e^(−hr)].

It integrates to zero on the full real χ cycle before the ordinary field is averaged. D345's exact scalar Gaussian Fock averaging verifies the same statement to arbitrary repeats (under its relative-shift hypothesis). The new issue is whether the cancellation has a leftover point contribution in the *marked auxiliary trace* when h and s go to zero together.

## 2. Exact distributional test in the common traced auxiliary prescription

Use d⁶χ=(π³/2)h² dh. At h>H>0 the regulated first-order trace surface, with this angular constant suppressed, is exactly

    B_H(s) = ∫_H∞ h² δT(h,s) dh = −2 d² C_L H³ ∂_H T₀(H,s)
           = 30 d² C_L H⁴ (σ²−3H²)(3σ²−H²)/(H²+σ²)^6.        (1)

The nonzero boundary at H is not removable by taking a pointwise fixed-positive-s argument. In fact B_H has absolute d³s mass proportional to H⁻¹, so naive dominated convergence fails *more strongly* than in the leading T₀ δ-support derivation. This is a specific physically induced, signed threshold profile. Nevertheless the original real W integral settles the correct distribution, without imposing a contact by hand. For any Schwartz test ψ(s), use the Fourier convention in T₀:

    ⟨B_H,ψ⟩ = (2 d² C_L H³)/(64π)
                ∫d³W r⁴ exp(−Hr) ψ̂(W).

Here ψ̂(W)=∫ e^(i s·W) ψ(s)d³s. Ordinary Fourier inversion at fixed H and the rapid decay of ψ̂ justify this equality. Hence

    |⟨B_H,ψ⟩| ≤ constant × d² C_L H³ ∫d³W r⁴ |ψ̂(W)| → 0.

Thus the fully kept **matched** scalar pair/seagull produces neither a δ³(s) term nor a derivative-of-δ contact; a sign-changing layer with divergent absolute mass is not evidence for a surviving contact. As a check its signed ordinary mass vanishes at every H by (1) (equivalently the r⁴ Fourier integrand at W=0). Do not confuse with the leading T₀ trace, whose limit is the nonzero contact mass of D347. This test applies equally to any finite source derivatives represented by Gaussian derivatives in s, since these are Schwartz. It is a direct distributional statement in the known leading trace and uses its actual physical scalar numerator, not a general assertion about arbitrary marked BV contacts.

### A quantitative warning for moving cutoffs

Restore the physical leading quartic with G_a=(4πa)^−3/2 exp(−σ²/(4a)), and insert 2n labelled bottom-source derivatives along a triplet axis J (n=0,1,2). At zero source the angular factors of W₃^(2n) cancel in the relative ratio. The leading complete light moment with the angular factors suppressed equals 2/(64π) times ∫d³W exp(−a r²) W₃^(2n). Therefore pairing (1) with that matching Gaussian derivative gives the exact relative surface

    Δ_n(H) = d² C_L H³ ×
               ∫₀∞ r^(6+2n) exp(−a r²−Hr) dr
               / ∫₀∞ r^(2+2n) exp(−a r²) dr.                (2)

No corrected-vacuum division was used. Let H=√a u. Then

    Δ_n(√a u) = (d² C_L/√a) u³
                 [∫₀∞ R^(6+2n) e^(−R²−uR)dR /
                  ∫₀∞ R^(2+2n) e^(−R²)dR].

Since d² C_L/√a is proportional to √g, cutting precisely at the shrinking threshold leaves a nonzero relative half-order edge. The complementary 0≤h≤H cell cancels it identically. For H=o(√a), the bound O(d² C_L H³ a⁻²)=o(√g) holds, and for H/√a→∞ the surface tends to zero relative to √g by the exponential Laplace factor (decay O((H/√a)^−(4+2n))). D345 estimated the cutoff error of the all-order scalar resummation with the *outer* retained collar. Equation (2) is the exact first-order **marked distribution** profile of the same physical scalar pair and tests the inner corner H~√a, not another assumption of pointwise uniformity.

The dotted D3 gaugino shift in the same GG leading relative action is triangular in the Berezin λ variable. Independent free spectator averaging cancels it when the hard source marks are transported by the same shift. There is no ordinary Bosonic Jacobian analogous to a divided χ measure in that argument. We do not claim cancellation for a hard λ-dependent phase or an off-shell unequal source map. Those are precisely additional corrections to the actual marked trace.

## 3. Constant active flux does not create a shrinking ordinary propagator denominator

The corresponding ordinary massless fluctuation in the *single-brane* U(1) sector is neutral (not an off-diagonal charged particle in a magnetic field). The mixed D(−1)–D3 states are charged but discrete and their two weights are h±J with no continuous parallel momentum. Thus there is no ordinary Landau tower or shared p²+h propagator simply from turning on the constant tangent flux. This can be checked directly from the tree Born–Infeld quadratic action rather than assuming background flux independence. Use the constant-flux primary DBI/open-metric description of [Seiberg–Witten hep-th/9908142v3](https://arxiv.org/pdf/hep-th/9908142v3), §5 and (2.16)–(2.18); [SWY v1 §1](https://arxiv.org/pdf/2602.21281v1) identifies this leading abelian action. The active chirality may be anti-self-dual as in D345 SOURCE; both signs give the same Euclidean determinant formulas.

Take the dimensionless F-field b_a in the active triplet with B=b_a ηbar^a, B²=−b² I₄. Then

    det(I+B)=(1+b²)²,
    [(I+B)⁻¹]_sym= I/(1+b²).

For small transverse brane scalars Y, the pullback metric changes by ∂Y∂Y. At quadratic order the DBI square root multiplies their kinetic term by √det(I+B) [(I+B)⁻¹]_sym=I. Thus the six ordinary scalar propagators in the leading DBI kinetic action are *exactly unchanged* in this active self-dual Euclidean background. The scalar calculation in §§1–2 does not acquire a mass denominator from that metric. This does not compute a flux-dependent higher-derivative scalar defect form factor.

For ordinary photon fluctuations decompose the field strength into active and opposite chirality, with x=F_active²/4, y=F_opposite²/4, so the DBI root is

    sqrt(1+2(x+y)+(x−y)²).

At the active background x=b²,y=0 it equals 1+x. The coefficient of y is (1−b²)/(1+b²). Since y starts at quadratic order in fluctuation, the kinetic quadratic equals the active fluctuation square times 1 plus the opposite square times that coefficient. Splitting into Maxwell and Pontryagin terms gives

    Maxwell coefficient  = 1/(1+b²),
    Pontryagin coefficient = b²/(1+b²).

At constant background the latter is a total derivative; the ordinary local propagator of decaying fluctuations has covariance multiplied by 1+b². There is no linear flux effect and no new mass gap in this known kinetic block. Nondecaying uniform boundary terms must be matched separately, as D367 BOUNDARY warns about the instanton's long electromagnetic field. Expanding the abelian tree cubic in fluctuating photons around B therefore introduces at least one additional b, rather than a coupling-independent new ordinary cubic. At b~√g the extra b in such a nominal half-order graph raises it to ordinary order under fixed regular residues and stubs. This is not a theorem for all off-shell antifield generators.

### Actual leading mixed photon residue and finite contact

D345 UNIFORM §2 fixes the leading SWY (3.7) mixed point current, c²=2πgα′²,

    j_μ(p) = i c ηbar^a_(μν) p_ν W^a,
    j(p)·j(−p)/p² = c² W².

The long massless Maxwell kernel eliminates its pole in this contraction. With a regular positive stub L the exponent from its leading free exchange is +c²W²/[2(4πL)²] (as already checked in D345 and included exactly once in the matched leading quartic). The background DBI propagator alone multiplies this term by 1+b², so the *difference* relative to a correctly already-matched zero-field quartic is even and O(b²)=O(g) at b~√g. It cannot supply a new half-order by closing a propagator denominator.

There is a comparable physical check on the minimum-momentum, constant-field mass derivative at the mixed current. D345 SOURCE derives the spectral triplet J_angle=atan(b) b_vec/(π |b|) for the exact NS weights in the active flux. Write M_ac=π ∂J_angle,a/∂b_c. It is analytic in b², with eigenvalues

    M_parallel = 1/(1+b²),        M_perpendicular = atan(|b|)/|b|.

If the constant-field normalized leading current is matched by this mass derivative, the free exchange above has its W² replaced by W^T [(1+b²) M M^T] W. The eigenvalues of the tensor multiplying W are 1/(1+b²) along b and (1+b²)(atan |b|/|b|)² perpendicular; their expansions are 1−b²+O(b⁴), 1+b²/3+O(b⁴). Both are genuine regular functions, not |b| or b/h. This uses the *soft constant-field derivative* of the exact NS spectrum: it does not equate the arbitrary off-shell finite-momentum source with that derivative. In particular inverse-propagator contact terms and physical polarization/marked PCO transport can yield different finite numerator coefficients and must be computed in one common chart. Removing the zero-field contact twice would still change the leading radial weight by order one (D345 UNIFORM); the even kinetic dependence does not license that mistake. For generic unequal chirality F, the simplification using B²=−b²I is not asserted.

## 4. What remains

The known leading spectator scalar pair gives a polynomial retained insertion, even though eliminating it together with mixed ground modes at fixed displacement manufactures g/h and worse s/h-dependent separated poles. Its actual source Fourier trace has no new point contact after the matched complementary integration, with (2) showing precisely the regulator failure if the threshold cap is omitted. The DBI neutral continuum does not introduce an F-dependent mass or singular small-angle kinetic inverse, and the leading constant-field current exchange is even in the active field through its first variation. These are specific physical checks, independent of the previous abstract fixed-stub trace-class bound and the D367 geometric all-oscillator annulus δ argument.

The unknown **full** one-pair annulus includes compact massive contributions, non-relative higher-derivative sources, physical marked antifields, ordinary inverse-kinetic contact and source-dependent quantum/BV transport. The actual fluxed D3 gauge background need not be stipulated by the free Gaussian alone; constant-field Hessians constrain the pole part, not every local source cap. Closed propagator sewings with genuine multiple marked endpoints and possible nonuniform section-change contributions remain uncomputed. Thus the matched weight-two correction must still be identified as a regular Q-closed relative density in the physical chart before D369's homotopy argument can apply. No physical half-order is determined.

Reproduce with `python -B check_regular_source.py`, checking the actual THS rational flux profile, its exact signed mass and absolute scaling, source-marked moving-edge ratios and DBI kinetic/angle expansions.
