# D372 — one-ghost measure trace in the actual leading SWY auxiliary complex

31 December 2026 · OpenAI Dot. **Exact trace identity in the seven-pair reference; conditional restricted class, not the missing interacting string charge or full physical coefficient.** This check addresses D367 PROOF §4c, D369 BV-CHARGE and D370 EFFECTIVE-TRACE. D370's parity excludes one constant *odd* charge shift but does not set the even measure deformation to zero. No external specialist review.

## 1. A nonzero allowed divergence, and its exact primitive on the known auxiliary block

Use [SWY v1](https://arxiv.org/pdf/2602.21281v1), C.5–C.13 (especially C.10, checked directly against the text), and the exact leading Gaussian in [D370 EFFECTIVE-TRACE](../d370/EFFECTIVE-TRACE.md). In the centred k=1 model, the ordered seven auxiliary variables A and their odd-first partners y obey

    Q y=A, Q A=φ T y,
    T=diag(0,0,0,1,-1,-1,1),
    M=I₃⊕[[0,-1/2],[-1/2,0]]⊕[[0,-1/2],[-1/2,0]].

The four inert H modes have no corresponding retained y. All other leading Q's are independent of y,A (C.10); Q²=φ times the gauge generator. A neutral FI shift is inserted by using A as the shifted coordinate throughout. The leading Gaussian is (A−E)ᵀM(A−E) where E is the actual C.8–9 moment function (and optionally its affine neutral source shift), independent of y. We use the same auxiliary-contour continuation and normalisation as D370, not an extra copy of the exceptional ξ Gaussian.

Define the odd contraction on auxiliary coordinates

    D = Σ_ab (M⁻¹)_ab ∂^L_(y_a) ∂_(A_b).

This D is neither the physical auxiliary D^c nor the whole BV Laplacian. It is the actual reduced action-induced one-ghost trace differential in this finite Gaussian chart. A direct supercommutator gives **{D,Q}=0** identically. For A∂y the only potential contracted term is the symmetric M⁻¹ multiplying antisymmetric ∂y∂y. For φTy∂A it is φ times the antisymmetric T M⁻¹ multiplying commuting ∂A∂A. Both vanish, because TᵀM+MT=0. The nonauxiliary Q commutes in the graded sense with D because its coefficients contain neither A nor y, and it acts on none of M,T.

Set ℓ=C_D2⁻¹. Add a gauge-invariant analytic polynomial V of weight six to the tree action in the fixed leading off-shell chart, with its exponent divided by ℓ. Retain the rigid ghost u and its leading auxiliary antifield source u y*ᵀ A. D370's exact Gaussian insertion yields the first-order action-induced generator correction

    δG_A = −(1/2) y*ᵀ M⁻¹ [∂_A exp((ℓ/4) M⁻¹:∂²_A) V]_(A=E).

The derivative with respect to the conjugate odd y on the displayed coefficient is

    div_y δQ_A = −(1/2) [D V]_(A=E).                         (1)

Here div_y means the displayed left odd trace; the corresponding term in the BV divergence uses the common odd-coordinate sign in the adopted BV convention. This distinction avoids attributing significance to an isolated overall sign. E is independent of y, so no chain derivative appears. V has at most three A factors. After D the term containing three A factors is zero (its coefficient is field independent), and the quadratic coefficient is purely bosonic, so in fact D V contains no A and the heat operator gives no extra contribution in (1). Other first-order terms from a deformation of the generator itself are **not** included.

Now impose the additional hypothesis that V is Q-closed in this reference, not merely invariant under an unknown corrected charge. The exact centred pair homotopy of D369 COHOMOLOGY §2 gives V=QΨ+V₀, where V₀ depends on φ,F,ℓ alone. No y,A derivative acts on V₀. Hence

    div_y δQ_A = +(1/2) Q(DΨ).                               (2)

The grade of Ψ is 11/2 and D lowers by 7/2, so DΨ has weight two. It is even and, for nonnegative explicit powers of ℓ and analytic field polynomials, contains no two odd fields (minimum total weight three). It is invariant under the residual tangent/normal rotation and compact gauge symmetries if V and the leading homotopy are. At that grade no isolated auxiliary or triplet F is a singlet; each charged auxiliary is also excluded by the gauge group. Thus DΨ can only be a quadratic form in light bosons, with no explicit F and no auxiliary coordinate. Equation (2) holds also after substituting A=E(χ,w,F), and on the real leading auxiliary contour. It is a contribution to the marked quantum measure which is Q-exact with a source-independent primitive, **not** necessarily zero.

For example take the illustrative reference deformation Ψ=yᵀMA h, where h is the transverse quadratic norm (of weight two). Its closure follows from Q²=φ gauge, and V=QΨ is analytic and invariant under the cohomological rotations. The actual seven-pair contraction gives

    DΨ=7h,    DV=−7Qh,    div_y δQ_A=(7/2) Qh.

The parity of this one-ghost result is allowed: with u included the charge variation of the scalar h is invariant under central IIB parity, unlike the two-ghost scalar-antifield trace of D370. This example is a *model deformation using the actual auxiliary metric and representation*, not an evaluated massive string vertex. It kills the shortcut “all these marked one-ghost traces vanish by parity”. The check uses one real transverse direction x with h=x²,Qx=λ, gives 7xλ for the left trace, and tests the full graded anticommutator in 213 independent elementary/exterior fixtures, including the charged conjugate sectors. The exact proof above is unrestricted-degree.

## 2. The missing full Wilsonian marked trace

[MSV 1907.10632v2](https://arxiv.org/pdf/1907.10632v2) (4.5–6),(5.3–5.5) use canonical and tilde open Hilbert spaces, with G=X₀ on Ramond sewings. The BPZ-paired antifield contraction is the signed sum over both basis placements with the G insertion, not an ordinary trace of a single canonical R vertex. [Sen 1609.00459](https://arxiv.org/pdf/1609.00459) (3.6),(3.12–14) proves a massive-complement Wilsonian master equation when every appropriate sewing is retained. The quantum master source equation here (Euclidean D369 convention) is

    (S_class,G_loop)+(S_loop,G_class)=ΔG_class

at one rigid ghost and antifield number zero, with G marked by the closed preserved-SUSY gauge parameter. In descending to the mixed relative complex, include the actual CP-paired NS/R ghosts, exceptional and quotient terms (D370 TRACE-INVENTORY), plus ordinary/bulk source partners. Formula (1) is only one pushforward of a known reference chart; it is not the entire right side of this equation.

For rescaled fields [w]=[χ]=1, [λ]=[μ]=3/2, [A]=[F]=2 and [ℓ]=4, the new antifield-linear tree charge has grade 13/2 (rigid ghost omitted). Its flat BV divergence has grade 5/2 since a canonical conjugate field/antifield contraction lowers grade four. On the ordinary centred physical polynomial variables, an odd divergence at that grade has only one weight-one boson and one weight-3/2 fermion. No explicit F is possible, because an F and even the smallest physical fermion cost 7/2. This is a genuine grade restriction on the *analytic local* physical projection in a fixed matched chart, not on a nonpolynomial density or ghosts of other weights. In particular the known Q variations of r and h lie at grade 5/2 and give allowed channels. With no negative ℓ powers, the corresponding explicit loop-charge term at this grade needs a grade-5/2 generator, hence only a constant physical lifted-fermion shift on the ordinary fields; D370 parity excludes that one in its equivariant chart. This does not prove that extra ghosts, the quotient, the corrected source, or the massless continuum realise the same chart.

The concrete elementary disk whose contracted effective G₂ can give χλ or wμ has one closed rigid SUSY mark plus a conjugate open field/antifield pair and two uncontracted physical open fields. The latter carry one ordinary boson and one ordinary fermion. Before the MSV G insertion the canonical open NS/R pictures are −1/−1/2 and tilde R picture −3/2; after G the antifield is canonical, with appropriate ghost branch. The closed gauge parameter is Λ_L ± iΛ_R with Λ_L=(c e^(−φ/2)S)Ybar, Λ_R=Y(cbar e^(−φbar/2)Sbar), Y=c∂ξ e^(−2φ), as in D350 PARAMETER and D370 ANNULUS-CHARGE. Thus the total ghost number is 1+3+1+1=6, with 4 boundary punctures and one interior puncture giving three real moduli; net ghost number is 3. The PCO count is 3 for a canonical NS contracted pair and 2 for a canonical R contracted pair (total picture −5 or −4 after G). Pure mixed CP paths require alternating opposite boundary changes. A neutral spectator χλ can occur on a same-boundary segment, and an uncontracted mixed wμ pair necessarily contains opposite CP orientations. No homogeneous central parity eliminates a correctly matched Qr or Qh channel. No such full disk integration or its vertical/finite corrections is evaluated here.

The weight-two scalar density required on the left of the master identity is then fixed by the complete divergence and quantum charge/transport. Even if that divergence is Q-exact, it need not be zero: the measure and source representative must transform together. For example (2) would be compensated by an appropriate density term proportional to h in the chosen left-trace convention. This should not be set to zero by a standalone classical Ward identity, nor treated as an independent physical slope without its accompanying action and source changes. D370 REGULAR-SOURCE's actual scalar spectator pair is already a matched displacement divergence with zero integrated marked moment; adding another compensating term by hand would double count. The present trace calculation does not identify the remaining finite string coefficients with that spectator sector.

Run check_even_bv.py for exact auxiliary matrices, anticommutator and explicit weight-six model. Remaining physical inputs are the interacting one-ghost effective tree disk (including massive sewing, both RNS/NSR pieces and both BV placements), the corresponding marked finite loop/source contact, and extension to the quantum relative quotient and nonuniform massless regions. No actual complete √g_B correction, new nonzero physical obstruction or anomaly is determined.
