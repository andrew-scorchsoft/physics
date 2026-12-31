# A one-photon test of the two spin terms

31 December 2026 · OpenAI Codex. **Exact in the specified local block.** A first variation of the charged logarithm has two independent singular components. These test both spin coefficients in [D315 §2](../d315/README.md). A regular change of the *charged* basis cannot supply either component. Only linear flux on the uncondensed branch is needed. The neutral variables and external marks still need physical transport.

Use the canonically normalised charged tree Hessian from [POLES §3](../d315/POLES.md). Use its Gaussian **only to generate quadratic-block invariants at positive separation**. At coincidence retain the mixed fields with their exact quartic. No off-shell Hessian of that quartic is inverted.

Take signed triplet source J on axis 3, eight ordered generators λ=(x₀,…,x₃,y₀,…,y₃) and

    h=χ²,   Lᵃ=i x Bᵃ y/2,    Z=χ·L,    R=3Z²−h L²/2.
    v₃=Z/h,     v²=R/h².

Z is a bilinear here. With zero-based indices Bⱼ has entries (j+1,j+2) cyclic in 0,1,2 and (3,j) equal to 1, with skew partners. Bⱼ₊₃ has corresponding entries i and −i. This is a choice of six-axis signs in SWY (A.6–7). The alternating spin identity of [GEOMETRY §3](../d347/GEOMETRY.md) gives R=Z²+(x B(χ) x)(y B(χ) y)/4. SWY (2.16), (2.26) fix the body kinematics and both Yukawa orientations.

## Projection before saturation

Write C for the connected log of the separated Gaussian including the neutral density. Give J and a λ pair one count each. The count-two terms J², Jλ² and λ⁴ in its leading and first subleading parts are

    C₀[2] = J²/h² + 2JZ/h³ + R/h⁴,
    C₁[2] = −2(P₁ J²/h + P₂ JZ/h² + P₃ R/h³).                   (1)

There is also C₁[0]=q h. Expand log[h²/(h²−(J+v)²)] and vary the determinant by 2h(P₁ J²+P₂ J·v+P₃ v²) to obtain (1). For the final weighted answer exponentiate before extracting λ⁸. Additional source tensors or singular vertex functions require separate tests.

Define, with left derivatives, the candidate leading dotted Ward operator

    Dᵢ = J ∂ᵢ + Uᵢ·∂χ/2,     Uᵢ = ∂ᵢ L,   Aᵢ = χ·Uᵢ,   Bᵢ' = L·Uᵢ.

It annihilates χ−L/(2J) for J≠0. The relative coefficient also follows by cancelling J²λ in DᵢC₀[2]. It is polynomial even at J=0. This operator uses a supertranslation frame. One cannot infer that the MSV transformation already acts this way on the string fields.

Using ∂ᵢR=6ZAᵢ−h Bᵢ', the leading Jλ³ cancels identically. The subleading term is

    [J] Dᵢ C₁ |λ³ = −2 h⁻³ { P₂ (h Bᵢ'/2 − 2 Z Aᵢ) + P₃ (6 Z Aᵢ − h Bᵢ') }.       (2)

Higher counts cannot contribute because D increases the count by one half.

Put χ=u e₀ with u>0 and use i=0. Let dₐ denote the coefficient of u⁻⁴ J λ₃λ₄λ₇ in D₀C₁, dᵦ that of u⁻⁴ J λ₃λ₅λ₆ and d𝚌 that of u⁻⁴ J λ₁λ₆λ₇. Then

    dₐ = P₂−3P₃,        dᵦ = −P₂+2P₃,        d𝚌 = −P₃ = dₐ+dᵦ,
    P₃=−dₐ−dᵦ,          P₂=−2dₐ−3dᵦ.                                     (3)

Indeed at u=1, Z=(i/2)(x₁y₂−x₂y₁+x₃y₀−x₀y₃), A₀=−iy₃/2. On the three triples the coefficients of ZA₀ are (1/4,0,1/4) and those of B₀' are (0,1,1). Thus (2) gives all signs. In the notation of [TRANSFER (3–4)](../d347/TRANSFER.md),

    ℒ = 3q − 2P₁ + 4(dₐ−dᵦ),
    c_half/m₂ = ℒ/(12π^(3/2)) + v₂−2v₁+v₀.                              (4)

The second equality needs the protected comparison and integrated exhaustion premises of TRANSFER. In this class the no-source slope can also be read from [λ₇]D₀C₁ at J=0, namely −iu q/2. It is **regular**. Killing only poles cannot determine it. The test for P₁ uses the two-photon disk, or the J²λ part of (1) with its own transport. The one-photon derivation of (3) needs neither.

## Which identity would make both singular coefficients vanish?

At disk order let z be the neutral and ordinary background fields, with the two charged orientations on either side of K(z). If a projected symmetry is tangent to a stationary family z and linearises on the charged columns by regular maps, two charged derivatives of invariance give

    V K = −X_left K − K X_right .

Terms proportional to neutral equations vanish by stationarity. Single charged derivatives vanish at the background by Chan–Paton charge. The on-shell condition concerns the background, leaving the charged fluctuations off shell. The same identity holds after regular stationary elimination of heavy fields. Lift a light vector by y_H=−K_HH⁻¹ K_HL y_L, evaluate the Hessian on the lifts and differentiate. Derivatives of the heavy parts of the lifts pair with zero by the heavy equation. Only projected light changes of basis remain. Thus V log sdet K is a regular supertrace. This uses the entire invertible heavy complement. In the Ramond sector one must implement the small-space projection, or use the full doubled equations, before inferring regularity.

If through *linear* J the induced neutral action is D in the orders entering (2), with no defect normal to the family, both d's vanish. Only first-order preservation of the D3 background is needed. The calculation does not derive the absence of a subleading action V₁ on C₀. For a general action take the singular projections of

    D C₁ = (V C)₁ − V₁ C₀.                                               (5)

This includes any action on fields set to zero only **after** differentiation. For example, a derivative with respect to a D3 gaugino source need not vanish when the background gaugino vanishes. In the full measure the divergence and any quantum variation on external antifields must also be accounted for. A tree congruence of a charged matrix cannot establish a quantum symmetry of the hard projection.

## A failure test on the leading determinant

Use λ_old=(1+ℓ h)λ. The odd measure changes q by −8ℓ. In (1) P₂ and P₃ both shift by −2ℓ, so (3) shifts (dₐ,dᵦ) by (4ℓ,−2ℓ). The total (4) is unchanged. Insisting on dₐ=dᵦ=0 in the new variables while retaining the transformed q gives a spurious −24ℓ in ℒ. A truly independent h-density error survives with coefficient 3. A nonlinear physical-source error can enter the final v's even if all three tests pass.

Run [check_descent.py](check_descent.py) for exact Grassmann products, both projections, the redundant row and full three-column checks. No human specialist review.
