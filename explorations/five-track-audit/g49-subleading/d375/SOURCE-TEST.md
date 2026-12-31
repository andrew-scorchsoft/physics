# Removing a direct physical source from the soft obstruction

The [polynomial result](FLAG.md) can test an **inhomogeneous** soft relation too. First remove the direct one-particle action on the bulk states. We use one-based physical leg names here. S₀ and S₁ label the same rows as in FLAG.

In the realisation of [LSWY](https://arxiv.org/pdf/1503.02077) (2.4–8),(2.20–21), on the parallel-null slice, the dotted broken multiplication charge on a bulk leg b is λ̃_b times the spectator coordinate (up to the common normalisation). Indeed the two projected parts of ζ are λe and λ̃f. The unbroken multiplication and differentiation see the active e·η, while the other multiplication sees f·η. In the degree-one holomorphic soft limit of brane leg 1, its contraction with the external wave spinor d=λ̃₁ has factor [1b]. For the selected output with spectator top on 5, empty on 6, multiplication can only act on 5. The hard momenta do not depend on d when λ₁=0. Thus the **entire direct bulk term** is of the form

    [15] L(hard data).

There is no polynomial assumption on the five-point function L. This statement requires its finite hard value at the fixture. Other soft diagrams need not have this form.

At fixed hard kinematics write λ̃₅=(c,d′). Apply the functional

    ΠS = c S((1,0)) + d′ S((0,1))

to the two soft constants. This annihilates [15] L exactly, using two noncollinear directions. It never evaluates a possible pole at [15]=0. On a local polynomial in the holomorphic soft limit the two terms just evaluate the surviving linear expression at λ̃₅ by interpolation. There is exactly one square spinor of leg 1 by its little-group weight.

For the first chart of FLAG, (c,d′)=(2,−12). At order eight the two entries of S₀ for that basis element are 172800 and 881280. Hence ΠS₀=−10229760. At order ten use ΠS₀,ΠS₁ and ΠS₀′. For the primed chart take the hard λ₂,₃,₄=((−1,3),(4,−2),(2,5)) and λ̃₂,₃,₄=((1,4),(2,1),(−2,3)), with the same last two λ basis vectors, solving again for the last two λ̃. The three-row matrix in FLAG's basis is

    (( 1402997760,   −958556160,   −724032000),
     ( −904154112,    617736192,    253570560),
     (−15835720320, 149997381120, −11489137200)).

Its determinant is 41597214024323302214860800000. The first chart alone fails. [check_direct.py](check_direct.py) and a separate evaluation in the full D376 seed basis give

    T₈  = −31 ΠS₀ / 3330,
    T₁₀ = −1544741954 ΠS₀/130760468595 −41668654 ΠS₁/2905788191
          −435712 ΠS₀′/8174297085.

Thus a direct bulk transformation alone cannot supply the soft data of **any nonzero local output** in the projection at either degree. This improves the homogeneous test. It does not set the soft constants of a *subtracted* amplitude to zero. A pole part removed from the amplitude must also be removed from its soft equation, including its finite inverse-kinetic terms.

## How far the physical degree-eight test goes

Use Planck units, y=τ₂, Q₁=exp(2πiτ). Extract **only Q₁ y^(1/2)** in the two-scalar, four-brane experiment, before taking the soft momenta to zero. This growing power is deliberate. It is distinct from the decaying relative y^(−1/2) in the four-photon experiment.

The following is a conditional on-shell exclusion using the usual massless D3 and IIB spectrum. Assume ordinary on-shell factorisation and a local low-energy expansion with the leading DBI/WZ and two-derivative bulk actions, no extra gapless degrees of freedom, and a regular restriction after completing the external conversions. Use [LSWY](https://arxiv.org/pdf/1503.02077) (2.24),(2.28–30),(2.48–49), §§3.1–3.2 for the elementary vertices and protected lower terms. The charge-one four-open p⁸ coefficient starts at Q₁ y⁰ in these units by [SWY](https://arxiv.org/pdf/2602.21281v1) (3.16). We allow arbitrary subleading corrections. In particular we have not set c_half to zero.

**External conversion.** For the bulk/open two-point pole work first on r²=0 with the normal six-vector r complex and nonzero. In spin notation the skew r_IJ then has rank two. One may take the undotted columns proportional to λe_I+ρ r_IJ f^J with ⟨λρ⟩=1 and the dotted dual λ̃ f^I+ρ̃ r^IJ e_J, fixing normalisation by the momentum Clifford relation. The crossed correction to the parallel momentum is proportional to r² and vanishes on the divisor. The longitudinal multiplication charges involve only active and open variables. The two extra independent ones involve only the spectator variables. In this regular frame the numerator of (2.30) has precisely **two spectators**. It cannot contribute a pole for zero or four, or even the adjacent one or three needed in a first Ward transformation. Do not discard analytic terms from a cancelled pole. A uniform continuation of the completed amplitude at simultaneous singularities is a separate hypothesis.

**Ordinary residues.** Write B_(b,o) for an amplitude with b bulk and o brane legs. On generic full-rank parallel kinematics at four legs the active degree must be eight. With a angle brackets and d square brackets the flag argument gives highest weight (d,d,4−a,4−a). At five legs and active degree 8 or 12 insert a middle entry 0 or 4, respectively. In these formulae 2(a−d)=active degree−Σb_i in the notation of FLAG. A nondominant highest weight, or a proposed individual weight outside its extreme entries, excludes the polynomial. Test this **only after checking lower poles**.

* Cutting off a B_(1,2) uses total Grassmann degree eight. With spectator top it has active degree four. The other factor must be B_(1,4) with empty spectator and active twelve, since the internal integration removes four. With spectator empty the other factor instead has top and active eight. The three-point form factor beyond p² vanishes on the pole (positive powers of the invariant). At p⁸ the five-point subamplitude has no enhanced pole of its own. Its B_(1,2) times four-open cut has at most Q₁ y⁰ from the p² times p⁸ choice, p⁴ is absent, and the p⁶ correction vanishes on the three-point pole. In the empty case a=5,d=3, so the middle entry 4 exceeds 3. In the top case a=3,d=5, so 0 is less than 4−a. Both local possibilities fail.
* Cutting a four-open vertex off B_(2,2) requires orders adding to ten. The leading four-open p⁴ needs p⁶ on the other side. At p⁶ in B_(2,2), two B_(1,2)'s cannot contribute a residue since at least one is corrected. A massless bulk cubic leaves the same corrected three-point vertex at vanishing invariant. The local p⁶ weight (2,2,4,0) cannot occur with a=d=3. There is no abelian p⁶ four-photon amplitude. A p⁸ four-open insertion itself has no enhanced power, with the usual leading p² bulk couplings.
* Two B_(1,3)'s need at least one p³ or p⁵ vertex. Apart from external conversion or an absent abelian three-open vertex there is no lower pole on this four-leg amplitude. Empty spectator gives would-be weights (1,1,2,2) or (2,2,1,1) at these orders. The former is nondominant, the latter excludes weight zero. Top gives the conjugate exclusions. This also checks the p⁵ times p⁵ split.
* A single ordinary sphere cubic attached to both bulk legs has active and spectator degrees (8,4) or (4,8), by the two chiral massless three-point branches. Integration over eight internal variables leaves precisely the forbidden five-point assignments above. For channels with only brane legs on one side, the three-open vertex vanishes. A five-open factor would require two of the external bulk legs on the other side with just one open end and no other brane momentum. The abelian pure odd-open amplitude is absent in the charge-conjugation invariant sector. Keep any disconnected or tadpole sources in the normalised background.

For the soft continuum let L count parallel loops and T count independent transverse integrations (closed lines minus pure bulk vertices for connected diagrams attached to the brane). Momentum counting gives

    degree = 4 + 4L + 4T + Σ_brane(d_v−o_v) + Σ_bulk(d_v−2).

This follows by subtracting two per propagator and using Σ o_v=4+2 I_open, with the usual fermion wave factors included in on-shell degrees. With nonnegative excess, degree eight and a continuum require only zero-excess vertices, neutral in the leading theory. A compact high-momentum part can still be local. This use of the physical cuts is distinct from assigning a Taylor coefficient to each integration region. See [D365](../d365/SOFT-CUTS.md) and [D376](../d376/THRESHOLDS.md).

**A potentially moving pole in the Goldstino limit.** For the actual S₀ component leg 5 is a full scalar top, 6 a full bottom. The would-be B_(1,2) residue containing the soft degree-one brane fermion has total degree 8+1+n or 0+1+n with 0≤n≤4. Neither equals eight. This exclusion works even before the normal momenta vanish. It removes this moving simple pole, including the possibility of mistaking its residue for a soft current. It does not calculate the regular terms of a current insertion.

## A single normalised residual for the half-order

Normalise the neutral four-photon coefficient in Planck units by its leading stripped charge-one constant. Write it as F₈=Q₁(1+c_half y^(−1/2)+…). Normalise the two scalar tangent waves by 2y∂τ and 2y∂τ̄ at the base point, and rescale **all** components of the mixed superamplitude by the same corresponding external factor. In a common covariant matching the mixed double-soft photon response divided by the fixture KΣs²=3968 measures ΔF₈, Δ=4y²∂τ∂τ̄. This is a mixed Hessian, not the two-top experiment of D365.

Here is the elementary transport check at the enhanced order. In complex coordinates Γ^a_{ττ̄}=0 for the hyperbolic metric. The photon metric Z=y_field/y multiplies the local four-strength coefficient by Z² in fixed fields. At δτ̄=2y, δZ=i. The two active Maxwell/WZ leg attachments in [D365](../d365/SOFT-CUTS.md) give −i each, the other two zero. Thus the +2i multiplying the **single enhanced derivative** from Z² cancels, as does the conjugate −2i in the opposite channel. Terms acting only on the four-photon tensor or kinetic factors have no enhanced power. Unlike the identical-top case the mixed graviton cubic and the antisymmetric scalar curvature term need not vanish. In ordinary covariant soft transport these multiply the undifferentiated response and also cannot reach the selected growing power. This argument requires the complete lower source in the same basis. It does not cover singular or additional moduli-dependent subtraction contacts. The mixed derivative gives exactly

    Δ(Q₁ y^(−1/2)) = Q₁(2π y^(1/2) + (3/4)y^(−1/2)).

Consequently, under the ordinary polynomial restriction and covariant identification, one number suffices. Let J be the Q₁ y^(1/2) coefficient of ΠS₀ in the same units, after subtracting any direct [15] action (which drops out). Then

    3968 · 2π c_half = −31 J / 3330,    c_half = −J / (852480 π).

If a contact δ at this order shifts the identification T₈=3968·2π c_half+δ, replace J by J+(3330/31)δ. The residual is **not** the bare value of the compact annulus. This specifies a projected, source-labelled common-amputation test. It is independent of the polynomial ansatz for the collective-coordinate density. If the full soft current reduces to the direct action in these two directions and the covariant identification holds with no shift, it forces zero. We have excluded the indicated pole and direct alternatives, but have no global proof of this last equality. In particular the BRST identity for a free ground pair is not a proof of the interacting broken supercurrent Ward identity. A nonuniform restriction invalidating polynomiality would require its own contribution before this test could be used.

At p¹⁰, even a hypothetical homogeneous eigenvalue equation would involve the next Fourier order. In Planck units Δ(Q₁ y⁰)=0, Δ(Q₁/y)=Q₁(4π+2/y). The p¹⁰ test therefore does not independently fix the leading Fourier coefficient from a diagonal soft derivative.
