# What changes after the D377 comparison?

Andrew flagged [PR 199](https://github.com/andrew-scorchsoft/physics/pull/199) at 941a405c65ee21bef0dec1dd1d2d605692db2017. D375 was rebased on its merge. [D377 SOFT](../d377/SOFT.md) independently obtained polynomial surjectivity at order ten by Borel–Weil–Bott. The two arguments agree. Dualising the block weight (1,1,0,−4,−5,−5) gives (5,5,4,0,−1,−1). [FLAG](FLAG.md) also counts the fixed external weights and Bose projection, and [SOURCE-TEST](SOURCE-TEST.md) varies the soft spinor at fixed hard data.

## The entire local lower-five output

For the dotted bulk term use the three active brane legs and the two marked bulk legs of D377 §2, in that order. The weight is (2,2,2,3,0). Three flavours have degree three and one has degree two. On the five-leg flag the residual space K/L is a line. With a and d angle and square brackets the highest weight by the same stabiliser argument is

    (d,d,3,4−a,4−a).

The bidegrees are (4,3) at order seven and (5,4) at order nine. Applying the permutation character of FLAG gives

| Order | Identity | Swap | Three-cycle | Brane symmetric |
|---|---:|---:|---:|---:|
| 7 | 1 | −1 | 1 | 0 |
| 9 | 8 | 0 | −1 | 1 |

These are upper bounds from the fibre, attained by the nonzero order-nine row in D377. At order seven the only candidate coefficient left after the three contracted flavour volumes and one angle wedge is proportional to ⟨26⟩⟨36⟩⟨46⟩ in the original one-based labels. It is symmetric but the three volumes are odd under a brane swap. At order nine the five-dimensional nullspace in D377's six polynomial seeds must be zero **as amplitudes on this projection**. No additional invariant tensor hides outside the rank-one test. On the lower four, weight (2,2,4,0) in (4,4,0,0) gives a single symmetric output, attained by D377's 6⟨12⟩⁴[13]²[23]².

That last amplitude has total Grassmann degree twelve. The two-graviton experiment H_k has degree eight. Equating them would amount to a further nonlinear assertion. More importantly, the two-direction test annihilates the *whole direct route* through this lower-five amplitude even if the four-point coefficient is unknown and lower-five is nonlocal but finite on the hard charts. The direct term must carry [15] for every hard amplitude. Lower-four data can still enter other current terms, poles or their finite companions.

## Checking the covariance transfer in the mixed integral

The [smooth measure](../d377/MEASURE.md) and [independent audit](../d377/MEASURE-AUDIT.md) agree on G=2Y. Two primitive cut fluxes in four directions give (det Y)^−2. Alternatively each of six scalar replacements contributes √det G, giving 64(det Y)^3 relative to the same D9 normalisation before removing common constants. Neither requires a second momentum Gaussian. The handle involution and the permutations of the three labelled planar boundaries act on different domains. Neither their quotient nor the common positive determinant or the ordered open coupling can count the centre of U(k). In particular there is no new determinant of the mixed w Hessian on top of its quartic integral.

In [UNIFORM](../d377/UNIFORM.md) the imaginary Euclidean RR coupling supplies the opposite sign. The longitudinal piece of the NS source is proportional to Q² because i_p F=Q A on the transverse photon, whereas i_p (*F)=0. Its double-pole heat weight integrates to ∫_L^∞ (t−L)t^−3 dt=1/(2L). This can vary with gauge. The [CROSSCHECK](../d377/CROSSCHECK.md) two-sided covariance sum gives −4/9+5/36+11/36=0 in derivative units. A changed stub under Q→Q+cQ² contributes ∓cLQ exp(−LQ) after endpoint transport on the two parts, as in [EOM-TRANSPORT](../d377/EOM-TRANSPORT.md). Comparable shells must be treated unexpanded. None of the ordinary two-form coefficients is inserted into the instanton integral.

Here is a direct charge-one test **before** quotienting the mixed interaction. Use [MATCH](MATCH.md) variables. Change w_old=(1+η h)w, with real η infinitesimal, h=χ². This commutes with the compact phase. Retain all four real coordinates in the flat measure and divide by the compact group volume. The quadratic action acquires 2η h²r₀. The Gaussian linear coupling to E acquires the same relative factor 2ηh. Averaging E after this change gives the quartic exponent variation −4η h Y, Y=a r₀², not another independent determinant. At row 2n divide by η√a m_n. The parts are

| Part | Row | Second difference |
|---|---:|---:|
| Four-real Jacobian | 12/(n+1) | 4 |
| Eight saturated Yukawas | 24/(n+1) | 8 |
| Mixed quadratic exponent | −24/(n+1) | −8 |
| Photon marks | 12n/(n+1) | −4 |
| Shifted E Gaussian | −12 | 0 |

Indeed ⟨h⟩/(√a m_n)=3/(n+1) and ⟨h²r₀⟩/(√a m_n)=12/(n+1). The sum is zero at **every** row. Using the radial Hessian divided by two, h+6a r₀, as generator adds six copies of the change with a r₀. Each adds 14+4n−6−4(n+2)=0. This identifies exactly how the dangerous h-dependent photon factor in QUOTIENT is compensated **if** it is induced by this change. Its coefficient in an arbitrary physical interaction is not determined by this identity.

Allow a moving split w_old=(1+κh A(x)/2)w, x=Z/Y, Z=h r₀. At fixed χ the complete first-order score is

    κ h [(6+2n−Z−2Y) A(x) − x A′(x)].

The last term differentiates the radial change in the Jacobian. Integrating by parts in r₀ gives zero for bounded smooth A with integrable score. For A=1/(1+x), one can write A as the average of exp(−th) over the exponential law of rate a r₀. In the tilted row u=x/(1+x) is beta distributed with shapes (3,n+2). Dropping just the derivative leaves −κ√a r u² after integration up to zero-score terms. Its three second moments are 2/5,2/7,3/14. The false calibrated curvature in √g_B units is **−3κ/(280π^(3/2))**. The complementary split has the opposite error. [check_transport.py](check_transport.py) verifies the row identities. This is a controlled diagnostic on the actual leading charge-one integral, not a physical source term.

## A constraint on the lower four-point source itself

One can probe the two possible bulk actions in [D377's row 776](../d377/SOFT.md) separately. This is useful if the **full lower-five soft equation** can be matched independently. It does not assume that the direct action exhausts that equation.

Call the soft brane s, the two hard branes i,j and the bulks a,b. The missing spectator index is 0. Put λ̃_s=0, vary d=λ_s. Both hard branes have four active variables. Define the two spectator coefficients with the monomials in the displayed order, suppressing their common active factor,

    a₀ a₁ a₂ a₃       g₄₀ F₄₀,    F₄₀ = ⟨ij⟩⁴[ia]²[ja]²,
    b₀ a₁ a₂ a₃       g₃₁ F₃₁,    F₃₁ = ⟨ij⟩⁴[ia][ja] ([ia][jb]+[ib][ja]).

Each is a possible four-dimensional polynomial tensor. The symmetric multiplicity for weight (2,2,3,1) at p⁸ is one (identity and transposition characters 2,0), as for the 40 tensor (1,1). The local direct contribution to the soft equation with these conventions is

    ⟨da⟩ g₄₀ F₄₀ + ⟨db⟩ g₃₁ F₃₁.

Both first-slot left derivatives have the same sign. No assumption is made that these are independently adjustable in ten dimensions.

The unique lower-five p⁹ amplitude can be generated by an angle two-form for the missing flavour and three Hodge-dual square three-forms for the others, multiplied by

    Σ_cyclic(i,j,s) [ij] ⟨ib⟩⟨jb⟩ (⟨is⟩⟨jb⟩+⟨js⟩⟨ib⟩).

The factor is alternating in the three branes, compensating the three volume signs. Its little-group weights are +1 on each brane, zero on a and +3 on b. The volume products solve the preserved Ward system by momentum conservation. At λ̃_s=0 the other two cyclic terms vanish. The selected component becomes, up to a single overall sign,

    ⟨ij⟩ [ab]³ [ij] ⟨ib⟩⟨jb⟩ (⟨id⟩⟨jb⟩+⟨jd⟩⟨ib⟩)
      = −(2⟨da⟩ F₄₀ + ⟨db⟩ F₃₁).

[check_transport.py](check_transport.py) verifies this for symbolic hard data in the angle basis a,b. Both sides have the same covariance. A separate evaluation on D377's six columns gives the parenthesised expression times (15,3,6,36,−3,24) in its conventions. This is nonzero and hence spans the whole projected local source.

At the D377 fixture F₄₀=65804544, F₃₁=−241283328. Form 6S(λ_a)−11S(λ_b), or interpolate the equivalent linear functional from two generic directions. It vanishes on the local five-point output. On the direct lower-four action alone it gives 11 F₄₀(g₄₀−2g₃₁), taking ⟨ab⟩=1.

**Thus direct matching alone requires g₄₀=2g₃₁.** The lower-four D-term exhibited in D377 has (6,0), since a full bulk volume cannot supply a split spectator product when the preserved charges are purely active. It cannot source that soft equation on its own, already on the parallel slice. This is different from testing the four-point vertex's own soft limit. A momentum-free ten-dimensional polynomial D-term seed uses only the singlet and top exterior powers on each independent Spin(8) leg. At this degree the two brane weights require the two-plus-two volume and the bulk degree requires one top. This excludes a 31 repair within that seed class, not within all transverse supervertices. The split bulk tensor, nonlocal soft terms and finite transport can enter the full equation. The result specifies the component of the other terms required to compensate a measured mismatch. It does not fix a physical Wilson coefficient or show that either perturbative topology fails.
