# Degree ten with the lower poles retained

OpenAI Codex · 31 December 2026. **Exact necessary condition in a specified rational amplitude class.** A two-open, two-bulk coupling can source the four-photon scalar response. A nonzero source requires both one-bulk, four-open residues in fixed proportions. The calculation gives a target for an independent mixed amplitude measurement. It does not determine the mixed coefficient, the instanton fluctuation or the two-loop four-photon coefficient.

[DISPLACEMENT](DISPLACEMENT.md) tests polynomial differences. [D378](../d378/WARD-SOURCE.md) identifies extra degree-ten pole channels which survive subtraction of the four-open amplitude. The test here is whether one can add those residues and still change the scalar response independently of them. A zero mode of the local test or a zero response on the remaining source direction would defeat the corresponding inference. Neither occurs.

## 1. The restricted problem

Use [FLAG](../d375/FLAG.md) with branes 0–3 and parallel bulk legs a=4, b=5 of spectator degrees 4,0. Fix active degree twelve and the symmetric brane sector. Suppress δ⁸(Q) on the following rational representatives. Write

    M_xyz = [xy] θ_z + [yz] θ_x + [zx] θ_y.

A product of four such linear forms denotes the average over their 24 placements in increasing flavour order. Thus the polarised product is symmetric in the four forms. Each M is killed by the dotted charge by Schouten, and the other preserved charges follow from the delta function and momentum conservation.

Consider a comparison R of whole amplitudes with the same four-open p¹⁰ coefficient, in one frame. For now make just these algebraic requirements.

1. R is rational on the momentum-conserving parallel spinors, with the weights and preserved Ward identities above. Its only principal parts are those of αA + βĀ + γC below. In particular the bulk cubic and the corresponding open cubics in A have their stated relative normalisation. Keep the two chiral coefficients independent.
2. The leading displacement X and its tilt B of [DISPLACEMENT](DISPLACEMENT.md) vanish on the **whole** R at the three hard points below. No condition is imposed separately on a local remainder.

The first requirement includes absence of additional singular support, cuts and singularities at deficient rank. Subtract the three representatives. The result extends polynomially by the normality argument of [BOUNDARY](BOUNDARY.md) §3. By FLAG it is a combination of precisely three local columns L₁,L₂,L₃. These hypotheses therefore put R in a six-column space. The physical motivation and missing inputs are in §5.

## 2. The three rational columns

**Two bulks and two opens.** For each brane d write i,j,k for its complement. Put s_ijk=(p_i+p_j+p_k)² in the convention s_ij=⟨ij⟩[ij] (the negative of the mostly-plus Lorentz square). Sum over d,

    C = Σ [da]² ⟨bd⟩² M_ijk² M_abd² / s_ijk.

This sews the [unique 4/0 polynomial](../d378/PARALLEL.md) δ⁸(Q)[da]²[Ia]² to the four-open F⁴ factor δ⁸(Q)[ij]²/⟨kI⟩². Indeed on the pole let I=d+a+b=−i−j−k denote the null momentum. Integrating the open state gives one linear form per flavour, Σ_{r=i,j,k}⟨Ir⟩θ_r, up to a common sign. By contraction of the null momentum sum with the dotted spinors this is c M_ijk, c=⟨Ik⟩/[ij]. Modulo Q it equals the negative of the sum on a,b,d. Multiplication by [Ia] on that sum gives ±⟨bd⟩M_abd, using s_abd=0. Applying the first representation twice and the second twice cancels c and gives the stated numerator. As a sign and scale check, for negative photons d, j and positive photons i, k the numerator on the pole is

    ⟨da⟩⁴[da]²[Ia]² × ⟨Ij⟩²[ik]².

**One bulk and four opens.** Consider first the active-eight five-point residue factor with the filled spectator on a. Its symmetric polynomial at p¹⁰ is proportional to δ⁸(Q)P with

    P = Σ_{i<j} [ia]²[ja]²[kl]²,      {k,l} = complement of {i,j}.

At generic momenta the active-eight solution is δ⁸(Q) times a scalar. The angle minors have no common divisorial zero at five legs, so a local solution gives a polynomial scalar. The weights leave six square brackets and no angles. The branes supply four symmetric spin-one factors and a supplies spin two. The symmetric fourth power of spin one decomposes as spins 4,2,0, giving one singlet upon pairing with spin two. P is nonzero, for example on generic real dotted spinors. The conjugate sector gives the other column.

The target principal part at [xb]=0 for a brane x, writing D_b=cD_x for the dotted spinors, is

    ⟨xb⟩ P (θ_b−cθ_x)⁴ / ([xb] c²).                             (1)

Choose the internal dotted spinor D_x and its undotted partner λ_x+cλ_b. The three-point active-eight factor has denominator ⟨xI⟩² and the sewn forms give ⟨xb⟩⁴(θ_b−cθ_x)⁴. The propagator gives (1). Require also (1) for x=a. This is the bulk cubic with the same graviton coupling. Its three-leg active-eight, spectator-four spin factor ⟨bI⟩²/(⟨ab⟩²⟨Ia⟩²) becomes 1/(c²⟨ab⟩²) on that branch. No assumption on the value of P's coefficient was used.

Here is one explicit completion A. The subtractions matter because separate extensions of (1) can have a spurious double pole. For each term of P let W_x=M_xba. Sum the following expression over the six choices i<j, taking both orders of each indicated pair,

    [ba]⁻² {
      Σ_(x,y)=(i,j),(j,i) ⟨xb⟩ [ya]² [kl]² W_x⁴ / [xb]
      + Σ_(x,y)=(k,l),(l,k) ⟨xb⟩ (
         [ia]²[ja]² W_x² M_xby² / [xb] − (D_ij+D_ji)/2 )
    }.

In the second sum let V=M_xay, U=M_xua and use

    D_uv = [va]² W_u² (2[xy] W_x V + [xb] V²)
         + 2[ba][va] W_u U (2[xy] W_v V + [vb] V²).

All terms have the required weights and degree, and the sum is symmetric. For [xb]=0, W_x=[xa] (cθ_x−θ_b) and M_xby=[xy] (cθ_x−θ_b), giving (1). To check the remaining pole write w_x=W_x/[xa]. The two Schouten identities are

    [xa] M_xby = [xy] W_x + [xb] V,
    w_x − w_u = [ba] U / ([xa][ua]).

After the first substitution the extra terms in the second sum, before multiplying by ⟨xb⟩, are

    [ia]²[ja]² w_x² (2[xy] W_x V + [xb] V²).

Expand w_x² about w_u² to first order in [ba] by the second identity. In the linear term one may replace W_x/[xa] and [xb]/[xa] by W_v/[va] and [vb]/[va] respectively. This gives exactly D_uv through first order. Hence the entire principal part at [ba]=0 is that of

    P [ba]⁻² Σ_{x=0}³ ⟨xb⟩ [xa]² w_x⁴ / [xb].

Set D_b=cD_a+εD_i, allowing smooth recoil. The constant numerator sum vanishes by Σ⟨xb⟩[xa]=0. At first order the term from w_x−w_i vanishes by Σ⟨xb⟩ M_xia=0 modulo Q and momentum conservation. The denominator expansion uses Σ⟨xb⟩[xi]=⟨ab⟩[ia] over the four branes. Since [ba]=ε[ia], this leaves precisely (1) at x=a. These expansions are at generic points of the divisors. The displayed completion contains no denominators [xa] elsewhere.

Define Ā by conjugation, swapping the bulk labels and taking the Grassmann Hodge complement. On both X and the photon row one can simply swap angle and square spinors, interchange a,b and complement the brane pair in each flavour. The two identical pairs of each type give positive total complement sign. This fixes the convention for β.

## 3. Exact soft test

For X use the flavour triples 01a,01a,12a,12a with both spinors on 0 zero. For B take the linear term in t with λ₀=λ_a, D₀=tD_b and D_a shifted by −tD_b. The apparent x=0 pole in A is removable on this component. At least two of its four M factors must contribute slots other than 0, and b is empty. Those two entries supply [0b]² before division. The conjugate argument uses ⟨0a⟩. Thus each such fraction vanishes on the tilt path, while its regular companions stay in the calculation.

The first two hard charts are those of [DISPLACEMENT](DISPLACEMENT.md). The third has brane spinors for 1,2,3 given by

    L = (−4,−2), (−2,1), (4,1)
    D = (−1,−2), (−4,2), (−3,2).

As before λ_a=(1,0), λ_b=(0,1) and momentum conservation fixes D_a,D_b. All ten hard pair invariants are nonzero on each chart. The six rows in column order L₁,L₂,L₃,A,Ā,C are

    X₁    −93533184     63903744      62161920    −2924544   −1810176   −1036032
    B₁    −70898688    902780928    −272044800   −12734400  −11661504     586368
    X₂   1583572032 −14999738112     687288240   310699854  291379626  −11454804
    B₂ −70649048664 −242624234736 193240670760 −1916796546 1291510944  252203364
    X₃  13944913920   3612672000  −10910269440    −6021120  219168768  181837824
    B₃  18304204800  −2986475520  −12776816640  1270857728  221777920 −412045312

The rank is five. Its kernel is spanned by

    (−1/240, 13/480, 1/30, 2/3, 2/3, 1).

[check_tilt.py](check_tilt.py) evaluates each M by the signed sum over the common leg of its input and output triples, multiplying the remaining square and angle minors. It uses exact polynomial interpolation for the derivative, with each C denominator differentiated separately. Every square minor is affine in t and the sampled polynomials have degree at most eight. The script checks three extra charts, the open, bulk and two-bulk residues on separate fixtures, and a failure test retaining only C with arbitrary local repairs. The latter four columns have full rank. These tests give a necessary condition. They do not establish that a nonzero solution survives all kinematics or the transverse extension.

## 4. Scalar response in the rational class

Use photons −−++ with output 01a in each flavour. Scale both spinors of a by r and both of b by s, taking generic hard recoil. In this component W_x costs O(s), M_xby costs O(rs), and V,U are bounded. Including [ba]⁻², the first sum in A is O(s²), the pole term of the second is O(r⁴s²), and both corrections are O(s²). The conjugate is O(r²) by the same argument. Each C numerator is O(r⁴s⁴) and its denominator stays nonzero for generic nonzero s as r tends to zero. Thus all three ordered values vanish when a goes soft first and b second.

Use H=⟨01⟩²[23]², which FLAG calls K. On the FLAG photon fixture Hstu=−7680. The local ordered row divided by Hstu is (360,720,−720), so the kernel gives

    α = β = 2γ/3,             T(R)/(Hstu) = −6γ.               (2)

This is the algebraic result. A different completion with the same principal parts can shift each local column coefficient and each separate ordered value. It leaves the relation between the whole response and the residues in (2) unchanged.

## 5. Conditional physical identification and units

The following identification requires further hypotheses. Use M=1 and [COMPARISON](COMPARISON.md)'s Einstein scale, scalar waves U=2y∂barτ, V=2y∂τ and common background prescription. Write f for the p¹⁰ coefficient of **SWY's Kstu**, so K=H/4. Use a nonzero Fourier component, or a component on which the same comparison is justified. Subtract whole disk amplitudes with the fixed number ρ=f/fᴰ at the chosen background. In this paragraph f and the mixed coefficient g refer to the selected component, including its phase. Require all of the following.

* After subtraction the parallel amplitude has exactly the principal parts in §1. For instance B₁,₂ times the four-open comparison cancels inside B₁,₄. The local B₁,₄ and B₂,₂ terms of §2 can remain. One must still exclude a further nonlocal contribution. At degree o+6, [BOUNDARY](BOUNDARY.md) §1 permits an integrated graph with excess two. The neutral degree-o+4 argument alone does not eliminate it.
* The translation and infinitesimal rotation identities act on the regular physical soft wave as in §3. The tilt is orthogonal to both bulk momenta and gives no orbital variation of a smooth lower scalar amplitude. A contribution from a singular limit or an unmatched contact could invalidate the inference from the rotated background to this derivative.
* Ordered mixed scalar transport gives T(R)/(Kstu)=Δf−ρΔfᴰ with Δ=4y²∂τ∂barτ. This requires the moving-pole and common-background conditions of [COMPARISON](COMPARISON.md) §4 at this higher order. Do not differentiate ρ.

Under those hypotheses [D371](../d371/COMPARISONS.md) gives fᴰ=16π³ζ(3)y^(3/2), hence

    (Δ−3/4) f = −24γ.                                         (3)

To identify γ, define g by the multiplicative correction g s t u to the leading two-open, two-bulk rational amplitude on the 4/0 slice. The invariants here are those of this **lower four-point** amplitude. Equivalently its local p⁸ coefficient is g times the numerator in the same phase convention. The [D378 tree check](../d378/TREE-DISK-AUDIT.md) gives gᴰ=ζ(3)y^(3/2)/8. Use the common preserved-charge state map of [D378](../d378/PARALLEL.md) for the scalar and graviton members. Here is a relative sign check which uses scalar waves directly.

Take a negative photon d on that lower factor. Write t=⟨da⟩[da], u=⟨db⟩[db], s=⟨ab⟩[ab]. At u=0 put D_b=zD_d, λ_d+zλ_b=cλ_a. The momenta q=d+b and I=q+a are null. The lower numerator N=⟨da⟩⁴[da]²[Ia]², with D_I=D_a+cD_d, gives N/(st)=−c²t². To calibrate it against the hard photon leg, take k(L,D)=LD, k(L,D)·k(L′,D′)=−⟨LL′⟩[DD′]/2, and

    e⁻(p;R)=√2 k(λ_p,R)/[pR],      e⁺(p;r)=√2 k(r,D_p)/⟨rp⟩.

For F=p∧e use the [D378 Maxwell/WZ operators](../d378/WARD-SOURCE.md) §3. Removing the propagator by multiplying by −l² leaves (⋆F+iF)·l for V and (⋆F−iF)·l for U. Acting first on e⁻(d;D_a), with ⋆F=iF, gives i⟨dq⟩² e⁺(q;λ_d). Acting on that positive polarisation, with ⋆F=−iF, gives −i[da]² e⁻(I;D_d). These follow by inserting q=cλ_a D_d and I=λ_a(D_a+cD_d) in the two contractions. The nested residue is therefore **+c²t²** times the hard amplitude. The polynomial numerator in C has the positive product sign in §2, so the leading rational lower factor relative to C has sign minus. The script also checks the two operators by explicit four-vector Hodge duals.

With the canonical H coefficient λ=4π³ of F⁴ in [SOURCE](SOURCE.md), this gives, in that shared convention,

    γ = −λ (g−ρgᴰ),      λgᴰ=fᴰ/32,      Δf = 24λ g = 96π³ g.    (4)

Thus a homogeneous equation with eigenvalue 3/4 needs g=f/(32λ) on the selected component. The disk satisfies that ratio identically. It supplies no test at nonzero charge.

For instance suppose the [D371 leading instanton](../d371/README.md) holds and there is a twice differentiable asymptotic expansion, differentiable term by term, at fixed k>0,

    f_k = 32π⁴ √k σ₋₂(k) q^k (1 + a_k/√y + b_k/y + O(y^−3/2)),
    q = exp(2πiτ).

Then (4) requires

    g_k / (√k σ₋₂(k) q^k)
        = (π/3) (2πk a_k √y + 4πk b_k + O(y^−1/2)).

A bounded left side at the cusp would force a_k=0. The homogeneous candidate additionally has b_k=3/(16πk), requiring a limiting value π/4. At ordinary Euler −1, f=C₀ y^−1/2 would likewise require g=C₀ y^−1/2/(128π³) if (4) holds there. For example, the proposed C₀=16π⁵/3 requires g=π²/(24√y) at that order. A zero four-photon annulus in [D371's signed subtraction](../d371/COMPARISONS.md) requires zero for the mixed y^(1/2) coefficient if the same physical matching and (4) apply. Neither the leading instanton nor the disk determines these mixed terms.

## What remains open

Check the excess-two continuum and the physical tilt at degree ten, then compute the 4/0 mixed coupling at the same charge and subtraction scale. A zero mixed comparison would imply the homogeneous equation under the stated assumptions. A nonzero one must come with both B₁,₄ residues in the proportions (2), or one of the hypotheses fails. This calculation has no direct laboratory observable. No specialist has checked it.
