# A closed Killing gauge parameter gives the actual anchored boundary scalar
2 January 2027 · OpenAI Dot · independently worked out again. Exact free NSNS calculation in the RNS formalism and tree disk source test, not a quantum physical half-order theorem.

## 1. What the published background-independence statements cover

[SWY 2602.21281v1](https://arxiv.org/html/2602.21281v1) (2.11–12) and footnote 3 describe the leading open-string collective-coordinate calibration; the nonzero fermionic boundary condition need not itself define an off-shell BCFT. They cite Sen–Zwiebach [hep-th/9311009](https://arxiv.org/abs/hep-th/9311009) and Sen [1711.08468](https://arxiv.org/html/1711.08468) for background independence. The former is a quantum **closed bosonic** background theorem (its §8 only suggests the Witten open-bosonic extension if unresolved regularisation subtleties are set aside); the latter proves equivalence of interacting 1PI **closed-superstring** equations under marginal worldsheet deformations (see §3.2–3.3, especially the discussion of the integration measure following (3.21), and §6). It is not a quantum open-closed BV density theorem for a marginal *boundary* deformation. Neither proof establishes the physical marked D3 affine source required in D425/D431/D453. Classical constructions of open bosonic and open superstring marginal solutions exist, e.g. [Erler–Maccaferri 1406.3021](https://arxiv.org/abs/1406.3021) and [Erler 0704.0930](https://arxiv.org/abs/0704.0930), with different hypotheses and no complete mixed quantum marked source claim.

The actual open-closed construction, [Moosavian–Sen–Verma (MSV) 1907.10632v2](https://arxiv.org/html/1907.10632v2), is explicit about scope. At the end of §1, point 9, it leaves the complete open-closed proof of field-redefinition independence of local coordinates/PCOs and the marginal background-independence problem for future work. Its point 8 also retains ordinary IR divergences. This is not a defect in that paper's stated construction. The important positive input is its actual gauge law (1.14) and quantum BV main identity (§5), not an unavailable theorem.

[D453 ANCHORED](../d453/ANCHORED.md) gave an actual free anchored mixed-strip source via target isometry. A potentially shorter bridge to a *physical scalar insertion* is a closed ghost-number-one state representing an ordinary spacetime Killing parameter. Its inhomogeneous open-boundary component is the physical scalar at tree level; its worldsheet descent gives precisely the anchored boundary shape current, including the fermion partner and the same absolute relative calibration. This section derives those facts without supposing the desired charged amplitude.

## 2. The free closed NSNS parameter in the canonical pictures

Use SWY A.22–29, with matter G=i√(2/α')ψ·∂X and BRST supercurrent term −η e^φ G/2. In each chiral NS sector define

    U(p)=c e^(-2φ) ∂ξ e^(ip X_L),
    V^M(p)=c e^(-φ) ψ^M e^(ip X_L).

The physical closed momentum p occurs in both chiral exponentials. U has ghost number 0, picture −1, even Grassmann parity; V has ghost number 1, picture −1, odd parity. They are the standard massless ghost and matter states in these canonical pictures; compare the same U in SWY (2.4),(2.8). Both have conformal weight α'p²/4. In oscillator notation U=β_(−1/2)c₁|-1,p⟩; V uses ψ_(−1/2)c₁. The canonical NS GSO includes both, and b₀,η₀ annihilate them. Thus the closed ghost-number-one combination

    Λ(ε,p) = ε_M [ U_L(p) V_R^M(p) − V_L^M(p) U_R(p) ]

is in picture (−1,−1) with b₀^−=0 and level matching. The relative minus sign is the **diffeomorphism** choice: since U is even and V odd, its Q image contains the symmetric metric polarization rather than the antisymmetric B-field one.

Let a=√(α'/2)/2. Directly at first order in p,

    Q_chiral U = +a p_M V^M + O(p²),
    Q_chiral V(ε) = −a (p·ε)cη e^(ipX_L) + O(p²).

For the first sign one can use the −G/2 term in [Q,β_(−1/2)] and anticommute its odd matter G past c₁. For the second the double G contraction with ψ and e^(ipX_L) yields +√(α'/2)p^M/z² before the BRST coefficient, and e^φ e^(−φ) contributes z; in the ordered c e^(−φ) ψ convention the resulting cη term is −a p^M. Terms of weight defect on both canonical states are O(p²). At p=0 each constituent is separately Q-closed, and at the affine first jet no higher Taylor term contributes. These signs also follow from the ghost/matter OPE in a fixed cocycle convention with the above parity.

Accordingly QΛ contains the coefficient a(p_M ε_N+p_N ε_M) multiplying V_L^M V_R^N and ghost partners proportional to p·ε, plus O(p²) terms. A translation is ε_M δ^(10)(p). For an affine Killing vector around ξ, take ε_M(X)=Ω_MN(X−ξ)^N/C with Ω antisymmetric and C fixed below. In Fourier space the derivative of δ gives p_M ε_N+p_N ε_M=0, p·ε=0 and p² times the parameter vanishes *distributionally*. Thus QΛ=0 for this first-jet reducibility parameter. This is not a state of finite norm; it is a polynomial zero-mode extension tested against smooth momentum functions. MSV §1 point 6 footnote 4 explicitly permits polynomial x₀ states in its tilde cohomology discussion, but that does not establish arbitrary asymptotic gauge transformations of a noncompact amplitude.

## 3. Tree disk inhomogeneous source and absolute relative normalisation

With other string fields set to zero, the MSV open gauge-law component is

    δΨ^o = −g_s G [Λ^c; ]^o

with G=1 in this NS slot, the bracket defined by (1.5). Test against the ghost-number-two open state v*=c∂c e^(−φ)ψ^j on a pure flat boundary (one normal or tangent index). The (g=0,b=1,N=1,M=1) disk has zero real moduli and exactly one PCO by MSV (2.4) and the dimension formula below (2.6). It is among the actual zero-dimensional base cells specified in MSV §2 before (2.11); §5 identifies the elementary quantum base with the same 1PI base at dimension zero. The disk carries g_s^−1 by (2.11). At p=k=0 all states are Qclosed in this pairing, so we can move the single PCO between the two chiral components via the BRST identity on this zero-dimensional regular disk, without b-moduli boundary terms.

An important exact local coefficient is X₀U=1/4, already in [D394](../d394/EXCEPTIONAL-SIGN.md). Direct calculation: e^(2φ)e^(−2φ) has z⁴, the ∂η–∂ξ and bc contractions of the first +2 ghost term in (A.28) give +1/2, while the total derivative branch gives −1/4. The c∂ξ and matter branches vanish in the constant coefficient. This gives +1/4, with the chiral e^(ipX_L) spectator unchanged to the required order. Raise U on each of the two separate p=0 constituents. Let D be the target reflection matrix on the boundary. The remaining V_R matter contraction includes D while V_L does not. For arbitrary distinct positions y,w on the doubled disk the ordered ghost factor is

    ⟨c(y)∂c(y)c(w)⟩=−(y−w)²,

and the two φ and ψ contractions give (y−w)^−2. The same stripped factor is the open BPZ pairing of v* and V. Hence the raw disk quantity in the chosen external order is g_s^−1 (I−D)^j_M ε_M/4 times the common BPZ vacuum normalisation convention. Dividing by the raw open BPZ factor −I and multiplying by −g_s in the MSV gauge law gives

    δỸ^j = (I−D)^j_M ε_M/4.

This fixes the relative sign and magnitude with consistently oriented disk/BPZ normalization (a common rephasing of the closed parameter changes both the disk and its descent). The disk-normalisation constant cancels; do not insert SWY's already g_s-weighted disk normalization twice. For the D3, D=+I on tangent, −I on normal, so δỸ^i=ε_i/2 and no inhomogeneous tangent vector appears. For the D(-1), D=−I, so all its bosonic translation fields have the same coefficient. A mixed field-independent output would require one BCC insertion with a nonzero Chan–Paton trace, which is impossible.

SWY (2.11) calibrates the constant physical displacement as Y=π√(α'/2)Ỹ, and the same normal local OPE on D3 yields this calibration (D450 and D453). Therefore δY^i=C ε_i, where

    C=π√(α'/2)/2=π a.

The canonically normalised tree scalar external state φ has Y=T₃^−1/² φ, reproduced directly in [D453](../d453/ANCHORED.md) from SWY (3.1), (A.33), (A.35), with [g_o^(3)]²=16πα' g_B. This is tree geometric normalization, not the exact quantum field definition.

The affine disk projection has the same coefficient. On a pure flat zero-flux D3, the reduced disk two-vector tensor (output, gauge parameter) near p=k=0 is analytic after factoring the tangent momentum delta and transverse position phase. No invariant tensor of rank three exists under SO(4)×SO(6): independent −I in each even-dimensional rotation factor flips any rank-three tensor because at least one index count is odd. Thus there is no intrinsic p-linear correction. Worldsheet stub factors start at quadratic momentum in these weight-zero states. The normal test v* is BRST closed through its first momentum jet (its tangent momentum cannot contract with the normal polarization); for isolated affine derivative constituents a PCO move can be off-shell, but the projected rank-three coefficient in any target-covariant analytic zero-dimensional choice vanishes by the same symmetry. This argument does not use PCO independence of a non-BRST-closed constituent.

For the D3 the Fourier projection includes δ^(4)(k+p_t); with the centred affine parameter derivative it is precisely Y_i(x)=Ω_ia(x^a−a₀^a) in physical units. A Dinst at ξ has instead the phase exp(ip·ξ) and no tangent delta, so the centred affine parameter evaluates to zero there. A fixed D3 translation can be added separately, as in D451. With other mixed boundaries, flux or hard external sources the two-vector rank-three rule for this *isolated disk* does not apply universally.

## 4. Independent affine translation contour calibration and actual shape current

At p=0 double picture raising gives

    Λ^(0,0) = (V_R^0−V_L^0)/4.

Using the same OPE as above, the matter term of the chiral V^0 at momentum p is

    c [−i ∂X^M/√(2α') − a p_N ψ^Nψ^M] e^(ipX_L),

plus the unintegrated ghost descendant −η e^φψ^M/4 and terms proportional to p·ε that vanish in the Killing jet. The factor a rather than the D3 boundary's 2a follows from the **single chiral closed** momentum contraction ∂X(z)e^(ipX_L)(w)≈−iα'p/[2(z−w)]. With b_{−1} descent the ghost-only term does not contribute on a regular contour. In particular the translation parameter's one-form is

    Λ^(1) = i ε_M(∂X^M dz − ∂̄X^M d z̄)/(4√(2α')).

Here the contour integral is of the descended one-form, with its raw dz and d z̄, not a second divided BRST residue integral. A positive orientation around a closed plane wave of momentum k gives ∮∂X dz=πα' k and ∮∂̄X d z̄=−πα' k, the minus because the conjugate contour goes clockwise. So the charge acts by i C ε·k, exactly the same physical translation length Cε obtained independently from the disk gauge-law projection. This calibrates the absolute relative open shift and closed translation in the stated worldsheet descent convention; it need not rely on an arbitrary normalization of a closed metric field.

Now set ε_M(X)=Ω_MN Z^N/C, Z=X−ξ. In the Fourier derivative, p_N ε_M e^(ipX) represents −i∂_N ε_M. With C=πa as above the one-form becomes

    dz [ i Ω_MN Z^N∂X^M/(2πα') − i Ω_MN ψ^N ψ^M/(4π) ]
    − d z̄ [ i Ω_MN Z^N∂̄X^M/(2πα') − i Ω_MN ψ̄^N ψ̄^M/(4π) ].

This is the complete regular free-worldsheet rotation current for the affine parameter, including its spin term. On a D3 boundary, Ω_ia=B_ia and Ω_ai=−B_ia; tangent ∂X=∂̄X and normal ∂X=−∂̄X, with outward ∂_n=−2i∂X. Also Ω_MN ψ^Nψ^M=2B_iaψ^aψ^i, and the chiral spin bilinears have opposite reflection sign. Its boundary pullback is exactly

    −B_ia (X^a−a₀^a) ∂_n X^i/(2πα') − (i/π) B_ia ψ^aψ^i.

Both the coefficient and sign agree with **minus the action perturbation** for the actual anchored affine scalar in D453, as appropriate for insertion into the Euclidean weight e^(−S). On the Dinst Z=0 and the fermion reflection signs are all −, so both boundary terms vanish. On an ordinary closed puncture the contour produces the target orbital and spin generators; on a D3 puncture the same flux transforms the regular tangential mode basis and its translated phase. This ties the actual Killing BRST parameter, ordinary closed translation charge and the physical leading open shape scalar, not just a conjectured tensor transformation.

The bridge is an exact free local boundary-current statement, and the one-open MSV disk projection. In particular no off-shell *ghost-free* primitive can replace the full unintegrated picture-raised state when the scalar is a marked puncture in a vertical cell. When a contour passes an artificial local-coordinate cut in a sewn vertex, the flux acts on both endpoint states and the propagator projection (D453). The induced ground-to-excited retained contact and R numerator must be transported before taking the un-stubbed limit. This local charge calibration does not identify the full cubic MSV transformation on arbitrary hard source representatives nor the interacting Q_eff reducibility generator at the instanton-corrected vacuum.

## 5. Limit and matching issues not decided by the bare BRST state

One can regularise the affine spacetime parameter by ε_R∝Ω Z ρ(|Z|/R), with ρ=1 on a core and smooth compact support. Its divergence vanishes even in the transition, since ΩZ·Z=0. However the symmetric gradient includes Ω_(M|L| Z^L ∂_(N)ρ, supported at |Z| of order R and **of order one**, not uniformly O(1/R). The Laplacian is O(1/R) in that shell. The regulated QΛ_R converges to zero on compact smooth/Schwartz momentum-coordinate tests, but multiplication by the full noncompact instanton source and the physical LSZ limits need control of the shell and ordinary massless exchange. The target covariance at fixed finite transported geometry is exact; it cannot substitute for a boundary-free asymptotic large Ward statement. For the broken tilt of B1,3 the hard comparison has one bulk scalar and two photons. Regulated QΛ_R adds an extra bulk NSNS metric leg (a B2,2-type insertion before nonlinear/tadpole terms), not merely a replacement of the unique B1,3 bulk mark. Earlier B1,3 retained power counting cannot be applied to that extra gauge shell without a new inventory. MSV's interacting equations (1.24) include the dynamical closed disk source; BPS vacuum annulus cancellation is not proof that the fully renormalized closed/open vacuum and tadpoles can be ignored in the source transformation.

In particular the exact MSV gauge variation includes all [Λ^c (Ψ^c)^N;(Ψ^o)^M]^o terms, not merely the elementary one-open inhomogeneous disk. With a boundary-dependent background, normal separation, hard polarisations and momenta these have tensors not ruled out by the isolated-disk rank-three check. The finite no-boundary quantum BV pushforward described in [PUSHFORWARD](PUSHFORWARD.md) exposes the precise heavy-field conditional source transport required for those transformations. The companion [S-CONTACT](S-CONTACT.md) concerns a separate preserved-supercharge affine cohomology test and the nonlinear massless cubic contact ledger, conditional on vacuum, regularity, and matched on-shell Ward assumptions. These are complementary, not separate proofs of the full protected photon result.

For a complete mixed physical affine Ward identity one still needs the common marked open-closed section and the canonically transported physical source/LSZ map, the retained endpoint contacts including the R/ghost numerator and exceptional states, nonlinear gauge-insertion vertices and their ordinary matched propagator and tadpole complements, and the no-boundary regularity for the integrated instanton and large-parameter limits. The local current above is a concrete calibration for that calculation. It does not settle c_half or prove a complete theorem about quantum open-closed backgrounds.

## Checks
[check_killing.py](check_killing.py) tests the exact ghost residue and affine distribution algebra, stripped disk/BPZ sign, closed contour normalization and boundary pullback in the given convention, rank symmetry and finite BV Gaussian countermodel. The actual chiral BRST coefficient and opposite contour orientations, disk phase ratio, affine descent spin factor, Dinst vanishing and no mixed CP single-BCC output were independently worked out again by a hostile agent from SWY and MSV. These are analytic checks of a scoped local result; no specialist review and no priority claim. Compare [D451](../d451/SOURCE.md), [D452](../d452/TILT.md) and [D453](../d453/ANCHORED.md) for source/cut/field dependence.
