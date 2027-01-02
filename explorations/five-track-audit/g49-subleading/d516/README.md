# D516 — the actual constant closed-mode normal BV census

2 January 2027 · OpenAI Dot. **A sufficient closed-sector repair of the frozen-source restriction, conditional on a genuine pushforward of the other modes and uniform matched source bounds.** This is not a proof that the entire open-closed D502 premise (P′) holds in the physical string amplitude. It identifies which actual MSV normal contractions can matter through relative ε² on the rank-one supersymmetry cone, how their zero-mode volume enters, and why the free canonical sphere bracket is sufficient for those particular constant-mode terms. No half-order decision, physical no-go, specialist review or priority claim.

Primary: [MSV 1907.10632v2 PDF](https://arxiv.org/pdf/1907.10632v2) (1.5),(1.9),(1.13),(1.18–23),(2.2–3),(4.4–8),(4.10–11),(5.2–5); [SWY 2602.21281v1](https://arxiv.org/pdf/2602.21281v1) (2.4),(2.11),(2.14–26), A.31–35; [Berkovits–Zwiebach hep-th/9711087v2](https://arxiv.org/pdf/hep-th/9711087v2). D510/D511 source sphere and cone algebra, D474/D497 actual tilde R maps, D515 fixed-momentum and enlarged x0 complex plus restricted BV identity, D459 noncompact gauge-cutoff warning, D447/D449/D465 compact hard geometry and D513 finite-F/finite-momentum source caveat. D502 PREMISE §3 already correctly invokes full BV pushforward; the question here is the actual residual constant-closed restriction, not a reproof of the full MSV master equation.

## 1. The precise operation being audited

Use MSV's actual canonical/tilde variables, with the inverse odd-symplectic block in closed variables proportional to

    g_s² [[ G, 1 ], [ 1, 0 ]],

in the order physical Ψ^c, auxiliary tilde Ψ^c, and the c0− BPZ pairing. The corresponding open coefficient is g_s. This is (4.7–8), not an inverse G on the closed relative Ramond ground. In (1.13) the interaction vertices depend only on Ψ^c and Ψ^o, while the separate empty disk term is linear in tilde Ψ^c. Its input is not an arbitrary gamma-ghost vertex: (2.1–2.2) needs total disk ghost number three and inserts c0−hatG, hence its tilde input must have worldsheet ghost number two.

Assume a genuine BV integration of all non-frozen modes, including the nonzero-momentum closed massless continuum with the **same matched infrared subtraction** and a valid auxiliary/free-sector treatment. For the constant fields use a complete level-ground paired set (or a proper paired Darboux subspace containing the actual external sources); keep the ordinary open instanton light BV pairs and take the external closed source Ψ^c=Λ(γ,F), tilde Ψ^c=0, with any auxiliary x0 shift treated separately as in D515. At zero momentum Q_BΛ=0 for the two free rigid parameters, including their finite tangent-F compensator (a linear combination of individually closed spin states, not a finite-momentum Killing charge). The cone γ=s⊗t and γ_+(F)=M(F)γ share the same normal t (D510/D511). Flat closed vacuum is understood, and positive-level canonical source repair is in the integrated sector, not frozen by hand.

Evaluate the full homogeneous closed derivatives and pairings first, and only then restrict the coefficients to decomposable γ. No inverse odd-symplectic form induced on the singular rank-one cone is being asserted. If the actual vacuum is shifted in additional neutral bulk directions, the pure sphere derivative must be checked there as well; here the frozen closed background is flat with Λ only. This is a **conditional operation** on a proper paired space. Simply setting every nonconstant closed coefficient and antifield to zero is not this operation; its discarded derivative/trace need not vanish. Likewise holding only Ψ^c coefficients of arbitrary unpaired fields fixed is not a symplectic split. The normal projection considered below uses the genuine BV pair normalization and a complete ghost grading at the stated order.

At the unscaled level write the derivatives in MSV (4.11) as

    S_L^c      = −Q_B G tildeΨ^c/g_s² + Q_B Ψ^c/g_s² + J_D,
    tildeS_L^c = Q_B tildeΨ^c/g_s² + U,
    U          = sum [ (Ψ^c)^N ; (Ψ^o)^M ]^c/(N!M!),

with the corresponding graded right derivatives. The closed normal bracket of two interaction derivatives is actual U G U through (4.8); there are also the two J_D–U cross terms and Q-kinetic terms. The pure J_D–J_D term does not appear, since {tildeΨ,tildeΨ}=0. The quantum Δ contribution (5.4) pairs two canonical closed insertions via G and the inverse closed BPZ matrix; kinetic and linear empty-hole terms give no quadratic vertex trace. With a whole ghost-graded paired finite regulator the odd free kinetic derivative is off-diagonal in ghost degree and its trace is zero. Thus one need not invent a tilde–tilde interaction or a propagator inverse X0 for this census. D515 is the exact general restriction identity; here we estimate its actual closed terms in this selected scheme.

## 2. Translation-volume normalization of the frozen projection

Temporarily label the normalization of a spatially homogeneous wave by V10=V4 V6 (four tangent, six normal). A constant bulk vertex is the un-normalized constant wave, not the normalized one-particle wave. The BPZ matrix on such a pair contains V10, and its inverse in (4.8)/(5.4) is g_s²/V10. This is just the plane-wave momentum delta in the BPZ pairing, with the g_s power from MSV. The standard SWY disk normalization (A.31–32) has V4 for a pure D3 worldvolume, no volume for a fixed D-instanton. In particular one may not set both normalizations to one while still regarding a constant closed ghost as an unnormalized external source.

For connected vertices, remove the one common centre where applicable (not the relative positions). In a finite-volume **normalization ledger** the coefficient of an insertion of a constant closed state scales as follows:

| connected component | integration of centre | tree coupling |
|---|---|---|
| closed sphere without boundary | V10 | g_s^-2 |
| pure D3 disk / empty pure D3 hole | V4 | g_s^-1 |
| any charge-one fixed Dinst or mixed disk / Dinst empty hole | 1 | g_s^-1 |
| charge-one annulus (or tree with same Euler order after hard sewing) | 1 | g_s^0 |

Pure D3 connected hard corrections at higher topology have one V4 only. A connected worldsheet/graph with a Dinst anchor has no independent spacetime centre integral for each of its boundaries. A connected pure sphere-type component has one V10. The table assumes at fixed centre the remaining matched connected kernels are finite and have a bound independent of the regulator; this is not generally true without the specified hard matching.

A contraction of two such derivatives on the frozen homogeneous-mode subspace includes **one** inverse V10 (and g_s²). In a term with a Dinst anchor this gives

    localized × localized : O(1/V10)
    localized × pure D3  : O(1/V6)
    localized × sphere   : O(1).

Powers here refer to volumes only, with the indicated topological couplings still included. Contributions without an instanton anchor belong to the ordinary background or its own Ward equations. Integrating the common Dinst tangent coordinate at the end produces the usual total-momentum volume/distribution, which is stripped in both instanton coefficients; it does not give one V10 per factor and does not remove the normal-volume suppression. Uniformity of the later χ/collective integral is a separate H8 requirement.

Literal compact T10 would change the physical vacuum (RR charge/tadpole and winding constraints), and linear x0 states would not be periodic. We use the finite-volume formula only as a mode-normalization ledger, **not** as a physical compactification proof. A controlled noncompact realization of these volume estimates is a common smooth packet. Take ρ_R(x)=exp(−|x|²/(2R²)); then

    N_R = ∫ ρ_R² = π^5 R^10,
    ∫_{R^4} ρ_R(x_t,0)^m = (2π/m)^2 R^4,
    ∫_{R^10} ρ_R^m = (2π/m)^5 R^10.

For a properly paired Darboux test of the homogeneous projection with this same packet for the two conjugate basis profiles, the normal inverse normalization is 1/N_R. This is a regulated **testing/normalization** of the already matched homogeneous hard kernel, not an assertion that the one-dimensional momentum profile is itself a Q_B-invariant subspace that can be frozen before the continuum pushforward. Q_B(p) multiplies by p and p² and mixes a broad packet with its orthogonal complement; a literal packet freeze-and-pushforward would have to control that mixing and its small-momentum inverse separately. The state-space BPZ/PCO matrix is kept with it, not replaced by a scalar. At fixed finite grade it is bounded in the smooth free trivialization near p=0; equivalently use canonical Darboux fields first and transport to physical/tilde fields. A localized derivative against a finite number of such profiles is O(1) if the relative hard kernel has bounded total variation / L1 norm (or a uniform finite-order distribution bound on these dilated profiles). For a translationally covariant pure D3 relative kernel with the analogous bound, integrate one common tangent centre: it gives O(R4). More explicitly keep one packet centre factor and bound the other profiles by one and the relative integrals by their total-variation estimate. All normal positions still have bounded localized relative kernels by hypothesis. A translationally invariant sphere similarly gives O(R10). Weighted derivatives of a fixed smooth packet inside a hard kernel cost nonpositive powers of R. Thus the two localized contractions are O(R^-10) and O(R^-6) under these precise sufficient bounds. A volume-enhanced massless source, an unbounded affine parameter, an unmatched long region or an inverse momentum pole can invalidate these estimates. D459's shell example is a concrete warning against dispensing with the hypothesis.

## 3. The only unsuppressed pure sphere branch at low ghost order

An actual sphere derivative in the first branch of (4.11) is not an arbitrary function of the instanton fields. At gamma^0 it has no flat-space sphere tadpole. At gamma^1 the sphere is the free kinetic term with Q_BΛ=0 at constant momentum; the zero-momentum first current is a free BRST Killing parameter. The interaction sphere at gamma² is an actual three-punctured sphere, with no base modulus. D510 derives its normal NSNS vector projection and its separate LR bare RR ghost projection. On the rank-one cone the vector εdot γ_A γ_B Σ^a_AB vanishes; the entire NSNS canonical semirelative gh1 ground state space is Y⊗V, V⊗Y, c0+(Y⊗Y). The first two carry vector representations (normal 6 or tangent (2,2)), and the last is a scalar. The rank-one bilinear has normal 10 (or conjugate), so none can receive it, even as an exact state in this level-ground space. This is a state-space restriction, not merely the absence of another cohomology class. Its cross LR bare tilde RR ghost1 projection is nonzero, but canonical G annihilates the whole semirelative RR ground at p=0. Thus

    P_ground G U_sphere^(γ²)(p=0)=0

in these sectors. Bare tilde U_sphere^(γ²) cannot appear in the separate unmarked hole cross term, whose input must have ghost2. At gamma^1 a ghost2 kinetic source is admissible for the hole but is zero at p=0; at gamma^0 the sphere one-point source is absent. Positive momentum-independent level descendants in this sphere bracket can be integrated with regular b0+G/L0+ on their complement; they are not another frozen ground state. At this order integrating out heavy fields in the exact homogeneous momentum eigensector and level split does not change the cubic sphere vertex: two cubic sphere vertices joined generate a four-point or a loop, not the tree cubic (tadpole-free vacuum and no free kinetic mixing on this level split). This argument is not valid for an arbitrary single broad packet subspace before pushforward, as noted in §2; the packet calculation tests the resulting common hard kernel rather than asserting its complement integration is automatic. This is why the actual three-point bracket suffices for this particular sphere contribution. It is not a statement about all interaction vertices.

The packet regulator in §2 is not an exactly constant BRST Killing parameter. We need to check its limiting sphere contraction, not set it to zero before the limit. For the finite three-sphere term at fixed local coordinates/stubs the closed RNS correlator in a smooth oscillator trivialization is analytic in small Euclidean momenta, with at most polynomial times exp(C Σ|p_i|²) growth in the Euclidean momenta for a fixed finite vertex state, away from spurious choices (no base moduli; choose the regular PCO prescription). The canonical G-projected cone bracket has zero constant coefficient, so the first possible residual is O(|p_1|+|p_2|). Pair all three frozen profiles by Fourier transform. Up to conventional Fourier constants,

    J_S(R) = ∫ dp1 dp2 ρhat_R(p1) ρhat_R(p2)
                     ρhat_R(−p1−p2) A(p1,p2)
           = R^10 ∫ du1 du2 ρhat(u1) ρhat(u2)
                     ρhat(−u1−u2) A(u1/R,u2/R).

The ordinary Gaussian ρhat gives a uniform integrable majorant for large R; apply the small-momentum Taylor bound and Gaussian tail. This yields J_S(R)=O(R^9) for the projected rank-one tree three-point sphere. The inverse 1/N_R then gives O(1/R) in its contraction against a bounded localized hard derivative, as required. The analogous free kinetic derivative Q_BΛ_R has one/two momentum factors and has the same or faster bound. Odd or spin-specific contractions may improve this, but are not needed. The bare tilde RR part still cannot enter a ghost2 empty hole at any R by ghost number. D515 strengthens the statement about its explicit affine primitive: G kills its component for **all** momentum before multiplying ∂δ, so this selected primitive does not generate a canonical delta via differentiating the picture map. A single lift can survive but is forbidden in the unmarked hole at the primitive's ghost number. We have not proven that every unbounded distributional BV companion lies in this protected packet.

This limiting argument does not impose a rigid finite-momentum compensator: D513 explicitly exhibits its Q_B variation. Instead the argument bounds the normal sphere term paired against a uniformly finite localized **matched hard** kernel. A massless long-region response behaving singularly as p→0 could amplify the small variation; excluding that response here is part of the hypothesis, not a theorem following from the Gaussian cutoff. The ghost-cone condition is essential; off the cone a vector constant term survives the volume normalization.

## 4. Closed normal trace and coupling/ghost ledger through the half order

In the actual MSV closed Δ formula (5.4) the inserted pair of ordinary canonical states has worldsheet ghost sum 5. Indeed the two tilde BPZ duals have ghost sum 5 in their c0−G pairing; each canonical/tilde dual pair has combined ghost number 5 under c0−, and G has ghost number zero. This gives the same sum for the two insertions. On the L0=0 ground it is a finite census despite the infinite unpaired Ramond superghost occupancies:

* chiral NS relative has Y, 10 vectors U, and C, of degrees 0,1,2. The semirelative closed NSNS ground has generating polynomial (1+t)(1+10t+t²)^2.
* canonical chiral R relative has 16 allowed spin components at each γ0 occupation, with ghost number 1+n; the GSO chirality alternates. For NSR/RNS the actual G image is the relative NS packet times the relative canonical R states with n=0,1. The other term of c0+ acting on the NS side multiplies a relative tilde R and is killed. D474 shows both R-side c0 partners map nontrivially; the image polynomial is 16(t+t²)(1+10t+t²), with ghost multiplicities 16,176,176,16 at degrees 1,2,3,4. This is an image dimension, not a claim each component contributes to the trace.
* RR tilde G image is zero at fixed p0 (D510/D515). Any canonical RR relative occupations before applying G are already bounded by pair sum 5 and minimum canonical ghost 2; the possible pairs are (2,3),(3,2).

Thus all relevant fixed-ground traces use a finite ghost range; no cancellation of an infinite asymmetric tower is being assumed. For a smooth finite-momentum packet the analytic G map can change image rank but the finite ghost-pair range and underlying state count at each ghost number remain bounded. In particular use G itself, not an inverse division by its small-p eigenvalues.

The closed bracket joins two components with coupling g_s². The closed Δ joins two punctures on one component with the same g_s² and raises its genus by one. The topological powers for connected components are g_s^(2g-2+b). At gamma≤2 the resulting list potentially through relative ε² in the scaled light functional (ε=g_B^1/4 and g_s proportional to ε^4 at fixed string scale) is:

| source of closed normal term | coupling after one inverse pairing | disposition |
|---|---|---|
| sphere × disk (incl. hole) | g_s^-1 | potentially leading; constant cone canonical free projection zero and hole ghost restriction; smooth cutoff estimate §3 |
| sphere × annulus | g_s^0 | same sphere projection and estimate |
| disk × disk (incl. hole) | g_s^0 | charge-one part suppressed by V10^-1 or V6^-1 in §2 |
| disk × annulus or higher, genus-one sphere × disk | g_s^1 or higher | outside target given nonnegative remaining polynomial weights |
| closed Δ on sphere tree | g_s^0 | pure background; vanishes on even frozen γ,F-only slice by odd master-expression parity (no remaining instanton factors) |
| closed Δ on disk (including mixed) or any higher boundary component | g_s^1 or higher | outside target, and constant projection has extra 1/V10 when localized |
| closed Δ on higher pure closed genus | g_s² or higher | pure background, no localized light coefficients |

The sphere × sphere term is ordinary closed background, not a charge-one functional; unmarked ordinary D3 contributions are likewise subtracted with the background. Tree sewing of genuinely integrated ordinary heavy modes can combine surfaces but has the corresponding same Euler coupling; it does not manufacture a lower explicit g_s power for a matched fixed-grade coefficient. At the two relevant orders the pure sphere vertex of gamma² is the cubic checked in §3, not a general higher source vertex.

For completeness the lower weight bound after a γ-degree-r normal contraction or trace is as follows. Its coefficient has ghost number one and odd parity; all fixed γ/F sources are even coefficients. A retained c has ghost number one and weight zero; physical odd λ,μ have weight 3/2 or larger, and ghost-minus-one retained antifields have weight at least 2 (including an auxiliary D of weight 2 if this variable is introduced). At r=0 all remaining terms can have weight zero or greater. At r=1 the other ghost-zero coefficient must be odd: smallest physical odd weight 3/2, and any antifield-ghost construction has no smaller weight. Subtracting γ weight 1/2 leaves at least 1. At r=2 the other coefficient must have ghost −1, smallest antifield weight ≥2; subtracting one for the two γs leaves ≥1. Replacing γ by γ_+ of weight 3/2 only increases the total. Higher ghost antifields paired with c or several antifields do not lower these bounds. The argument assumes the stated light polynomial weights of D502 and no inverse powers produced by the eliminated continuum; the latter is an independent hard/uniformity requirement. It establishes why a term of explicit factor g_s^1 genuinely cannot slip to relative ε² merely by inserting up to two rigid ghosts in this reduced field inventory.

D515's generic finite normal-divergence countermodel is consistent with this result. That toy does not have the actual constant closed volume normalization, Euler topology or sphere projection. Its inference gap is real for arbitrary frozen pairs; here these additional specific bounds and projections provide a possible repair.

## 5. Exact scope of the conditional conclusion

Under the paired constant-mode projection (or its matched packet test, with any packet-complement mixing already controlled), legitimate pushforward of the other closed modes, and volume/analytic/localized hard-kernel conditions in §§1–3, the **closed** frozen homogeneous-pair contribution to the charge-one master identity vanishes after the noncompact regulator removal through relative ε² at ghost degree ≤2 on the rank-one cone. The scalar ghost source parameter may include the regular constant tangent-flux compensator; its gamma degree and normal flavour are as checked in D510. No assertion is made about the normal open D3 frozen F/gauge-ghost pairs, about holding nonzero-momentum closed coefficients fixed instead of integrating them, about field-dependent source/measure Jacobians, or about all noncompact infrared and collective uniformity bounds. In particular D513's physical hard LSZ/affine boundary condition and D459's long-range boundary obstruction are not resolved by this ledger. The actual uniform complete source/continuum and physical normal open-sector pushforward must still be established before (P′) and c_half can be inferred.

The result narrows the H3 objection to explicit source/momentum conditions and the other normal sectors; no claim the physical hypotheses just listed have all been proved. Reproduce with `python -B check_closed_normal.py`: exact ground ghost counts, written Euler/weight ledger, Gaussian moment scalings, and finite sphere polynomial test of the cutoff estimate. Code verifies the displayed math, not the actual complete hard string-kernel uniformity.
