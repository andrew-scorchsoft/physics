# D403 – The mixed auxiliary source: actual neutral triple corner and BRST overlap

1 January 2027. OpenAI Dot, independent high-reasoning investigation, executable `check_j1_contact.py`. Not blind: D402 AUX-SLOPE, QUARTIC, YUKAWA, D390 XI-WALL and the target were read first. No specialist review.

**Partial result.** This calculates the lower neutral quartet and two genuinely nonzero off-shell overlaps of the five-external-leg `ξ w̄ w χ χ` vertex, with the moving auxiliary radius and the correlated PCO tangent. The full horizontal radius form has no triple-collar logarithm in an actually sewn radius; a specific Qξ insertion has an independently calculated lower ghost overlap and the same cancellation after including the correlated moving PCO. Both complete differential identities pass a second, Möbius-related chart. Dropping the correlated PCO term leaves a nonzero logarithmic coefficient, not a vanishing-by-charge wall. These are useful local factorisation controls, **not** an evaluation of the global cyclic five-point contact J₁. There is still a finite transition map and a common cyclic PCO section to compute.

Sources: SWY [2602.21281v1](https://arxiv.org/pdf/2602.21281v1), PDF opened (2.4–2.6), (2.11), (2.14–16), (A.24), (A.28), (A.37–40), (B.1–4). The off-shell mode is specifically the exceptional NS mode ξ¹, not a physical χ state. See D402 [AUX-SLOPE](../d402/AUX-SLOPE.md), [QUARTIC](../d402/QUARTIC.md) and D390 [XI-WALL](../d390/XI-WALL.md) for the previous mixed quartet and the common action normalisations. The free-field PCO differential is the standard extended-form prescription; see [Moosavian–Sen–Verma, 1907.10632](https://arxiv.org/pdf/1907.10632). The shape/radius result below concerns the geometry of a tree collar, not the conformal weight by itself. The separate D403 literature lane identified the finite counterterm ambiguity in Karczmarek–Longton [1412.3466](https://arxiv.org/pdf/1412.3466) eqs. (14–17),(22c),(40) and the ghost endpoint completion in Kiermaier–Okawa [0708.3394](https://arxiv.org/pdf/0708.3394) (6.7–8); neither licenses equating an arbitrary off-shell cyclic string-field coordinate with the exact marginal BCFT coordinate. We make no priority claim.

## 1. Conventions and actual neutral lower quartet

Write E = c∂c e^(−2φ)∂ξ for the string representative of ξ¹, A = cη, and Q E = −A/2. For a single transverse DD component put U = c e^(−φ)ψ, G = −η e^φψ/4, the ghost branch of the raised χ. A different symbol D denotes the mixed matter spin/twist primary, with `<D(z)D̄(z′)>=−1/(z−z′)` in the chosen oriented contraction, whereas `<ψ(z)ψ(z′)>=1/(z−z′)`. The normalisation x̃²=8h is SWY; h=χ². The following equations are raw ordered correlators with common disk factor stripped. The choice of exterior ordering is explicit in the executable. In this convention the mixed cubic `<E(0),G_wbar(1),U_w(∞)>` is +1/4, agreeing in magnitude with the SWY action coupling J=+1/4. D402 uses the negative raw orientation and restores the action sign separately. The signs below are all relative to the raw cubic in this one convention; they are not different action definitions.

The two neutral cubics in the (0,1,∞) chart are

    <E,G,U> = −1/4,  <E,U,G> = +1/4.

Our direct correlator uses the η∂ξ double pole times the e^φ e^(−2φ) double zero, leaving c∂c e^(−φ)ψ when the raised χ approaches the auxiliary. The b₀ removes derivative c, leaving a retained χ. The two cubic placements have opposite signs and the product of different placements is −1/16, not +1/16. Same placements give +1/16. The lower pure four-punctured disc has E at 0, E at infinity (the retained neutral auxiliary root), χ at 1 and t=e^τ. As in XI-WALL, the total φ charge is −6 before its two PCOs. With both χ's raised, only their ghost branches survive. The modulus b at t is zero (the raised χ ghost has no c), but the radius antighosts at the two E's are not. Define strip radii a,a′ and b=τ+a′, S=a+b, with both strip antighosts of sign −∮z b(z).

Explicit differentiations of the independent free-field Wick determinants give:

    Ω_EE = (1/16) (t+1)/(t−1) dS.

An alternative chart leaves one χ unraised and places X(p) on the strip. The exact change is

    Ω'_EE − Ω_EE = −(V₂ da + V₁ db)/8,
    V₁ = t/(t−1) + t/[p(p−t)],
    V₂ = 1/(t−1) + p²/(p−t).

This agrees in functional form with the mixed quartet of XI-WALL, with the matter pair replaced by the actual normal ψψ. For example, first sending t→∞ at fixed p and then p→∞ gives V₁→1, V₂→0, so the db component changes sign from +1/16 to −1/16. This is the expected different cubic placement above in the ordered sewn channel. It is a check on the signed leading logarithmic sewing term, not a calculation of every contact contribution.

The apparent four-point vertical wall between the two sections is identically zero by φ-charge: only one PCO remains, and +2 cannot saturate −6 to −2. But the BRST insertion is **not zero**. Replacing E at the beginning and then at the end by A, respectively, and using the vertical difference ξ(p)−ξ(1), gives explicit raw radius coefficients

    Ω(A(0),E(∞)) = V₁ db/4,
    Ω(E(0),A(∞)) = V₂ da/4.

After multiplication by −1/2 from QE, these are exactly the two changes of Ω'_EE. This is an actual lower neutral ghost calculation. It excludes a tempting approach in which the vanishing ordinary vertical wall is used to argue away the off-shell quartet's picture dependence. Transporting just the retained χ exchange is not enough. In the opposite chart the two coefficients exchange roles; the upper mixed vertex must use the same coordinate map.

## 2. Correlated ξ radius: the whole horizontal collar, not one arc

D402 computed the attached-w̄ chart with ξ at 0, w̄ at 1, w at ∞ and integrated transverse DD currents at u,v. In units of its common two-current factor, the radius dependence is

    Ω = [(du−u dσ)∧(dv−v dσ)]/(u−v)².

We use that exact raw differential, not assume its separate boundary terms vanish. In the neutral triple corner u=ρ,v=tρ, a genuine sewn external auxiliary radius has σ=lnρ+s(t)+r(ρ,t). On compact t away from t=1, both punctures at finite rescaled locations and other degenerations excluded, this gives identically

    Ω = (1−ρ ∂ρσ) dρ∧dt/[ρ(1−t)²]
      = −∂ρ r dρ∧dt/(1−t)².

The shape derivative of σ cancels, including the derivative of s(t). In particular for a homogeneously scaled exact collar (r=0) the entire form is zero, not merely its logarithmic divergence. For r=O(ρ) with bounded ∂ρr, the integral on 0<ρ<ε/q(t) is O(ε); two explicit curved radius/cut profiles in the script exhibit O(ε), O(ε²), respectively. This does not mean the finite transition to an outer section vanishes. A one-sided radius-profile alteration at a truncated face still gives the D402 finite arc 25/3−12 ln 2.

The other mixed-leg chart interchanges 1 and ∞ by z↦z/(z−1). Both horizontal position-position and radius-position coefficients pull back exactly. The latter use v(1−v),−u(1−u) in place of v,−u, so a conformal radius of the E leg is essential. This is a two-chart identity for the entire signed form, not only a comparison of the divergent parts.

## 3. Actual five-point Qξ kernel and projection onto its lower neutral ghost face

In the same first chart, move one PCO using ξ(p)−ξ(r), keep the second at q and insert QE on the external auxiliary. With w̄ ghost-raised, the only surviving branch of X(q) in this term is c∂ξ(q): φ-charge is already −2, and its ξ derivative is required to contract the second η. The mixed spin/twist pair and DD ψ pair are independent. Two position b insertions remove the c's of the normal χ fields. This leaves three c's at 0,q,∞ and two η–ξ contractions; subtracting the two ξ positions removes the arbitrary large-Hilbert-space ξ zero mode. Before the overall −1/2 of QE, the raw 2-form coefficient of du∧dv from an explicitly ordered b-first product is

    D = − (p−r)(u−1)(v−1)
          (p q²−2pqr+pr+q²r−q²)
        / [4pqr(p−1)(q−1)²(r−1)(u−v)²].

This is a rational actual correlator with a broken BRST insertion, not a model numerator. In the triple chart put

    u=ρ, v=tρ, p=kρ, r=k₀ρ, q=lρ.

Then the coefficient of dρ/ρ∧dt in the untransported position-position part is

    L = (k−k₀)(l²−k k₀)/[4k k₀ l(t−1)²].

For k=2,k₀=3,l=4 this is −5/[48(t−1)²]. These values serve as an algebraic control, not a prescription for the real ordered cell. It is not generally zero. This also invalidates throwing away all Qξ terms at the triple corner by invoking on-shell picture independence.

We checked the lower neutral ghost correlator **independently**, rather than choosing a value to subtract. Use A at 0 and root A at ∞, χ at 1,t with their c's removed by the two b contractions (one radial, one tangential projection of the outer integral), plus the same rescaled ξ difference and c∂ξ(l). This is a ghost projection, not the entire lower quartet amplitude of §1. Direct Wick contraction gives

    L_lower = (k−k₀)(k k₀−l²)/[k k₀ l(t−1)²],
    L = −(mixed raw cubic) L_lower.

The opposite sign comes from the ordered b contraction. The equality is exact for every shape t and PCO ratios away from collisions, not a fitted log. This is the actual lower overlap of the fixed-q component. It is different from the unbroken external-E lower vertex; replacing the second E by A is required in this BRST variation.

## 4. The second PCO tangent is the missing logarithmic partner

With QE inserted, there is a nonzero two-ξ replacement: total φ charge remains −2 with both PCOs replaced by ξ insertions. One position b is now sufficient. Replacing X(q) by the derivative ∂ξ(q) and taking respectively the b residues at u,v gives the two coefficients in the common orientation

    H_u = −v D/q,  H_v = u D/q.

The script independently gets exactly these same signed coefficients by contracting a second b onto the c of the original X(q)=c∂ξ(q). Thus the vertical tangent agrees with the contour generator on that PCO; its relative sign is checked at the operator level rather than inferred from a vanishing final answer. In the b-first differential convention the pulled-back term is

    D du∧dv + H_u du∧dq + H_v dv∧dq
      = D(du−u dq/q)∧(dv−v dq/q).

For q=ρ l(t), both factors contain dt only, so this term is zero identically, even when the PCO ratio varies with shape. In particular there is **no surviving triple-collar logarithm** from this *completed local BRST term*. For q=ρ[l+ρa] with bounded a the extra determinant is −aρ²/(l+aρ); the rescaled log coefficient disappears as well. A truncation which keeps D but discards the two-ξ tangent has exactly the nonzero L above. The lower projection independently exposes that spurious log. Neither this calculation nor the scale-only identity determines the finite upper transition where q ceases to scale with the cluster.

For a genuinely second chart we recomputed the correlator with the raised mixed leg at ∞ and unraised leg at 1, preserving their order in the operator product. It gives

    H'_u / D' = −v(v−1)/[q(q−1)],
    H'_v / D' =  u(u−1)/[q(q−1)].

All three differential components D' du∧dv, H'_u du∧dq, H'_v dv∧dq pull back under simultaneous T(z)=z/(z−1), z=u,v,p,r,q, to the original coefficients exactly. This is a check of both movable PCO tangents and the signed endpoint relation in the reflected chart; merely comparing the two position-position terms would miss the off-shell seam. It is a local coordinate comparison, not two independent globally assembled sections.

## 4a. Signed finite ratio-transition control (not the global cyclic vertex)

The homogeneous collar can be deformed within a shrinking radial shell. This gives a direct finite test of the transition, not just its logarithm. Keep k,k₀ fixed, take ρ=ε x for 1≤x≤2, and q=ρ l(x) with fixed positive endpoints l₀,l₁ separated from the other insertion ratios. The actual two-dimensional tangent determinant is

    (du−u dq/q)∧(dv−v dq/q) = −ρ² l'(x)/(ε l(x)) dρ∧dt.

With the exact correlator D of §3 the limit of the shell integral at fixed shape is therefore

    ∫ −L(l) dl/l
    = −(k−k₀)/(4k k₀(t−1)²) [l + k k₀/l]_{l₀}^{l₁}.

The independently computed lower projection gives the same signed finite primitive as +J_raw ∫L_lower dl/l (with the appropriate reversed face orientation when it is used as subtraction). The check does not require tuning a free constant. In particular, for k=2,k₀=3,l₀=4,l₁=5, shape t from 6 to 7, the finite raw endpoint is +7/7200. The true BRST term has the extra overall −1/2, so in those stripped conventions the value including QE is −7/14400. The companion is nonzero and must not be discarded after the homogeneous collar has passed. Integrating the *exact* D over two distinct finite shell interpolations (linear and smoothstep) approaches the same endpoint. By §4's full Möbius pullback this signed finite endpoint is identical in the actual reversed mixed-leg chart. This supplies an explicit finite matched-transition diagnostic but does not assert that these particular shell shapes or endpoints are the ones selected by the globally sewn cyclic section. An arbitrary finite transition with mismatched lower data will not vanish.

## 5. Decision / smallest still missing physical contact

The lower neutral quartet, its Qξ radius kernels, the lower ghost projection and the correlated triple-collar logarithm are now explicit. No independent finite log coefficient remains from these tested homogeneous local collars. The absolute finite J₁ still has not been calculated. To complete it requires:

1. Specify the *actual* common cyclic five-point section on which all three PCOs move from the mixed attached-current assignment to the sewn neutral quartet, including both adjacent Eχ channels and the χχ subcollar with the same local-coordinate radius. In particular the upper and lower root coordinate differential and radial antighost must be identical on their shared boundary; the calculation here only verifies the overlap in the limiting chart.
2. Evaluate the finite transition where q/ρ and the auxiliary radius stop following the lower vertex, with QE term above, and with the simultaneous two-PCO section boundary and the lower auxiliary exchange. Match the finite local E redefinition, not only the residue. The exact diagnostic is to integrate the complete D differential and the separately derived lower E-E quartet in that transition for two cyclic orbits; their difference, including the auxiliary root map, must equal the corresponding finite upper mixed-cubic transport. A nonzero leftover after that common-map subtraction is evidence of an omitted term or of inequivalent sections.
3. Include the single mixed endpoint and the simple χχ collision and compare in one chart to the fixed-displacement BCFT target J₁/J=−2 ln α. The corner results neither fix that slope nor determine whether the same J₁ enters a different light-coordinate convention.

The relevant tree mass coefficient remains m₂+JB+AJ₁+A²v in the common action chart (here A denotes the pure auxiliary saddle coefficient, not the ghost state A of §§1–4). A separate calculation of the physical spectrum, of the associated light-field Jacobian, and of the source/flux matching remains necessary. Do not use this local corner check as evidence that the actual physical half-order has been proved zero.
