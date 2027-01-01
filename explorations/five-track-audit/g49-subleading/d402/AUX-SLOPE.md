# Mixed auxiliary source: displaced cubic and the remaining five-point seam

1 January 2027. Independent Dot calculation, not specialist-reviewed. Executable companion: check_aux_slope.py.

**Result and scope.** This attacks the order-h response of the off-shell auxiliary ξ¹ source on the w, w̄ mixed disc, not the leading mixed w²χ² quartic or the five-leg Yukawa. It uses SWY [2602.21281v1](https://arxiv.org/html/2602.21281v1) (2.14–2.16), (B.1–B.4), (A.24), (A.28), (A.37–A.40), opened directly. Earlier [XI-WALL](../d390/XI-WALL.md), [W2CHI2-WAVE](../d390/W2CHI2-WAVE.md) and [RHO-PARTNERS](../d390/RHO-PARTNERS.md) give related but distinct wall and source-mark tests. Claude's UNEQUAL-WEIGHTS on live commit 8428b747 leaves this slope uncomputed.

- **Actual off-shell displaced BCFT cubic:** exact J(h,p) = (1−2p) α^(−2h)/4 in SWY's cubic chart (w̄=0,w=1,ξ¹=∞, action sign normalised at p=0). The first displacement slope is entirely the stretched-leg local scale in this chart. A separate two-normal-current integral verifies −2 ln α in the full normal-ordered attached-picture disc in that convention.
- **Actual attached-picture radius form:** the added ξ¹-radius antighost term is an exact boundary derivative. The opposite raised-leg chart transforms to the same form by the actual Möbius map. Matching an identical cut on both sides cancels the boundary with opposite orientation. A symmetric simple χχ collision has no finite radius term. The triple ξ¹χχ corner and mixed-end transition are not separately zero; explicit finite boundary diagnostics below.
- **Physical conclusion remains incomplete:** the five-external-leg OSFT contact, with complete cyclic PCO/retained-field forest and pure auxiliary map, has not been constructed. The displaced BCFT result supplies a number to match, not a claim that this off-shell chart equals the canonical OSFT action. None of this establishes c_half=0. A reduced tree identity isolates the unknown joined mass term.

## 1. Cubic (no assumption of picture independence off shell)

R = w̄w and h = (δx)²/(4π²α′) = χ² in SWY's displaced convention. The mixed matter primaries have weight 1/2+h; their −1-picture unintegrated string vertices have weight h. The extra Dirichlet displacement is a free-boson boundary-changing factor of weight h in directions normal to the D3, independent of the four ND twist fields and their spin fields. The auxiliary c∂c∂ξ e^(−2φ) has weight zero. Its c∂c and ∂ξ derivative transformations compensate, since the unwanted c² term vanishes. Its matter operator is the identity.

In the chart w̄=0,w=1,ξ¹=z→∞, total φ-charge is −4 before the PCO. Only the e^(2φ)bη terms in X(p) can reach the disk charge −2. The matter-supercurrent term cannot contribute, even after displacement. This avoids assuming that an arbitrary picture movement leaves an off-shell amplitude invariant.

For the fixed exterior order in the script, let b be at β, η at y, and e^(2φ) at v. Wick contracting and point-splitting the derivative c(z)∂c(z) gives

    B(β) = z²(z−1)²/[β(z−β)²(β−1)]
    F(β,y,v) = B(β) [−1/(z−y)²] [−v²(1−v)²(z−v)^4/(z²(1−z)²)].

The ghost PCO is −¼(2∂y+∂β+∂v)F at β=y=v=p. The result is

    −(2pz−p−z)/[4(z−p)] → (1−2p)/4.

Action orientation at p=0, +ξ¹R/4, is fixed by reading SWY (B.2), (B.4), and the sign of its kinetic term (2.6); an overall disk convention is not inferred from a conjectured physical half-order. The opposite attachment p=1 changes sign. A formal orbit average over p, 1/(1−p), (p−1)/p leaves the displacement factor untouched; this is a local cyclic test only, not certification of the adjoining vertices.

The two maps (B.1) on w,w̄ have derivative 1/α at the two punctures. The additional primary weight in the displaced BCFT multiplies this correlator by (1/α)^(2h). More generally in a fixed conformal chart the corresponding factor is |f′_w̄(0) f′_w(0)/(z_w̄−z_w)²|^h. Thus, for J(h,p)=J₀(p)+hJ₁(p)+⋯,

    J₁(p) = −2(ln α) J₀(p).

This is a physical-input displaced BCFT disk **with specified off-shell coordinates**, not an on-shell scattering coupling. Rescaling w or ξ¹ changes the off-shell slope. If a proposed additional regular matter contribution to this same cubic in this same chart survives after subtracting the two local-scale factors, it contradicts the ghost-charge census and free-boson factorisation.

## 2. Separate two-current horizontal integral

At zero displacement the two normal currents are raised into their matter-current branch. They can be made integrated by a position antighost on each of their punctures (the η e^φ ψ branch contains no c and is killed by that contraction). The mixed ξ¹ cubic keeps its own picture changer. With fixed charts on the other legs, the matter two-current factor along the outside boundary s=ln[z/(z−1)] is f(t)=1/[2 sinh²(t/2)], per h, for separation t. This follows from the free DD chiral derivative two-point function and x̃²=8h (SWY (2.11),(2.16)); it is also the kernel in BI-TEST, but the integration here is separate.

For an exterior arc of length T and separation cut δ, integration of the ordered pair gives

    I(δ,T) = ∫_δ^T (T−t)f(t) dt
           = (T−δ)coth(δ/2)−2 ln sinh(T/2)+2 ln sinh(δ/2).

Removing the explicit 2T/δ−2+2 ln δ from the flat contraction gives the free-boson exponential normal-ordering convention. The finite value is −2 ln[2 sinh(T/2)]. This is a specified scheme, not an independent determination of an arbitrary finite subtraction. The numerical check integrates the nonsingular f(t)−2/t² instead of subtracting large terms.

Take endpoint cuts f₁(−ε) and f₂(ε) of (B.1); exterior-strip separation T=2 ln[(2α+ε)/(2ε)]. Removing the endpoint 2 ln ε of the normal-ordered BCC states yields −2 ln α as ε→0. The ξ¹ matter identity does not split the current-current contraction: Wick pairings on either side must both be included.

| α | numerical integral minus endpoint log at ε=10⁻⁷ | cubic derivative / cubic |
|---|---:|---:|
| 2.5 | −1.832581503748307 | −1.832581463748310 |
| 7 | −3.891820312396340 | −3.891820298110627 |

This verifies the **full normal-ordered current disc in the fixed chart** by integration at two stub sizes, not the contact cell after cutting the retained factorisation regions of the coincident-background OSFT action. In particular, it does not identify PCO/coordinate data for a collision of the two χ's with ξ¹. Treating ξ¹ as a BRST-closed on-shell test state or replacing the physical displaced BCC by an undressed string-field mode would not justify omitting that matching.

## 3. Radius antighost term: where it cancels and where it does not

Use ξ¹=0,w̄=1,w=∞ for the attached-w̄ ghost branch, and χ positions u,v on the D(−1) edge. Permit the auxiliary local radius to vary with log radius σ(u,v). Choose its radius tangent vector to be z dσ; a convention with a minus sign replaces σ by −σ throughout. The added antighost contracts the derivative c in c∂c: it does not vanish merely because total state weight is zero. Three-c Wick minors of the five c's (with derivative split) give position-position and radius-position ratios 1,v,−u, respectively, divided by the leading cubic ghost correlator. For this attached PCO chart the only matter pair is the free DD current-current pair; a lone normal ψ or tangent excited twist cannot contract with the other DD current in the coincident background. In units of the common current-pair factor the pullback is

    (du−u dσ)∧(dv−v dσ)/(u−v)² = du∧dv/(u−v)² + dσ∧G,
    G = (v du−u dv)/(u−v)² = −d[u/(u−v)].

Thus the extra horizontal term is exact: dσ∧G = −d[σ d(u/(u−v))]. It cannot make a bulk contribution for smooth deformations compactly supported away from all degeneration cuts. This is a direct correlator, not a BV argument based on the proposed physical zero.

For the opposite attached-w chart (unraised c at 1 rather than infinity), the same Wick minors give v(1−v),−u(1−u), hence

    G′ = [v(1−v)du−u(1−u)dv]/(u−v)².

The map z↦z/(z−1) fixes ξ¹=0 and exchanges the mixed punctures. Its derivative at ξ¹ has unit modulus, so its radius differential is the same. Pulling G′ back by this map gives **exactly G**, both components. This compares charts after normalising each by its own leading cubic. On **one shared face** with the same radius data, opposite outward orientations cancel the contribution. It does not treat two distinct degeneration faces as if they were one, or show that all their PCO changes vanish.

- Simple χχ coincidence on a flat strip, away from ξ¹: write u=1−e^(m−δ/2), v=1−e^(m+δ/2). Then ℛ := u/(u−v) = 1/2+(e^(−m)−1)/δ+O(δ). For a χ-exchange symmetric radius and common separation cut, σ(m,δ)=σ₀(m)+O(δ²). Therefore σ dℛ has a possible 1/δ term but **no constant**. The finite part is absent in this simple symmetric collar after pole removal.
- Single mixed endpoint s→−∞, other strip coordinate t fixed: ℛ→e^(−t). For a one-sided radius change t²(1−t)² on 0<t<1 the boundary magnitude is 14−38/e=0.02058123548519 (units of displayed radius form, not physical half-order). The other face with σ=0 is not a compensating copy. If adjacent cells use the same changed radius, their identical face cancels. In a physical sewn chart the radius must tend to that of the sewn ξ¹-bearing vertex; merely computing a flat inner disc and leaving a changed radius on its neighbour leaves the artefact.
- Triple corner ξ¹χχ: u=ρ, v=tρ gives ℛ=1/(1−t), independent of the small overall scale. If σ=lnρ+s(t)+⋯ and the cut is ρ=ε/q(t), the finite arc after log subtraction has a term proportional to

      −∫ [s(t)−ln q(t)] d(1/(1−t)).

  A one-sided truncated chart with radius-profile change ((t−2)(3−t))² on 2<t<3 has magnitude 25/3−12 ln2=0.01556716661399. The script confirms this exactly and by numerical quadrature. This is **not** a counterexample to a complete cyclic section with all partner cells; it is a finite control for the otherwise-hidden shape dependence of the unresolved corner.

The triple corner has a definite lower-channel origin: for raised χ, its −η e^φ ψ/4 term times ξ¹=c∂c∂ξ e^(−2φ) produces c∂c e^(−φ)ψ at leading order, since the η∂ξ double pole cancels the e^φ e^(−2φ) double zero. The strip b₀ removes derivative c, leaving the retained χ state. Thus there really is a neutral ξ¹χ→χ channel before summing symmetric/cyclic PCO weights. It is the same channel responsible for the quadratic log in the pure-sector ξ¹ kinetic term in UNEQUAL-WEIGHTS; it cannot be dropped because the χ's are translations.

**Smallest missing calculation.** Use the two sewn neutral cubics inside that triple blob, their common cyclic PCO orbit and actual external-ξ¹ radius on the adjoining mixed vertex. Evaluate retained χ exchange and the one/two vertical segments with the same ℛ arc, including local ξ¹ coordinate redefinition. This identifies the precise shape-dependent integrand to offset. Merely matching −2 ln α or the log residue does not determine s(t)−ln q(t). The separated vertical term can also be nonzero because Qξ¹≠0; a complete arbitrary-PCO displacement needs the off-shell BRST term, not only symmetry of the disk.

## 4. Which effective-action quantity this leaves open

Take SWY action units, R=w̄w and C=C_D². At tree level the pure auxiliary sector through the required terms is

    C[−(1+zh)ξ²/4 + (t₁h+t₂h²)ξ],
    ξ₀=A h+B h², A=2t₁, B=2t₂−zA.

Disk vertices involving at least three pure ξ¹'s and no χ,w have insufficient φ-charge: n−2 PCOs add at most 2(n−2) to −2n, leaving at most −4. Thus no constant ξ³ contact is included under the same disk/ghost convention. The displaced sector can have t₂ and z, neither fixed by that count.

Write the piece of the same matched action linear in R as

    R[m₁h+m₂h²+(J+J₁h)ξ+vξ²].

Here v is the **action** coefficient of ξ²R in the same chart, not a loop row or Taylor-normalised coefficient. Substituting pure stationary auxiliary value (or taking the derivative of full stationary action with respect to R at R=0) gives

    (m₁+JA)hR + (m₂+JB+AJ₁+A²v) h²R.

This fixes signs directly using SWY's negative auxiliary quadratic term. J=+1/4 for SWY's w̄-raised chart. D390 XI-WALL's v involves its own strip boundaries/retained pole, so it cannot be pasted into the formula in a different chart. For A=−a (shifted pure cubic), the displaced BCFT slope J₁=−2J ln α would contribute +a ln α/2 to the second coefficient **if** matched in those units; it is not an independently determined physical contribution. The local m₂, pure source B and quadratic mixed auxiliary response v must all be transported with it. Separate auxiliary Gaussian fluctuation and annulus rows are not part of this tree substitution.

The script verifies that the h²R coefficient is invariant under a general affine auxiliary jet ξ=(1+ℓh)η+bh+ch² with induced changes of all four coefficients and the pure saddle. For example J₁′=J₁+ℓJ+2vb, m₂′=m₂+Jc+J₁b+vb², A′=A−b, B′=B−c−ℓ(A−b). Omitting partners can fake a finite or log-dependent mass correction. A separate rescaling of w affects R and the light Jacobian, so the identity does not establish that transport. Since h~g_B^(1/2) and R~g_B^(−1/2), this joined h²R term matters directly at half-order.

## Decision

The displaced cubic and fixed-radius two-current calculation supply a matched-chart target. The attached-radius differential is exact and its reversed chart consistent; that eliminates independent interior radius dependence. The triple collision and transformed mixed auxiliary contact have not been completed. We have not proved the joined mass term vanishes in the physically calibrated common chart, whether it is removed by a common w redefinition, or whether the filled-in partners affect the flux-marked four-photon result. This is useful to SWY's finite-density matching programme; it is not a proof of the physical half-order or a new protection theorem.
