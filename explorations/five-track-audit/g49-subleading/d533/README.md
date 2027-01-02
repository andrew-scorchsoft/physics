# D533 — all five active omega directions on the leading charge-one phase patches

2 January 2027. **The specific five-dimensional charge-one active, gamma-free omega space of the D502 period referee is covered by the W-phase-patch transport of D532. Four directions have identically zero Hamiltonian vector on the complete W-only gauge-fixing Lagrangian. The fifth is precisely the constant bosonic omega whose overlap/source contact and joint W/χ bounds were established in D532.** This is a finite leading model result for a specified, co-transported gauge quotient. It does not show that the physical MSV divided string integral, spectator calibration or full source transport actually is this quotient.

Use D502 [period referee §3](../d502/referees/period/REPORT.md) and its `real_uniqueness.py`, D532 exact active W phase patches and actual marked leading SWY measure, D529–530 actual mass-stub companions. Primary normalizations: SWY [2602.21281v1](https://arxiv.org/pdf/2602.21281v1) (2.8–18),(2.26),(3.3); Sen [2012.11624](https://arxiv.org/pdf/2012.11624) §6.4 and [2101.08566](https://arxiv.org/pdf/2101.08566) (3.13–16); MSV [1907.10632v2](https://arxiv.org/pdf/1907.10632v2) §4. Standard BV and representation theory applied to this concrete active direction space, no priority claim.

## 1. Independent census and exact match to the actual D502 five directions

At gamma=0 with F inert, the D502 referee's generators of ghost number -1 and weight 6 have three types: ordinary field maps, c c* parameter rescalings, and one c times a quadratic antifield (omega). We address **only** this last subspace of the active charge-one light multiplet, after the auxiliary reduction used in that referee. Its field/content table is:

| physical fields | parity, weight | charge | conjugate BV dual |
|---|---|---|---|
| w, b=barw (doublet) | even, 1 | +1,-1 | ws,bs odd, 3 |
| χ in normal 6 | even, 1 | 0 | xs odd, 3 |
| μ,barμ (m,n) | odd, 3/2 | +1,-1 | ms,ns even, 5/2 |
| λ (l) | odd, 3/2 | 0 | ls even, 5/2 |
| c | odd, 0 | 0 | cs even, ghost -2 |

The actual SU(2)×SU(4) representations in the engine have ws,bs in the dual tangent doublet; both m,n in the fundamental normal 4 and ls in the tangent doublet × normal 4, ms/ns in the conjugate normal 4. χ_AB is the antisymmetric pair of lower normal indices (6). This is the complexified polynomial basis; real contour compatible combinations are a real form of it.

A direct enumeration does not require the referee's rank calculation:

* Two weight-3 odd antifields account for all six units of weight; no remaining field. Only the charged-opposite tangent ws·bs singlet occurs. χ*χ* lies in wedge²6=15, not a singlet, because the χ duals are odd. Other pairs fail charge or representation.
* One weight-3 and one 5/2 antifield leaves 1/2 unit, but there is no such positive-weight field at γ=0; parity also fails for the ordinary c-quadratic monomial.
* Two weight-5/2 even antifields need one weight-1 bosonic field. For λ*λ* the symmetric square of 2×4 is (3,10)+(1,6); χ contracts the 6 once. μ*barμ* has one antisymmetric normal 6 that contracts χ. The mixed odd-field dual with λ* has one normal singlet and contracts the charged-opposite w or b tangent doublet. All other pairs fail the invariant normal/tangent representation or charge condition. There is no room for the weight-2 photon F, g, or additional antifield/field factor in any of these omega monomials.

Consequently exactly five invariant tensors (up to normalization) occur in the specified complex:

    K_W  = c(ws1 bs0 − ws0 bs1),
    K_λλ = c Σ_(A<B) χ_AB (ls_0B ls_1A − ls_0A ls_1B),
    K_μ  = −c Σ_(A<B),C,D ε_ABCD χ_AB ms_C ns_D,
    K_b  = c Σ_a,A b_a ns_A ls_aA,
    K_w  = c Σ_a,A w_a ms_A ls_aA.                         (1)

Independently generated polynomials have 2,12,12,8,8 monomials respectively; exact raising and lowering tests under both groups pass. Re-running the actual D502 `real_uniqueness.py` gives 30 gamma-free generators (23 ordinary, 2 parameter, 5 omega), with the five sectors exactly `c ws bs`, `x ls^2 c`, `x ms ns c`, `b ns ls c`, `w ms ls c`. The additional comparison against `coh.invariants(12,-1)` verifies each actual tensor is exactly a scalar multiple of its independently constructed polynomial in (1), not merely the same sector count. No rank target or response value is used to build them.

All five ΔK vanish identically in the actual flat canonical BV background: K_W is constant in physical fields; the remaining coefficients depend on χ,w,b but none has the corresponding paired bosonic antifield; none depends on m,n,l or c*. They also do not use nonminimal variables. This is a termwise zero, not a cancellation after integration. Because all five contain the same single odd c and no c*, K_i K_j=0. The BV second-order identity for Δ then implies their mutual BV brackets vanish. This gives no additional field-dependent trace or mixed omega contact from combining the directions. In the physical normalization it is the same flat kinetic/BPZ duality used in D532; the power-counting field rescalings do not alter this structural zero.

## 2. Four generators fix the entire W-only phase-gauge Lagrangian

As in D532, choose either patch W_i=x_i+iy_i, x_i>0, `f_i=y_i`, with one odd antighost barc and even multiplier B. The nonminimal gauge fermion is Ψ_i=barc f_i(W); it is independent of the physical odd fields, external sources and χ. The graph L_i has w,b duals proportional to barc, c*=0, χ*=0, μ*=barμ*=λ*=0, B*=0 and the standard barc* proportional to f_i. No extra ghost is integrated to fix the spectator because the spectator is not a dynamical charge-one integration variable. In particular the even duals of the physical odd fields are zero even before Berezin saturation.

Each K in {K_λλ,K_μ,K_b,K_w} contains **two such vanishing even antifields**. Restriction to L_i therefore gives

    K|_L_i = 0,    dK|_L_i = 0 (full first jet).              (2)

The second equation means every ambient derivative is zero at the graph, not just its tangential derivative. Differentiating either even odd-field dual leaves at least the other; differentiating a bosonic coefficient or c leaves both. All derivatives with respect to the nonminimal pair, χ*, W*, c* or external-source variables also vanish. The exact fixture checks every field and dual (including c,barc,B) for all four polynomials. Since the full odd symplectic form is nondegenerate, (2) says the Hamiltonian vector is **zero pointwise** on L_i. This is strictly stronger than the tangent-vector statement K|L=0: it fixes the actual coordinates and duals on the graph, and pulls back any function to the same value there. ΔK=0 is already exact globally, so there is no quantum density correction in these four directions. At first relative order

    [(S,K) − g ΔK]|_L_i = 0,    [(O,K)]|_L_i = 0          (3)

for the extended action and any co-transported mark O restricted to the same graph. The formal canonical flow itself fixes L_i pointwise. Its induced tangent Jacobian on that graph is the identity; this is not an assertion that the ambient BV derivative in normal directions is the identity.

Thus neither an odd-field/source Wick correction, a ghost/FP modification, a patch derivative nor a new χ or W boundary estimate is needed for these four transformations. Equation (3) is before integration in the odd, normal, radial and angular variables. It includes the actual χ μbarμ and λ w μ Yukawa terms in SWY: they cannot supply a nonzero value in (3) just because they contain odd fields, since it is the first jet of K, not a truncation of S, which is zero. Similarly no extra source term appears on differentiating in F at inert γ=0, with fixed graph and source coordinates, since K and Ψ_i are independent of F. This statement concerns the active canonical transformations, even if individual terms of the full extended action have nonzero antifields before restriction.

For an external spectator z left as an external field/dual pair and not included in (1), none of these generators or K_W changes its coordinates or its ghost label. More directly at zero active antifields all of (1) and all their first jets vanish (including K_W). Thus varying the external z*, z or c in the spectator row while retaining its active body background cannot uncancel a changed spectator rate from these **active** maps alone. They induce no map on the normalized spectator source coordinates. This observation is about these five directions only, not the spectator's own omega generator of D530/D532 or the physical raw-vs-Haar map. In particular it does not infer that the probe is physically normalized to all orders.

## 3. The whole active five-dimensional space and the actual marked measure

The remaining K_W is D532's constant charged real bosonic bivector (up to an arbitrary constant coefficient). Its first jet on L_i is in general nonzero; (K_W|L_i=0) is not the proof. Let Ω_W=L_W J with arbitrary real parameter L_W and J(x,y)=(-y,x), w=x+iy. The common normalized mass-stub candidate D532 selects L_W=logα, but invariance of the active omega line does not require this value. The actual right Hamiltonian vector on the gauge graph is δx_i=-L_W barc c in the active-pullback convention; ghost c, odd physical coordinates, χ, nonminimal variables and all other duals on the graph are unchanged. It is tangent to the graph, has unit induced Berezinian, and changes the raw FP/observable insertions. Since the other four directions vanish pointwise on this graph, the flow restriction for any sum of the five is exactly this one. Their mutual brackets also vanish as proved in §1.

Use the actual co-transported invariant partition θ_i=|W_i|²/u, u=barW W, on u>0. D532 gives, including source transport of O with the action (ρ=e^-S O),

    δI_frozen = L_W Σ_i ∫_slice θ_i ∂xiρ
              = -2 L_W ∫ [d⁴W/(2π)] ρ/u,
    δI_θ      = +2 L_W ∫ [d⁴W/(2π)] ρ/u,
    δI_all    = L_W Σ_i ∫_slice ∂xi(θ_iρ)=0.                (4)

Transport ordinary radial cuts and other test functions as insertions too. A frozen partition would not give the invariant result; one needs precisely this overlap contact. The other four omega maps have no such frozen-partition defect: even its Hamiltonian derivative vanishes pointwise. Thus the required patch contact for the entire active space is one scalar linear functional, supported only on the K_W line.

This is not a generic boundary theorem asserted without checking the actual leading integral. SWY (2.26),(3.3) odd saturation u⁴, real normal Gaussian ∫d⁶χ e^-χ²u=π³/u³, quartic a u² with a=1/(16C_D)>0, and homogeneous physical leading F^j tensor marks give radial u^{2+j}e^-a u² du, j=0,2,4. The D532 actual joint derivative estimates make the small-u surface O(ε^{2+j}) and large-u boundary zero, with integrable inverse-u patch coefficient. Thus (4) applies to each of these **actual leading** marked coefficients, with frozen ratio -L_W 4√a/√π times (1,2/3,8/15). All four other directions evaluate to zero even before invoking that bound, so they cannot require new stronger simultaneous χ/W estimates. For a different odd/source polynomial with weaker saturation the nontrivial K_W direction may need new estimates; (3) itself remains pointwise. No unexpanded higher-order string effective density or arbitrary source family is being bounded.

Consequently the entire five active, gamma-free omega space identified by the referee is explicitly invariant at the target first relative order **for this finite leading gauge-patch quotient with all physical body marks/partition co-transported**. This narrows the referee's named active-omega assumption. It does not derive that the actual MSV-to-SWY gauge division implements that quotient, or the separate spectator omega invariance if the calibration z is left external, or the matching of a physical spectator period/source to the transported quotient. D532 §4 identifies that residual force/source contact, D528 actual ghost-parameter frame and D506/D508 homogeneous-versus-localized scalar source obstruction remain. Nothing here extends the census to gamma-dependent, D3 source-antifield, higher-loop, all-rank or new auxiliary chart generators. If the physical joint action is the exact D502 weight-six class, this addresses only its specified active omega sector in the stated transported finite model. No complete H2 or c_half verdict follows.

Reproduce `python -B check_active_omega.py` (stdlib, independent exact tensors, 40 raising/lowering checks, every paired Δ and every restricted first derivative, radial diagnostic). Optional `python -B check_active_omega.py --compare-d502` compares each to the actual D502 invariant basis, requiring python-flint, or pass the path to D502/blind after this flag. D532's `check_phase_patch.py` supplies the nonzero W-line/partition sign and exact radial fixture. No specialist review or external contact.
