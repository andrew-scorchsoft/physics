# The collision region at finite string width

**Result.** The localised real integral has the H1 weak-coupling limit for a class of disk actions much larger than the homogeneous model. The proof covers the full growing ball in rescaled variables, including its intermediate cluster scales. Even on flat valleys there is no need to bound the string Pfaffian by the leading Pfaffian or impose an exact shift symmetry on the nonabelian odd fields.

This is a theorem about a specified local integral. Its application to an off-shell string chart requires the hypotheses below. It does not select the global contour. See [D308](../../g49-physical-action/d308/README.md) for the flat-valley problem, [G49 B1](../../g49-all-k/PROOF.md) and its [native estimates](../../g49-all-k/native/B0-B2-CONVERGENCE.md) for the cluster charts. Take fixed k throughout.

## 1. Hypotheses in physical variables

Put ε = C^(−1/4), C = π³/g_B. Absorb constant field rescalings into the metric and the leading action. Denote by X the ten adjoint bosons, by w the mixed pair and by Ψ, μ the adjoint and mixed odd variables in **order-one matrix units**. Remove the four common parallel and eight common chiral modes first. In a physical disk vertex their arguments are

    x=εX,   u=εw,   ψ=ε^(3/2)Ψ,   ν=ε^(3/2)μ.

The exceptional Gaussian is already eliminated. The real prequotient slice contains Hermitian x and conjugate mixed bosons. Divide by the full compact gauge group with constant Haar factor, or include any smooth gauge conversion in the density. Work with a bounded cutoff in the physical bosons, supported in a sufficiently small fixed ball of radius ρ and identically one near zero.

Take a disk exponent −ε⁻⁴ F(x,u,ψ,ν) after removing the classical action. Assume the following on that ball.

* F is even and polynomial in odd variables, with C⁵ component functions and bounded derivatives. The ordinary weight-four terms at zero (bosons weight 1, odd fields 3/2) are [H1](../../g49-physical-action/README.md). The pure DD part is Spin(10) invariant in the Euclidean component algebra. The full action has the rotations Spin(4) × Spin(6) and gauge covariance. These apply before eliminating the centre modes.
* Use the single-boundary Chan–Paton rule. On block-diagonal adjoints the pure disk is a sum of the same disks on the blocks. At exactly one mixed pair its coefficient is block diagonal with the same restriction property. Allow general regular terms with at least two pairs. Variations at a central background carry a single cyclic trace or one open colour word between the mixed ends. For at most two adjoint variations of a pure disk the colour factor is unique, with signs from permuting odd coefficients.
* The pure one-colour bosonic potential is constant. At a common DD displacement along the D3, the one-colour mixed boson Hessian and its first derivative in displacement vanish, and the mixed odd mass vanishes. These zeros must hold along the family.
* Additional factors of order ε⁰ or higher, including the remaining measure and loops in a hard expansion, have bounded coefficients in physical variables with the prescribed compact limit. No integrated Taylor interchange is assumed.

For the on-shell translated boundary theory a constant DD position is an exact modulus. A parallel translation changes the free embedding field by a constant and leaves the Neumann ends, twist weights, BRST operator and picture insertions unchanged in translated coordinates. The mixed kinetic terms from [SWY v1](https://arxiv.org/pdf/2602.21281v1) (2.11), (2.14–17), (4.7) depend on |δx⊥|² and a Clifford matrix linear in δx⊥. Thus the required one-colour zeros hold for every parallel position. An invertible regular change of basis preserves the zeros, including the first derivative of the quadratic boson mass. A Schur complement at the stationary background does so if the eliminated block is invertible and all null directions project isomorphically to the retained block. Indeed solving the heavy linear equation identifies the two kernels, and differentiating the reduced quadratic form evaluates the full first variation on these solutions. These facts do not establish the existence of one uniformly regular string-field reduction over the ball.

## 2. A weaker weight for the diagonal fermions

Use the hierarchy of G49 B1 at zero FI. At a near/far split with p near and q far children put m=p+q−1. At a pure adjoint split put m=number of children minus one. Denote each large dyadic scale by s at its own node. P denotes a polynomial allowance in the rapidly suppressed variables, with any fixed finite degree and exponential slack.

For coefficient extraction in the Grassmann algebra assign **costs**, i.e. substitute the following scales times new exterior generators of unit norm.

| Component | Cost |
|---|---|
| Adjoint off-block at s, mixed odd at first far ancestor s | s^(−1/2) |
| Relative chiral trace at s, lifted far trace at s, relative traces within a pure subtree at s | s |
| Remaining variables | 1 |

Only the second row changes from the B1 cost s^(3/2). The top coefficient in the original variables is the scaled coefficient divided by the product of costs. The change loses a factor s^(1/2) per low trace. Thus if scaled coefficients are bounded by P with bosonic suppression, the net shell estimates become

    near/far    s^(−8m−6q+(8m+8q)/2) = s^(−4m−2q),
    pure        s^(−14m+16m/2)       = s^(−6m).

These powers include volumes. A solitary far child is allowed even when k=1. Its exponent is −2. All other roots have exponent at most −4.

At a near node subtract its common parallel boson and chiral odd centre. At a pure node subtract the ten and sixteen centres. Write y,τ for these physical common values. The common odd components from ancestors have cost at most O(ε^(3/2) R) = O(√ε), where R is the largest scale or 1, using εR bounded on the ball. The same holds for any included node trace. Within a near node all remaining transverse centres and lifted odd traces belong to this or smaller scales. With z=εs the bounds in physical coordinates are

    |τ| ≤ const √z,    boson variation O(z),    odd variation O(z^(3/2)).
    off-block boson O(P z/s²),    off-block odd O(z^(3/2)/s²).
    mixed boson O(P z/s),          mixed odd O(z^(3/2)/s^(3/2)).

For components entering a far child at this node the last two costs improve to O(P z/s²), O(z^(3/2)/s²). All odd bounds refer to norms of coefficients in a fixed exterior algebra. For example an internal relative trace costs ε^(3/2)s ≤ z^(3/2), whereas an inherited common trace can be larger. For the bosonic off-block use the shifted Gaussian variable of G49 and the O(|w|²/s) shift. P can absorb the latter. No bound on an inverse light eigenvalue is used.

## 3. Why these costs suffice

Expand around the commuting common boson y. Count each common odd τ with weight **1/2**, each fluctuating odd with 3/2 and each fluctuating boson with 1. All terms below four vanish, including at nonzero y.

**Pure disk.** At a common physical point the abelian action with 2, 4 or 6 odd arguments is zero. The stabiliser Spin(9) of a nonzero vector has no singlet in those exterior powers of its 16. At zero the same subgroup suffices. Use doubled spin weights (±1,±1,±1,±1), doubled Weyl vector (7,5,3,1), and sum the weight multiplicities at ρ_W−wρ_W with the determinant sign over signed permutations. Degrees 0,2,4,6,8 give 1,0,0,0,1. We allow the eighth-degree term. The lower abelian coefficients vanish as functions of y and hence so do their derivatives. With at most two fluctuating entries the colour rule transfers this result exactly. Odd derivatives use independent Grassmann test directions. For three fluctuating entries below weight four the only case is three bosons and no common odd. The abelian result removes the symmetric trace. The antisymmetric trace would require an invariant three-form at y. There is none under Spin(9) on 1 ⊕ 9. Four or more entries already have the required weight.

**One mixed pair at a near node.** At τ=0 the low terms are the mixed masses and the first bosonic displacement derivative, fixed above. A mixed boson pair with two τ, and one mixed boson with one mixed fermion and one τ, exhaust the additional even cases. Neither contains a Spin(6) singlet. The chiral τ and both orientations of ν are in the same 4 of SU(4) in SWY (2.14), (4.1), (4.7), and y is parallel. With a single adjoint variation the ordered colour product is unique. Higher mixed valence needs no test.

In particular the proof allows an interaction with two common odd variables and three fluctuating bosons. Its coefficient may be nonzero and is still bounded in this counting. This avoids assuming an all-orders nonlinear Goldstino shift of the nonabelian fields.

## 4. Telescoping down the tree

At each split set the adjoint off-blocks between children to zero. For the pure disk the difference contains at least two off-block factors. A single one cannot close the colour path. Taylor's formula along the off-block segment makes this statement valid also for a nonpolynomial function. For the one-pair part the difference has at least one off-block factor, and each mixed end saves at least one inverse power of s. At zero off-block the pure disk goes to the sum of child disks. The one-pair part passes separately to each near child. For a far child stop its one-pair term **here**, since the two far ends together save four inverse powers of s. Its pure part continues down the pure subtree.

In each stopped term and each difference one thus saves s⁻⁴ relative to the nominal z-weights. Section 3 supplies z⁴, so that ε⁻⁴ z⁴ s⁻⁴ = 1. More explicitly, first extract the indicated one or two off-block factors by the integral remainder formula and the pair by differentiation at zero mixed fields. For fixed odd labels Taylor-expand the remaining smooth coefficient in boson deviations to the first order at which the combined weight reaches four. Lower derivatives vanish by §3. The required total number of boson derivatives is at most four. At a leaf of size r≥1 use z=εr without an off-block gain. The resulting O(P r⁴) is harmless against the quartic leaf bound. Higher mixed valence is bounded directly since u=O(εP), ν=O(ε^(3/2)) and ψ is bounded in scaled norm. This proves a polynomial bound for every nilpotent action coefficient. The exponential of that part terminates at fixed k.

**The even exponential needs a separate estimate.** Write V for the H1 bosonic potential at zero FI and B=F_even−F₄, where ‘even’ here denotes the body with all odd arguments zero. Fourth derivatives of B are O(ρ) on the ball. The same lower jets as in §3 vanish, since the H1 bosonic polynomial itself has the required centre properties. In order-one variables let Y be an actual adjoint off-block before the near shift. The estimates above, retaining the explicit bosonic factors, bound ε⁻⁴ times the relevant remainder by a constant times

| Contribution | Bound after extracting ρ |
|---|---|
| Pure difference | s²‖Y‖² |
| One-pair difference | s‖Y‖‖w‖² |
| Far one-pair stop | s²‖w_far‖² |
| Higher mixed valence | ‖w‖⁴ |
| Leaf | r⁴ |

For example in a pure difference the two derivatives on Y leave two small deviations, bounded by (εs)² times the fourth derivative bound. A one-pair difference needs only one more deviation. In the leaf estimate include the local mixed norm in r if present. The square of the G49 near shift times s² is bounded by a constant times ‖w‖⁴. Apply Young's inequality to the second line and G49 B1a–b to the sum, including ‖w‖⁴ ≤ const V. This gives

    |ε⁻⁴ B| ≤ const ρ (1+V).

The constants are independent of the hierarchy and ε for fixed rank. Shrink the physical ball once. The actual bosonic modulus is bounded by const exp(−V/2). This also justifies using polynomial slack in §2. Neither an exponentially large correction on a valley nor a zero of the leading Pfaffian has been discarded.

## 5. Source and limit

With any fixed polynomial in framing variables the absolute tail after Berezin integration is O(L⁻²) for R>L≥1. With two additional parallel matrix factors the same bound holds. Indeed on the solitary far root the parallel matrices are traceless and live at the next scale. Its pure subtree has exponent at most −6 on a split and exponential suppression at a leaf. For every other root two powers cost at most R² against R⁻⁴ or better. The number of hierarchies is finite. This proves uniform integrability for the two H1 observables of [D371](../d371/README.md), including the oriented quadratic displacement tensor without any division by |T|.

There is a stronger version for unexpanded local sources. Strip the common odd orbit as in D371 so that the external waves are dotted and contribute one field strength each. Assume regular gauge-covariant hard source coefficients with the matched fixed-moduli limit of [D371 CENTRE](../d371/CENTRE.md) and [D375 DISK](../d375/DISK.md). Require covariance under Spin(4) × Spin(6) for the source and measure. Treat each momentum coefficient through two additional powers as smooth in physical fields with bounded derivatives through fourth order. Use the following disk topology.

* A disk with j photons that touches the instanton carries ε^(2j−4) and at least two mixed ends. A term of annulus order or higher carries at least ε^(2j) and may lack those ends. This includes a local matched vertex only when it obeys this counting. External leg dressing and remaining continuum sewings are separate matching questions.
* A single-leg coefficient with extra momentum vanishes for a bare mixed boson pair at zero adjoints. A lone dotted triplet or scalar cannot contract the symmetric undotted spinors of a null momentum. This uses on-shell gauge covariance of the converted coefficients. Exclude inverse momentum factors here.

Thus each normalised mixed single is O(P). A single carrying an extra momentum is O(P εR). Indeed a deviation of a boson costs εR, a mixed odd replacing a boson costs √ε and requires a second odd insertion, and two adjoint odds cost at most ε³R². Higher mixed valence costs at least ε² more. On a solitary far root each mixed end has the extra factor R⁻¹ relative to ε, including odd ends because ε^(3/2)R^(−1/2) ≤ const ε/R. On that root it is enough to bound each whole single by O(P/R²), also valid for an annulus single.

At the marked order divide by ε². A joined disk with two photons already supplies this power. Higher joined orders and all annulus contributions satisfy the same or a better total count. With four singles and two extra momenta on distinct legs the bound is O(P R²). On the solitary far root use the improved bound for either unmarked single to absorb R². Both extra momenta on one leg give zero **after rotation averaging** on an invariant domain. After the common orbit is removed all other waves carry only dotted indices. The symmetric pair of identical undotted momentum spinors has no singlet. Use an invariant ball and invariant outer shells for this assertion. No absolute bound on an unprojected zero is needed.

The same O(L⁻²) tail now holds for the surviving marked terms. On any fixed compact set the ordinary Taylor expansion gives the H1 action and the specified leading source. First truncate at L, take ε to zero and then remove L using the uniform estimate. This proves the asserted local limit with the physical ball kept fixed. It also allows uniformly regular families of regulators having these common bounds and compact limits. A bare fermion mass changing the low jets does not qualify.

## Scope

The result removes a specific exchange-of-limits assumption from the collision contribution within this class. It needs neither exact FI localisation for the full string action nor a field-level-uniform Taylor series. A growing number of eliminated modes still requires uniform bounds on the **reduced** coefficients. The exterior of the physical ball, the multiplicity and orientation of that ball in the full cycle, global sewing and possible changes of chart on a noncompact family are untouched. [check_local.py](check_local.py) verifies the finite character and counting steps.
