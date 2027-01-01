# D388 — explicit mixed two-soft disk ghost and vertical source forms

**Status:** actual compact ordinary mixed two-BCC disk ghost/PCO form, explicit one- and two-fiber primitives and the compensating direct QW double-vertical terms, with connected two-W lower-form identity. No full physical two-soft RR-potential/metric/exceptional coefficient and no specialist review. The forced mixed disk W² topology identified in D386 SOURCE-CENSUS requires actual marked vertical forms; a horizontal ghost-dilaton theorem alone is not enough.

## 1. Chart, state normalization and degree

Use disk UHP boundary with two conjugate mixed NS ground BCCs u,v, fixed distinct real points (one may take u=0,v=1). Two closed scalar positions are p and q, with images p*=bar p and q*=bar q. Use the last real SL(2,R) freedom to choose |(q−u)/(q−v)|=1 (for u=0,v=1, q=1/2+it). Moduli are `(t,p,p*)`, with `q=q(t), q*=q*(t)`, local germs linear; compute chiral forms before pulling back `p*`. Define q'=dq/dt, q*'. One may choose the overall antighost orientation by taking `B_t=q' b_q+q*' b_q*` (local contour b action +residue). Reversing the common contour orientation multiplies the related forms together. Actual field normalization and ordered CP phases are those of SWY [2602.21281v1](https://arxiv.org/pdf/2602.21281v1) (A.22–29),(B.3), with the actual BCC twist/spin fields. No identity equates the off-shell physical two-soft source with a generic background variation.

Let the first ghost-dilaton repair in picture (0,0) be `D'=D+QW`, `W=c(p)∂φ(p)−c(p*)∂φ(p*)` in the folded coordinate, from Mamade [2612.39804v1](https://arxiv.org/pdf/2612.39804v1) (4.2–5). φ is the worldsheet superghost. The other ordinary physical NSNS source is still in (-1,-1) picture with actual matter polarization and ghosts `c(q)c(q*) e^-φ(q)e^-φ(q*)`. The ordinary symmetric RR field-strength alternative has (-1/2,-1/2) and the actual spin correlator. Distinguish it from the auxiliary constant RR potential; no inverse momentum is assumed. With the W leg and the other source, two NS BCCs total ghost number 5 (W1, closed2, BCCs1+1); W primitive degree is 2, QW marked form degree 3. Disk anomaly is three c's; with k PCO fibers the corresponding degree-two primitive contains 2−k base b's. A single chiral W component has c at p but none at p*. These counts and the fixed chart determine which base wedges survive.

The NSNS other source gives total φ charge −4 from its two halves and the two unraised BCCs, so exactly two PCOs remain when W is (0,0). The RR other source gives charge −3, so one PCO remains. In the all-attached ordinary charts, both external BCCs raised in NSNS case (one in RR case) must be their matter branch: each extra raised ghost branch would give charge above −2. In the free chart we use the **actual** SWY X=c∂ξ−e^φ G_m/2−e^{2φ}∂η b/4−∂(e^{2φ}η b)/4. The decorated fiber is `X(a)−da ∂ξ(a)` (Sen–Witten [1504.00609](https://arxiv.org/pdf/1504.00609) §2, and MSV [1907.10632v2](https://arxiv.org/pdf/1907.10632v2) (2.4–6)). Retain both differentiated ghost terms. All expressions below include actual charge and bc/ηξ contractions; common BCC matter, other scalar matter, stretch, normalization and prime powers will be carried as spin-independent factors, not evaluated as vacuum correlators.

## 2. Ordinary attached chart: exact current times the actual single-source form

For NSNS other source and both PCOs attached to BCCs, the only allowed raised matter branch has φ charges 0,0 at u,v and −1,−1 at q,q*. Thus at the W descent the ghost current is

    J_NS(p)=1/(p−q)+1/(p−q*).

For ordinary RR other source and one PCO attached at u, charges are 0 at u, −1 at v, −1/2 at q,q*. Then

    J_RR(p)=1/(p−v)+1/[2(p−q)]+1/[2(p−q*)].

These are direct UHP φ OPEs, not a genus-one theta current. There is no ordinary one-vertical ξ component in these attached charts; in particular the RR case has no charge-allowed ξ even when the remaining PCO is free, because all vertices unraised before that PCO then have total −3. This observation does not extend to an asymmetric RR potential representative. The local b_p removes W's c and leaves j=∂φ; B_t descends the other closed source. Consequently, denoting by Ω_one^(1)(t) the *actual* single-source disk one-form with its attached BCC matter factors and physical other scalar at q,q*, the W primitive factorizes exactly in the shared linear coordinate:

    Ω_W^(2) = Ω_one^(1) ∧ [J(p)dp − J(p*)dp*],                (1)

with common closed-source orientation/normalization understood. No other base wedge survives without a c at p*. The local derivative of (1) is zero away poles (t derivatives wedge with Ω_one; the holomorphic current has no p* derivative). On the compact separated BRST-closed h=J=0 chart the MSV contour identity therefore sets the local QW three-form to zero. This does not discard the relative fiber boundary contacts, nor imply Ω_one equals a constant derivative.

For either current, the normalized relative residue sum in the fixed UHP frame is 2. At an excluded clockwise half-circle around a real puncture the folded current integral divided by 2πi is −res; at a clockwise interior circle around q the p* reflection has opposite orientation and the current difference gives −2 res_q. Thus in NSNS case the interior q collar alone gives −2; in RR symmetric case the real v collar gives −1 and interior q collar gives −1. On the outer arc at infinity in the same flat frame J~2/p, giving +2; on real boundary tangential p,p* motion cancels. These are relative **W-representative** current contacts, exactly proportional to the same single-source row, not an extra physical Euler coefficient or a physical two-wave amplitude by themselves. The other puncture collision, inverse-momentum RR source and actual lower-sector collar normalization still have to match. On a compact coordinate at infinity the phase/local-germ change must supply the corresponding term; no local-coordinate-independent omission of the outer contribution is allowed.

## 3. One remaining free PCO with u already raised: complete NSNS ghost components

For W(0,0) and ordinary NSNS other source, keep PCO at u attached, move the other PCO a. There are two horizontal allocations: u matter (φ0), a matter (+1), or u actual ghost `−η e^φ O_NS(u)/4`, a ghost c∂ξ (φ0). Only the latter supports a vertical ξ (the former total φ −3). The ghost branch has total φ−2 with charges +1 at u, −1 at v,q,q* and current

    J_G(p)=−1/(p−u)+1/(p−v)+1/(p−q)+1/(p−q*),
    K(a)=1/(u−a).

The matter fields are now the **bottom** BCC at u,v and actual other NSNS matter at q,q*, so their common product differs from the raised-matter component of (1). The common φ factor is `(u−v)(u−q)(u−q*)/[(v−q)(v−q*)(q−q*)]`, the actual ghost −1/4 included. Denote by C_G the resulting common normalization and matter/φ correlator, with the c and ηξ factors stripped. Let `V(A,B,C)=(A−B)(A−C)(B−C)` denote the ordered three-c determinant. In the ordered convention with ghost c(a) first, then c(p),c(v),c(q),c(q*), the horizontal local b_p,b_t contractions give

    H_bc(a)=−q' V(a,v,q*) + q*' V(a,v,q),
    V_t(p)= q' V(p,v,q*) − q*' V(p,v,q).

With the relative decorated sign X−da∂ξ (a single common phase assigned to C_G), the entire ghost-only degree-two primitive in the chosen holomorphic W component is

    Ω_W,G^(2) = C_G J_G(p) K′(a)
      [ H_bc(a) dt∧dp − V(v,q,q*) da∧dp − V_t(p) da∧dt ].    (2)

For instance, b_p in the horizontal ghost form crosses the c(a) to remove c(p); b_t then contracts c(q) or c(q*) with opposite signs. In the b_p one-vertical form c(a) is absent and b_p removes c(p), leaving the constant normalized Vandermonde V(v,q,q*); in the b_t one-vertical form c(p) stays and gives V_t. No b_p* contraction occurs for this W component. The finite fiber primitive is obtained by integrating K′(a), i.e. use `ΔK=1/(u−a₁)−1/(u−a₀)` with the two displayed base one-forms and orientation. The exact common endpoint finite term is nonzero generically, even though proper co-moving attachment is regular.

* Attaching a=v (v fixed): H_bc(v)=0 and da=0.
* Attaching a=q(t): H_bc(q)=q' V(v,q,q*), and da=q'dt; the second term in (2) cancels the first while the last wedges to zero. Attaching to q* gives the same with q*'.
* Taking the PCO to u itself would collide with the already attached ghost; the pole K(a) cannot be assigned a finite value without its actual local collar. The finite chart excludes that collision.

Thus the explicit ghost branch is canceled at each legitimate co-moving endpoint, **not by deleting its finite fiber primitive**. The matter allocation in the same chart still carries the ordinary mixed bosonic/twist correlator with a free supercurrent; one-vertical ξ is forbidden for it. The reflected W contribution repeats the same formula with p*. Equation (2) determines every ghost-only one-free basis component on this compact chart; it does not replace the matter amplitude or its global finite subtraction.

## 4. Two free PCOs: complete ghost-only horizontal and one-vertical kernels

Keep all four external NS fields unraised at r=(u,v,q,q*), each φ charge −1. Let A(z)=∏_(r)(z−r)^2 and `J_ext(p)=Σ_r 1/(p−r)`. If a PCO moves along its ξ vertical component at a, the other PCO at b must have charge +2, i.e. the full X₂ ghost term. Both ξ vertical terms in W itself are forbidden by φ charge (−4 rather than −2). Horizontal allocations have charges (1,1), (2,0), (0,2); only (1,1) requires the actual matter-supercurrent correlator. The following is the complete ghost allocation, including relative signs and derivative of the W current.

Define `C4(z;r₁,…,r₄)=Σ_j (-1)^(j−1) V(r_1,…omit r_j,…r_4)/(z−r_j)` for b(z) in front of the four c's; `C4(z;r)=V4/∏(z−r)` up to that fixed ordered Vandermonde sign. For the local b_p descent remove c(p): F_p(z)=A(z) C4(z;u,v,q,q*), a polynomial of degree four by the Cauchy identity. For b_t descent take the sum of q,q* contractions with their external graded signs; write each contribution separately as `F_t(z)=A(z) C4(z;p,u,v,s)` with s the undescended image, times the appropriate B_t tangent and fixed phase. In the following t formulas these weights multiply every term. There is no local b_p* component for holomorphic W with free independent PCO positions. The actual current kernel is

    H_ℓ(z)=F_ℓ(z)[J_ext(p)−2/(p−z)],         ℓ=p or t.        (3)

The +2 PCO term is the **full** SWY ghost derivative `−(∂_b+2∂_α)/4` acting on the split insertion `e^(2φ)(b) b_bc(b) η(α)` after multiplying the appropriate fermions in their ordered arrangement, evaluated at α=b. The ηξ contraction is 1/(α−a) up to the explicitly tracked ordering; taking b and α derivatives also differentiates the p-current factor in (3). With vertex order `ξ(a)η(α)b_bc(b)c(p)∏ c(r)` before the local b perturbation, ξη contraction contributes a minus relative to ηξ, and b_p crosses ξηb (odd) before c(p), while b_t crosses ξηbc(p) (even). This fixes the relative convention

    P_p(b,a)=−¼ [H_p′(b)/(b−a)−2H_p(b)/(b−a)^2],
    P_t(b,a)=+¼ [H_t′(b)/(b−a)−2H_t(b)/(b−a)^2].             (4)

Multiply by the actual common external matter/twist, unraised φ product and chosen overall ordered phase; no dependence on a,b in these stripped factors. These are integrated one-fiber primitives of W, so actual derivative is ∂_a P_ℓ times the oriented da (the other order swaps a,b). For explicitness the horizontal X₂(b)X₀(a) coefficient, in the same external ordered convention, uses the factor (this appended horizontal sign/readback was checked by the deriving agent, **not independently rechecked**; the square/vertical formulas were independently checked)

    −¼ (∂_b+2∂_α) [ A(b)(J_ext−2/(p−b))
          ( q′ C4(b;a,u,v,q*) − q*′ C4(b;a,u,v,q) )/(α−a)^2 ]_(α=b).

Here operators start `c(a)∂ξ(a)η(α)b(b)c(p)∏c(r)`. The ordered ∂ξ(a)η(α) contraction is −1/(α−a)^2; b_p crosses four odd fields, b_t then crosses c(a), b(b), c(u), c(v) and an additional c(q) for the q* contraction. Moving b(b) past c(a) gives the last minus. This fixes the displayed sign relative to (4). The other ghost allocation swaps a,b with the same PCO ordering convention. For the sole remaining horizontal (1,1) allocation, the W current is `J_ext−1/(p−a)−1/(p−b)`, the two-φ factor relative to the unraised external one is `∏_r (a−r)(b−r)/(a−b)` in the ordered branch, and b_p,b_t leave the determinant `q′ V(u,v,q*)−q*′ V(u,v,q)`. Multiply by the two actual matter terms −G_m(a)/2,−G_m(b)/2 and the corresponding unraised BCC/closed matter correlator, with the common orientation and spin cocycles. This specifies which full matter amplitude remains; it does not compute its tensor or finite integral. Together these exhaust the ghost allocations and their derivative terms. Common reflected coordinate conditions are unchanged. The derivatives in (4) are fiber derivatives at fixed external data, not background-coupling or local-radius variations.

## 5. The two-fiber QW contact is required: explicit cancellation of both crossing residuals

One might incorrectly assume that since two ξ vertical terms in W are φ-forbidden, the one-fiber W primitives must commute on a PCO square. W is not BRST closed. Its QW **does** have a +2φ double-vertical term. We can calculate the precise difference and match it directly to the SWY BRST operator, not just invoke Stokes.

Let D(p;a,b) denote the actual ordered ηη′∂ξ∂ξ Wick contraction:

    D(p;a,b)=⟨η(p)∂η(p)∂ξ(a)∂ξ(b)⟩
             =−2(a−b)/[(p−a)^3(p−b)^3].                        (5)

Use η(p)∂ξ(a)=1/(p−a)^2, ∂η(p)∂ξ(a)=−2/(p−a)^3; the ordered two-row/two-column Wick is minus the determinant. For any H define `L[H]=[H'(b)+H'(a)]/(b−a)−2[H(b)−H(a)]/(b−a)^2`. Then the crossing `∂_a∂_b[P_ℓ(b,a)−P_ℓ(a,b)]` is ∓¼ ∂_a∂_b L[H_ℓ]. For polynomial H of degree ≤4 the mixed derivative is exactly zero (symbolic monomial check); for H=1/(p−z) it is D, and for H=1/(p−z)^2 it is −∂_p D. The W current's extra rational poles therefore decide the missing contact.

### (i) b_p base component

F_p polynomial deg4, so H_p has polynomial part plus `−2 F_p(p)/(p−z)`. Thus directly

    ∂_a∂_b[P_p(b,a)−P_p(a,b)]
       = +½ F_p(p) D(p;a,b)
       = −F_p(p)(a−b)/[(p−a)^3(p−b)^3].                       (6)

Now derive the actual +2φ part of QW rather than fitting this coefficient. SWY A.25 contains `j_B^(+2)=− b e^(2φ) η∂η/4`. Its OPE on c(p)∂φ(p) uses b(z)c(p)=1/(z−p) and e^(2φ)(z)∂φ(p)=+2e^(2φ)(z)/(z−p). The double contraction yields a derivative from the double pole. In common normal-order convention, the residue is

    (QW)_(+2φ,holo) = −¼ :e^(2φ)η∂η∂φ:
                      −½ ∂(e^(2φ)η∂η) −½ :b c e^(2φ)η∂η:.  (7)

Other BRST terms have the wrong φ charge for two ξ fibers. Contract b_p with (7): only the last term contains c(p), and b_p crosses its odd b(p), giving `+½ b e^(2φ)η∂η`. The remaining bc determinant and phi factor are exactly F_p(p); the two moving ∂ξ's give (5). Therefore the direct QW double-vertical term is precisely (6). This verifies the curvature contribution with the actual ghost polynomial and orientation, not a generic BRST claim.

### (ii) b_t base component

For either q descent, write C4(z;p,u,v,s)=C3/(z−p)+C_reg+… where C3=V(u,v,s) and C_reg is the regular part (normal ordered :bc: at p with the external c triple). A(z)C4 gives poles of order one at p, with polynomial quotient of degree ≤4; H_t has poles of orders one and two. Set A=A(p), A'=∂_p A, J=J_ext(p). In the convention (p−z) powers, the principal coefficients are

    h₂=2 A C3,
    h₁=−(A J C3+2A′ C3+2 A C_reg).

Here A′/A=2J. Using the +¼ sign in (4),

    ∂_a∂_b[P_t(b,a)−P_t(a,b)]
       = −¼ [ (A J C3+2 A′ C3+2 A C_reg) D
                                   +2 A C3 ∂_p D ].          (8)

Compute the direct QW double-vertical instead: b_t descends one other closed c, leaving C3; the first term of (7) supplies `−A J C3 D/4`; the second supplies `−C3 ∂_p(A D)/2`; the last supplies `−A C_reg D/2`. This is exactly (8), including the derivative of the eta determinant and the finite normal bc subtraction. The b_t orientation does not acquire the extra minus from crossing ξηb that b_p had, since the c(p) is still present; the same ordered convention gives the indicated relative sign. The two q/q* terms are each linear in their own t tangent and can therefore be assembled without setting q' or q*' equal. The anti-image W, or reflected coordinates, have the same algebra with p→p*, carried with their W sign. These two base-wedge calculations exhaust the φ-charge-allowed two-fiber contact of QW for the specified ordinary NSNS other source in this chart. The PCO square variation of W does **not** vanish separately, but the three-form QW double-vertical term required by the decorated-chain BRST relation has now been computed and verifies it directly. A finite elementary rectangle follows by integrating (6),(8) in a,b on any regular chart; the actual external factors are constant in these fiber variables. Spurious/collision points, puncture collar endpoints and the source-labeled exceptional/retained projection still must be sewn in global matching.

## 6. Double representative replacement: exact connected lower primitive in the two-W chart

When both ghost marks are raised to (0,0), the two external NS BCCs already saturate total φ=−2, and no PCOs remain in this particular W,W chart. The BRST product identity relates sequential replacements: since each D is closed, a second exact change has an extra term involving W₁ QW₂. Interchanging the two orders differs by the derivative/BRST variation of the two-W product, with the usual odd signs. Hence a connected two-W lower primitive is required; it must not automatically be replaced by a product of single-source averages.

It can be computed exactly at fixed u,v and in linear local coordinates. Its degree is one (ghost numbers W+W+the two external BCCs=4, one b). For a chosen chiral pair z in {p,p*}, w in {q,q*}, let `V(z)=V(z,u,v)` (quadratic), `J(z)=1/(z−u)+1/(z−v)`. The b_z contraction in c(z)c(w)c(u)c(v) leaves V(w), while b_w crosses one c and leaves −V(z). The actual phi-current pair is the sum of the independent background product and connected OPE (SWY A.24):

    Ω_WW^(1) ∝ [V(w) dz − V(z) dw] [J(z)J(w)−1/(z−w)^2].    (9)

The common external BCC bottom matter/phi factor is independent of both z,w and can be stripped after fixing u,v. Include the signs of the four chiral image choices and pull back to the physical moduli chart. The factorized part uses `V(z)J(z)=V′(z)`; the genuinely **connected** term is not zero, but is an exact rational one-form:

    −[V(w)dz−V(z)dw]/(z−w)^2
      = d[ V(w)/(z−w) + (V″/2) w ].                          (10)

Proof: expand quadratic V(z) about w and differentiate rationally. This exact identity applies to each image separately. Thus the two-W contraction supplies no independent *local relative-cohomology bulk term* in this fixed linear chart, and sequential BRST transport can include its pole boundary values explicitly. It is not legitimate to omit these values at intersecting closed or open collars merely because the local one-form is exact. Moreover (9) is a **ghost representative lower form**, not a calculation of the connected two *physical* scalar disk with metric/axion waves, finite-q source map, and exceptional couplings. No direct physical C_join is inferred.

## 7. Remaining forced seams and source obligations

The chart-local PCO identities (2),(6),(8) are actual component computations and fix the ghost vertical partner of the ordinary NSNS source. The symmetric RR case had no analogous free ξ charge (but the physical RR potential/tower is different). The forced **NS open split** and **closed NSNS/RR split** of this two-bulk disk require their actual pictures before a global use of these identities: keeping the first D/W raised to (0,0) can allocate a negative number of further PCOs to a lower unstable component, as D385 [DISK-EXCEPTIONAL](../d385/DISK-EXCEPTIONAL.md) and D386 [CLOSED-RR-SEAM](../d386/CLOSED-RR-SEAM.md) already show in simpler cuts. One must use a common standard-picture completed chain or a correctly matched auxiliary/asymmetric internal pairing, not apply the attached-chart residues to a different prescription. More explicitly, the ordinary separating **open Ramond** cut has no allowed allocation on this disk with only NS open and NSNS/RR bulk external states: one R puncture on each cut disk gives half-integral PCO count in MSV (2.4), with no NSR/RNS external to offset it. The ordinary open NS cut splitting the two BCCs and the two bulk sources gives W0 + two NS on one side (0 PCO) and the other NSNS + two NS (2 PCO), or RR + two NS (1 PCO), consistent with the respective totals. By contrast W0 alone on a boundary cap with a single internal NS of picture −1 needs −1 additional PCO, outside the ordinary attached-source prescription. In the original W(-1,-1) picture that cap needs +1 and the picture of the sewn exceptional partner and the other cap must be transported. If the other standard NSNS scalar reaches a true boundary first, its one-internal-NS cap needs +1; the W0 mixed disk with three NS then needs +1, totaling 2. The ordinary symmetric RR other source one-internal-NS cap needs 0 and the W0 mixed disk needs +1, totaling 1. On a closed NSNS collision the sphere W0 + other NSNS(-1,-1) + internal NSNS(-1,-1) needs no further PCO in either chiral sector, the mixed disk with a standard internal NSNS has two. The closed collision with the other RR and a *canonical* RR internal end gives the sphere picture −1 in each sector, i.e. an impossible extra −1 PCO per sector. The appropriate tilde RR internal end in (-3/2,-3/2) gives −2 each; its intrinsic closed picture operation and auxiliary potential/BPZ boundary must be matched as in D386 CLOSED-RR-SEAM, not silently dropped. These are picture-count constraints, not evaluations of the complete lower correlators. The exact vertical kernels above provide their marked contact data on compact collars with these external insertions; they do not prove the whole lower-cell primitive, gauge orbit, normalization of the physical opposite-chiral NSNS/RR wave or the nonuniform ordered-momentum limit. In particular a free ordinary component whose local representative change is exact cannot remove the actual two-soft **physical** contact allowed by D386 SOURCE-CENSUS. No full E computed. No physical vanishing/nonvanishing of c_half inferred.

Reproducer [check_disk_vertical.py](check_disk_vertical.py): exact b/c determinant sign and endpoint identities, polynomial/rational crossing test, direct two-η Wick/BRST residual, both independent base wedge crossings, finite rectangular integral and two-W connected one-form potential. No specialist review.
