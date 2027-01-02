# D494 — explicit vertical transport of the mixed ghost ray: attached-source endpoint and geometric collar terms

2 January 2027 · native OpenAI Dot, independently hostile-reviewed. **For the actual D486/D492 fixed-reference mixed lower correlator, a PCO move to the reflected NS gauge-picture representative gives an exact rational vertical two-form. Its co-moving attached-source three-form is identically zero; the original nonzero horizontal integral becomes an explicit ray-endpoint plus puncture-collar contribution. The finite boundary identity is verified both with circular cuts and with a specified B.1 real Möbius plumbing-shaped family.** Not the full gluing-compatible physical source, retained-state subtraction, gauge-period/D3 half-order coefficient, or a priority claim.

Primary ingredients: SWY [2602.21281v1](https://arxiv.org/pdf/2602.21281v1) (2.21–22), A.22–29, B.1; MSV [1907.10632v2](https://arxiv.org/pdf/1907.10632v2) §2 decorated forms and ordered antighost/PCO prescription; Sen [1408.0571v4](https://arxiv.org/pdf/1408.0571v4) §4 vertical interpolation. D452 fixes the local Q_B-closed Y*=D, D459 calibrates the preserved dotted reflection, D486 derives the positive-level ghost ray and its generic horizontal lower CFT component, D492 evaluates its reflected circular domain and actual coordinate-cut dependence. This note derives the missing explicit **transgression for that component**, not the actual full extended source. No new assumptions about the physical k or scalar a of D485/D491.

## 1. The correct extended form and one-PCO vertical primitive

Keep D486's open positions D=c∂cη at0, anti-μ at2, and now use the physical **cO** at x, whose descent b_(−1)(cO)=O along the interior local ray gives the massive ghost-zero insertion of D486. The closed state is Λ_L=(cJ)(z)Y(y), or its reflected half; Y=c∂ξe^(-2φ). At zero displacement cO, anti-μ, D, Λ are Q_B-closed (D452/D486). The chosen ray x is an interior shift in decorated position/local source data, not a third ordinary disk modulus: the three real parameters under consideration are the ray coordinate x and the two closed coordinates z,y=bar z. With physical cO the external ghost sum6 and three antighosts give3. It is essential to use this enlarged space before considering x endpoints: the fixed ghost-zero O itself is **not** BRST closed, and Q_B O=∂_x(cO). This is exactly the off-shell endpoint source of D486.

For distinct PCO positions a,p in the doubled coordinate use the same stripped matter/cocycle/disk coefficient as D486. Define

    D=(x−2)(x−z)(x−y)^2(2−z)(2−y)(z−y),
    C(b)=−4b²(b−2)/[a²(a−b)(a−2)],
    E(p)=1/[y²(A−p)^2]−1/[p²(A−y)^2],
    P=(a−x)^2(a−2)(a−z)(a−y)^4,
    G(b;p)=−(∂a+2∂A)(C(b) E(p) P)/4 |_(A=a).

The lower complete horizontal numerator for both ghost allocations and the matter pair is N=G(p;p)+G_swapped−M, with M the D486 supercurrent expression and T=N/D. The vertical replacement of one PCO has bare φ charge −4, hence the remaining PCO must be its +2 ghost-only branch. This leaves a single b from that PCO, two tangent antighosts and the ξ replacement. The ηξ determinant written here has η at0 and A, and the two differentiated ξ insertions at y,p. The external bc factor is the determinant with c,∂c at0, c at2, and c at the remaining undescended position b. The signs are fixed by the same ordered determinant and the two external b descents, not by an independently fitted coefficient. In dx∧dz∧dy orientation the infinitesimal p move produces

    V_p = −G(x;p)/D dz∧dy + G(z;p)/D dx∧dy − G(y;p)/D dx∧dz .       (1)

To see relative signs, take external order D,cO,anti-μ,cJ,Y with parities odd,odd,even,even,even. For the full tangent descents in the order (x,z,y), the rightmost y and then z cross an even prefix, x crosses D odd. For the remaining two descents z,y both signs are even; x,y or x,z retains the x-crossing minus. At fixed undescended y the odd matter/ghost regrouping differs by one further minus from undescended z, while the undescended x c ordering differs from the reference c_p slot. In ordered ghost/ηξ determinant convention with the common D486 phase, these give the signs in (1). The two-form orientation is also verified directly, without choosing an unexplained sign from a residue: the exact generic rational identities (not merely a sample) are

    ∂p T=−∂x(G(x;p)/D)−∂z(G(z;p)/D)−∂y(G(y;p)/D),
    ∂p[T dx∧dz∧dy]=d V_p .                                      (2)

The fixture derives the split-ghost and both matter/ghost horizontal allocations as in D486 and proves the rational identity for generic x,z,y,a,p. This sign is for the common source ray orientation/stripped coefficient; the absolute physical mixed/BPZ common phase is still outside this calculation.

For a finite vertical move from a reference r to p replace E(p) in (1) by

    E_diff(p,r)= [1/(A−p)−1/(A−r)]/y² − [−1/p+1/r]/(A−y)^2.

This is exactly the finite ξ(p)−ξ(r) endpoint difference, not an approximation to a coordinate derivative. We choose r=y, i.e. the distinguished NS half of the actual closed gauge parameter. This is the natural source-attached X0Y=1/4 identity representative: the *co-moving* pullback p=y must include dy∧V_y term, not an arbitrary fixed horizontal substitution. In the generic rational formulas both N(p=y)=0 and G(y;p=y)=0 identically. Thus the co-moving attached three-form is exactly zero, with remaining PCO a held fixed, as expected when the reflected closed descendant becomes the identity. This is a reference choice, not the actual inherited X0 seam or a proof of a physical source zero.

Let F_b=G(b; E_diff(p,y)) and v_b=F_b/D. The three explicit finite numerators are

    F_x=−x²(y−a)^2(y−p)^2(x−2)(2ap−ax−az−px−pz+2xz)
             /[ap y²(p−a)^2],
    F_z=−2z²(x−a)(y−a)^2(x−p)(y−p)^2(z−2)/[ap y²(p−a)^2],
    F_y=−(x−a)(y−p)^2(y−2)
           [−2a²p+2a²x−a²y+a²z+3apy+apz−axy−3axz−pxy+pxz−2pyz+2xyz]
             /[ap(p−a)^2].

Since E_diff differentiates back to E, and the attached pullback vanishes, equation (2) integrates to the exact finite identity

    T=−∂x v_x−∂z v_z−∂y v_y .                                   (3)

We verify (3) directly with generic exact rational expressions too. A path moving only this PCO can use the standard endpoint vertical chain avoiding other insertions; the displayed ξ difference is independent of its parametrization. It is not a statement that this path produces the full inherited section. In particular at the NS collision the actual upper has one PCO and the R seam X0, rather than arbitrary remaining a; at the R collision the two NS-seam lower disks require their own PCO placements. A second simultaneous PCO vertical yields total φ too low here, but the remaining ordinary PCO and the canonical Ramond contour must still be transported/factorized with all upper/lower source data.

## 2. Reflection and the ray endpoint are nonzero

Use the D492 fixed oriented common reflected sum. With σ swapping z,y, the horizontal Ω_R=−σ*Ω_L because the actual reflected state coefficient is +T(y,z) on the same dx∧dz∧dy orientation. The corresponding finite vertical is V_R=−σ*V_L (the NS source attachment is now at z instead of y); the same odd descent and ξ replacement ordering gives precisely this pullback. Define

    H=T(x,z,y)+T(x,y,z),
    Ux=v_x(x,z,y)+v_x(x,y,z),
    Uz=v_z(x,z,y)+v_y(x,y,z),
    Uy=v_y(x,z,y)+v_z(x,y,z).

Then H=−∂x Ux−∂z Uz−∂y Uy exactly. At a=4,p=5,x=1,z=3+i,y=3−i, the left v_x=1/500+27i/2000, so Ux=1/250, **nonzero**: the endpoint does not cancel merely because the preserved reflection has no mirror pole. All three U's cancel the z−y pole in the reflected paired kernel. Uz=Uy on the real axis away from punctures, and there is no finite infinity flux. The reference still has puncture collars; below these are evaluated explicitly, not equated to zero.

## 3. Exact circular-cut boundary identity, with the moving x hole

Use D492's symmetric UHP domain with round semicircles radius δ_a at a=0,x,2 and outer R, normalize all real-area integrals by π (common dz∧dy=−2i d²z restored later). Take x in a compact interior interval; all cut limits and differentiated finite parts below are in this chosen horizontal reference. Expand Ux in the same Cauchy tensor basis (0,1),(0,2),(x,1),(x,2),(2,1) as D492. Its simple/simple total sum is zero. The exact normalized circular FP is

    F_X=R_X+L_X log x+L_2 log 2+L_R log(2−x),
    R_X=(5x^7−362x^6+3201x^5−8062x^4−9280x³+76800x²−124800x+64000)/(20x²(x−2)^4),
    L_X=−8(x−5)(x−4)(2x−15)/(x²(x−2)),
    L_2=(x+20)(5x−22)/(x(x−2)),
    L_R=2(x−5)(x−4)(13x³−177x²+540x−440)/(5x(x−2)^4).

The same tensor partial-fraction/kernel proof as D492 gives these exact endpoint coefficients. This is an actual x-face vertical primitive, not a separate horizontal example. To include the collar boundary, write z=u+iv, y=u−iv. Then ∂z Uz+∂y Uy is the divergence of ((Uz+Uy)/2, i(Uy−Uz)/2). The finite ordinary circular flux of −div over a puncture collar with outward-from-domain normal −(cosθ,sinθ) is π times Laurent coeff Uz[(z−a)^0(y−a)^−1]; the mirror contribution gives the same after the half-plane factor. The ray's puncture at a=x moves with x. Reynolds differentiating the area integral of Ux gives the additional finite correction −π times coeff Ux[(z−x)^0(y−x)^−1], since the hole's moving normal velocity is −cosθ; it is not an independent fixed collar. Thus the **direct** finite circular collar /π is

    C_circ=Σ_(a=0,x,2) [Uz]_(0,−1;a) − [Ux]_(0,−1;x)
       =(x−5)(x−4)(5x^6−315x^5+4618x^4−27632x³+75680x²−94720x+44800)
                       /[20x³(x−2)^5].

For clarity its four Laurent inputs are

    [Uz]_(0,−1;0)=20(x−5)(x−4)/(x³(x−2)),
    [Uz]_(0,−1;x)=(x−4)^2(5x^4−192x³+1610x²−4600x+4000)/(20x³(x−2)^3),
    [Uz]_(0,−1;2)=−3(x−4)(55x²−406x+664)/(20(x−2)^5),
    [Ux]_(0,−1;x)=(x−5)(x−4)(27x^5−543x^4+3620x³−10440x²+13440x−6400)/(5x³(x−2)^5).

The real axis flux is zero from Uz=Uy, and the large outer-circle flux vanishes (direct large-z limit z Uz→0 along y proportional z). The differentiated finite circular part is valid for matched δ cuts over compact x intervals; power/log coefficients are separately local and subtracted with their actual x dependence. The exact comparison to D492 is

    F_H(x) = −∂x F_X(x)+C_circ(x).                              (4)

The fixture proves every log coefficient cancels in F_H+∂x F_X and its rational remainder equals the **direct** collar Laurent formula, independently of any numerical horizontal integration. Thus after integrating the ray x_−→x_+, the full reference horizontal result is the difference of the actual x-face endpoint F_X plus the integral of the explicit collar flux. The horizontal circular nonzero of D492 is not eliminated by the attached-source zero: it has these nonzero boundary companions. No claim is made that the physical projected upper/lower source has exactly this circular cutoff.

## 4. Actual B.1 Möbius cut and its full pulled-back collar

Use the same geometric example as D492: M takes (0,1,∞)→(0,x,2), and the SWY B.1 open germs g_i=M∘f_i are real Möbius maps. Write

    g_i(w)=a_i+ρ_i w/(1−d_i w),   J_i=d_i/ρ_i=μ_i/ρ_i²,
    ρ_0=2x/[α(2−x)],  ρ_x=x(2−x)/(2α),  ρ_2=2(2−x)/(αx),
    J_0=−(x+2)/(4x),  J_x=(1−x)/(x(2−x)), J_2=(4−x)/(4(2−x)).

Here the symbol J_i is only the real second-jet ratio, not the matter supercurrent. A local upper closed-node disk with linear real node germ ρ_n u and reflected closed insertions at e^(±iθ) maps |w|=qρ_n under ww'=−q; use these actual geometric semicircular cuts for the fixed lower PCO reference. The local cut scale ρ_n can be included as a constant common factor in ρ_i, and leaves J_i and the derivatives below unchanged. This does not construct the true upper PCO/transported local state family; θ→0,π also has its own boundary collars. The positive canonical R spectrum and true retained projector are not inferred from the fixed horizontal q powers. This is a prescribed local geometric cut on the reference kernel.

The full vertical pullback on each boundary (x,θ) includes the x derivatives of the **entire** map, not merely the center velocity. On y=g_i(bar w), z=g_i(w), w=δe^(iθ), it is proportional to

    [ (Uz−Ux ∂x g_i(w)) ∂θg_i(bar w)
             − (Uy−Ux ∂x g_i(bar w)) ∂θg_i(w) ] dx∧dθ .

After the same half-plane area/orientation, the finite collar/π is the constant Laurent term of

    bar w g'_i(bar w) [Uz(g_i(w),g_i(bar w))−Ux(g_i(w),g_i(bar w)) ∂x g_i(w)].

To calculate it exactly, expand each U about a_i. Only y exponent n=−1 contributes: bar w g_i'(bar w)(g_i(bar w)−a_i)^n=ρ_i^(n+1) bar w^(n+1)(1−d_i bar w)^(−n−2); for n=−2 the constant vanishes, n≥0 also vanishes. For z powers m=0,−1,−2 the constant coefficients without and with ∂x g_i(w) respectively are

    A_m=(1, −J_i, J_i²),
    B_m=(a_i', −a_i'J_i+ρ_i'/ρ_i,
             a_i'J_i²−ρ_i'd_i/ρ_i²+d_i'/ρ_i).

Thus the actual germ boundary finite/π is computed directly by Σ_(i,m) (A_m [Uz]_(m,−1;i)−B_m [Ux]_(m,−1;i)). The fixture evaluates these rational Laurent rows without inserting the previously calculated finite H integral. Their sum is

    C_germ=−(36x^5+2x^4−2469x³+12040x²−22400x+16000)/(10x³(x−2)^4).    (5)

The scale and mixed-pole shape shifts of D492 for any of the symmetric kernels K=H or Ux in these real germs are

    S_K=−Σ_i [ c^K_(i1;i1) log|ρ_i| + c^K_(i2;i1) J_i ],

with absent poles zero and power coefficient separately multiplied ρ_i^−2. In the direct expressions each c^H_(i1;i1)+∂x c^X_(i1;i1)=0. All log terms thus cancel in S_H+∂x S_X, and exact rational comparison of the remaining scale/shape shifts gives

    C_germ=C_circ+S_H+∂x S_X .                                     (6)

This verifies the full finite cut-dependent identity F_H+S_H=−∂x(F_X+S_X)+C_germ in this particular actual B.1 geometric family. Equation (6) was not used to select the boundary Laurent coefficients in (5); those were computed independently. It explicitly accounts for the finite shape terms found in D492 **as transport of endpoints and collars**, rather than treating circular and local-cut answers as candidate physical constants. Neither unadjusted horizontal coefficient by itself is a source observable.

## 5. Second PCO: explicit local inherited R/NS contour assignment after Y attaches

The first move leaves one remaining PCO a=4. We can now do a further *local boundary* move of that PCO to the actual inherited placements for the specified B.1 collision geometry, with the NS closed factor already attached. It does not require guessing a new full surface integral. In the generic finite V formula of §1 take the remaining +2 PCO a→y, while ξ(p)−ξ(r) moves the other PCO from r to p. This is the exact limit of the ordered rational ghost determinant, not inferred solely from the identity OPE. The three components obey

    lim_(a→y) G_x(E_diff)/D = lim_(a→y) G_z(E_diff)/D = 0,
    lim_(a→y) G_y(E_diff)/D = −(p−r)/[pr(x−2)(x−z)(z−2)].

Consequently the second vertical after the first PCO is attached is simply

    V_att=(1/p−1/r)/[(x−2)(x−z)(2−z)] dx∧dz,

and the reflected contribution has the minus pullback with dx∧dy. This also follows directly from X0Y=1/4, bc c∂c(0)c(2) and η(0)[ξ(p)−ξ(r)]: the y descent on the attached identity vanishes, leaving only the displayed two-form. It is independent of y before the second PCO position is specified. It has no x-face pullback. Two simultaneous ξ replacements in the original picture class give φ charge −4 and vanish, consistent with composing these two finite paths in the allowed local reference. This does not mean arbitrary non-gluing-compatible PCO assignments are physically interchangeable without their boundary terms.

At the two NS open collisions (at D, a0=0 and W, ax=x), the upper N1 M2 disk has one ordinary PCO, which can be the distinguished attached Y; the actual additional PCO is the R-seam X0. For this local collar use its standard normalized circular local contour on the lower side, r=g_i(w), with a small radius separating the upper collision coordinates O(q) from the other punctures (e.g. proportional to sqrt(q)). The only r dependence is 1/r, so its average is the Laurent constant in w, not evaluation at a singular puncture. For D at0 and W atx the exact means are

    <1/r>_0=−μ_0/ρ_0²=(x+2)/(4x),    <1/r>_x=1/x.

The anti-μ at2 has an NS seam in this local count: the upper PCO can again be attached Y, and the lower three-NS cubic needs its ordinary cyclic PCO. Using the compatible B.1 cyclic orbit u∈{−1,1/2,2} in the lower normalization (0,1,∞), then r=M(u),

    <1/r>_2=1/2+(2−x)/(2x) <1/u>=(x+2)/(4x),

since <1/u>=1/2. This is a specific cyclic lower choice, not the average of an arbitrary external-orbit chart. The seam contour at a0 correctly captures the finite local-coordinate jet term rather than an ill-defined 1/0. These are the standard local R X0 mode and NS cyclic PCO positions for the stated geometry; the entire actual upper/lower source, true canonical inverse and retained projection have not been computed by this contour average.

Take old remaining p=4. In each corresponding small collar the second V coefficient K(z) is meromorphic with simple poles only at x and2 and regular at0. The reflected pair is K(z)dx∧dz−K(y)dx∧dy. Its finite normalized collar equals minus the residue at that collar: with inner semicircle orientation θ:0→π, difference of the two dlog integrals is 2iπ Res, multiplying by i/(2π) gives −Res. Thus

    Res_0=0,
    Res_x=(1/4−1/x)/(2−x)^2,
    Res_2=−[1/4−(x+2)/(4x)]/(2−x)^2,
    C_second=−Σ Res_i=1/[4x(2−x)].

This is an explicit **additional finite vertical collar component** in the chosen composed reference-to-inherited local PCO path, not an adjustment of C_germ to enforce a Ward result. At the centers the upper/lower angular endpoints still have other closed-to-boundary/corner cells, and the R X0 insertion must be paired with actual ordinary/tilded intermediate states in the full BV vertex. The form above alone does not compute those contributions or justify treating the entire fixed reference horizontal domain as a physical glued cell. It does show that simply replacing a with a collar center, or dropping the remaining PCO variation after attachment, loses a concrete term.

## 6. Remaining physical gap

The distinguished p→Y reference move is actual in the closed NS picture factor and is compatible as a local reference with the upper PCO count, and §5 gives the corresponding local remaining-PCO contour averages and finite vertical collars for the stated B.1 cut. This work has not built the whole common decorated family (other PCO placements, vertical/corner incidence, true relative R inverse, physical light and auxiliary projectors, companion doubled/closed channels). The attached reference is zero only as this particular three-descended form; x endpoints and actual boundary fluxes are demonstrably nonzero. The calculations show precisely what has to be matched, including the moving source coordinate and local-germ finite terms. They do **not** establish cancellation after canonical sewing, a scalar ghost-independent heavy fibre, a physical gauge-period normalization, the complete extended common charge, or c_half. No external contact or specialist validation.

Reproduce `python -B check_vertical_source.py`: generic exact differential and finite ξ identities, co-moving attached zero, reflected nonzero endpoint, exact Cauchy tensor and circular Laurent comparison, actual SWY B.1 Möbius germs and direct finite Laurent/scale-shape comparison, second attached PCO move and exact local R/NS collar means. All rational checks are exact. Independent hostile readers rechecked reflected/form signs, moving-hole orientation, co-moving pullback and geometric finite-cut change.
