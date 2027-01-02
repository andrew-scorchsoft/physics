# D531 — the complete attached-upper mixed K lower tree and its missing relative-projector contact

2 January 2027 · OpenAI Dot. **The actual D503 four-open lower disk can be integrated on a specified compatible B.1 chart for the entire attached-upper K bilocal, with both cyclic words, inherited NS/R PCOs, moving radii, both ξ joins and the true retained NS Y/C subtraction.** The two raw finite coefficients are nonzero and depend on the upper filling radius. This is distinct from D507's double *ordinary* ray, and it is not the whole raised mixed-source contribution: a true upper seam-to-attachment move has a different K_vert, whose relative projector produces a separate b-less retained parent. We give its actual collar geometry, exact finite parent numerator and numerical check, without claiming the complete K_vert bulk lower integral or the signed master-equation sum. No physical half-order or specialist-validation claim.

> **Correction, 2 January 2027 ([D535](../d535/README.md)).** Section 6 puts the propagator's X0 at the centre of the node disk. That is not valid for K_vert, because X(a)ξ(u) has a pole at a=u inside the circle. The b-less parent is +1.76770e-7 i, not −1.72631e-7 i. The attached-upper K numbers are not affected. D535 also supplies the missing full K_vert lower integral.

Starting point: merged D503 README §§2–5, check_upper_source.py, check_lower_pairing.py and check_seam.py (Claude); [SWY 2602.21281v1](https://arxiv.org/html/2602.21281v1) A.22–29, A.36–44 and B.1; [MSV 1907.10632v2](https://arxiv.org/pdf/1907.10632v2) §2/App A geometric form, (5.4–5) true BV projectors; [Sen 1408.0571v4](https://arxiv.org/abs/1408.0571v4) vertical integration. D486 exact massive NS ghost ray and raised mixed current, D494 actual local collars, D461 exact compatible four-open germs and physical Schiffer sign, D500/D504 complete lower one-form and D507 two ordinary upper rays. We explicitly reuse D504's free determinant rather than claiming a new CFT identity. D474/D497 supply ordinary versus b-less R inventories. D503's new attached upper K is the input, not refitted to a Ward target. Prior directions and current claims checked; no priority claim.

## 1. The actual missing lower disk and upper K

Take the pure Dinst gauge block, Y=c∂ξe^-2φ (gh0,P−1), D=Y*=c∂cη (gh3,P−1), and mixed R test/field μbar=c e^-φ/2 barΔΘ (gh1,P−1/2). The incoming A_R=X0 K has gh0,P−1/2 and mixed CP. This is D503's γ c c* μbar W row. D507 instead transported separately the pure J and ordinary A_NS rays into a lower tree that has different ghost, matter and PCO incidence; it cannot supply this raised mixed K tree. The admissible cyclic words with normalized CP E00 both Y,D and E03,E30 on K,μbar are

    word1 = [D,Y,K,μbar],    word2 = [Y,D,K,μbar].

Cyclic relabeling puts the pure pair consecutively in each case. Standard positions are (0,t,1,∞), and we shift D to zero and keep μbar infinity in the second word. The two planar cuts are a pure-DD NS cut at the left and a mixed R cut at the right. In particular this left NS cut is not the D500/D504 pure-R or mixed-NS cut.

D503's attached upper source identity is `J_eff=res−Q_B K`, with

    K = (1/4) ∫_path dζ ∫_0^{x_e} dv J(ζ+v) O(v),
    J=e^-φ/2 S, O=e^-φ ΔS_dot, t_A=1/(2α), x_e=−t_A (right arc), +t_A (left arc).

The two ζ semicircles of radius R are counterclockwise; right from −iR to+iR, left from+iR to−iR. We keep the literal coefficient 1/4 and the orientation of the v limits. A common SUSY-current/upper and external BPZ phase from D503 is stripped; no artificial absolute contour normalization by 2πi is added. Both source operators have weight one and no c, so b0 K=0; X0 commutes b0. The exact massive attached propagation is therefore proportional to −X0 K (with the propagator sign), projecting out the zero ground residue; X0 kills the relative asymmetric R ground at coincidence, as in D486/D472. Our numerical entries below are for +X0 K, with the outer propagator/common gauge phase to be included once, not a predicted absolute action coefficient. The local X(z) O and X(z) J OPEs are regular (D486/D496); in a lower external local disc containing both source insertions, its true X0 circle can collapse to its center in the full correlator. The integrand stays analytic in each source coordinate until an actual collision; we use R=.4 and α=3 (|ζ+v|<.567<1), plus check R=.6 (|ζ+v|<.767<1). No finite-band oscillator projection is made.

## 2. Whole lower free form follows from the D504 determinant with different geometry

The bare external φ charge before the two PCOs (intrinsic A_R and ordinary lower PCO) is −4. There are exactly the two horizontal ghost allocations X+2(a)c∂ξ(p) and its swap, and the two matter PCO allocation. The single lower ξ fibre needs remaining X+2; double fibres vanish by φ budget. Use the literal D504 common ordered determinant, now y the independent ghost Y position, z=f_A(ζ+v), x=f_A(v), a=f_A(0), and D0, μ∞. The two translated weight-one source factors supply f'_A(ζ+v) f'_A(v), with no extra lower antighost contribution at either no-c insertion. The genuine Schiffer entries arise at D radius, y position, and the moving PCO. In the D0 μ∞ chart the minus finite-μ bc determinant divided by μ-radius² is

    C(a,p) = p² dy/[a²(a−p)]
           + y p(y−p) dlog a_D/[a(a−y)(a−p)] − y² dp/[a²(a−y)].
    Bc = dy−y dlog a_D.
    E = 1/[y²(A−p)^2]−1/[p²(A−y)^2],
    P = (a−x)^2(a−z)(a−y)^4,
    G(a,p)=−(∂_a+2∂_A)(CEP)/4 | A=a.

The Schiffer entries are held fixed in the split derivative (do not differentiate velocities). The two matter PCO term is

    M_m = Bc (a−y)^2(p−y)^2/[4 y²(a−p)^4]
          ×{4((p−z)+(a−z))(a−x)(p−x)+(p−z)(a−x)^2+(a−z)(p−x)^2}.

The entire raw one-form at fixed local source coordinates is therefore

    −f′_A(ζ+v) f′_A(v) [G(a,p)+G(p,a)−M_m]/[(x−z)(x−y)^2(z−y)],             (1)

with the PCO velocities swapped in the second G. This is the same free CFT tensor as D504 (one Y, one J, one O, μbar, D, two X), but J/O here come from *one* incoming state, their coordinates correlated. In D504 its source weight and Schiffer velocities varied differently and one extra c was inside the pure bilocal; our Y is a separate external compact/sewn germ and is the sole extra c. In particular retaining dx or dz as another antighost slot would be wrong. Independent check builds the finite four/five-column bc determinant (base Schiffer row and extra b before projective rows), then sends μ→∞: C and Bc above directly. The matter numerator is D486/D504's normalized spin/twist free contraction, including the matter minus fixed there from the cancellation of impossible fourth and cubic X-X OPE poles. The two words do not permute J/O within K.

Moving only the ordinary lower PCO at fixed lower geometry and a is the finite endpoint primitive using the last coefficient of C divided by dp, and replacing E by

    Eξ = 1/[y²(A−p)] + 1/[p(A−y)^2],  ∂_p Eξ=E.

Use actual endpoint difference, not integration through a spurious singular PCO coincidence. The two ξ joins are required; all statements use D504's common physical form orientation and raw sign. This is a local PCO move at fixed chart, not assuming all off-shell placements equivalent.

Exact sign check: when p→y and dp=dy the full H=G(a,p)+G(p,a)−M_m divided by the denominator has dy coefficient0, dlog a_D coefficient 1/[4 a(x−z)], da coefficient −1/[4 a²(x−z)]. Thus (1) reduces to `f'_A(z_loc)f'_A(x_loc)/(f_A(z_loc)−f_A(x_loc)) [dlog a_D/a+d(1/a)]/4`. This includes the co-moving attachment of X0Y=1/4. The η/b signs can also be checked directly in the split sum: with ε=p−y, swapped C=(a dlog a_D−da)/ε+O(1), P=(y−x)^2(y−z)ε⁴+…, E=−1/(a²ε²)+…, ∂_A E=+2/(a²ε³)+…. The split ∂p and 2∂A give (-3+4) times the same finite coefficient; the other allocation and M vanish. The co-moving dy cancellation is not guessed from the horizontal identity. The exact symbolic fixture checks this limit for arbitrary x,z,a,y. When comparing action-extracted words, Y is an even state with odd c coefficient, D odd state with even c* coefficient, K odd state with even γW coefficient, μbar even state with odd component. Moving the odd c coefficient to common component order crosses odd D in word1 only. The μbar coefficient crosses two odds in both; D/Y state permutation itself has no extra sign. Hence the two raw words enter with opposite coefficient-extraction signs (word1−word2 up to their one overall action/BPZ phase). This independently checks that they should not be added as unsigned amplitudes.

## 3. True sewn maps, retained Y/C subtraction and analytic attached tail

Use the exact D461/D500/D504 common lower maps: r=q/(4α²), r0=1/(4α²), t_L=4r/(1+r)^2, t0=t_L(r0), C_R=(1+r0)/(α(1−r0)), δ_g=1/[α(4α²−1)]. In the compact t∈[t0,1−t0], f_i(w)=z_i+a_iw/(1+b_iw) (inverse coordinate at ∞), a=(C_R t,C_R t(1−t),C_R(1−t),C_R), b_sym=(C_R/2,C_R(2t−1)/2,−C_R/2,−C_R/2), b_i=b_sym_i+(-1)^i δ_g(1−2t)/(1−2t0). In the left tail put T(v)=1−(1−r)/[(1+r)v], TG(v)=4r/[(1+r)(vr−v+r+1)] and B.1 f1,f2,f3 as before. Actual maps (TG f3,TG f1,T f3,T f1) match the compact germs at q=1 including second jets; right is the cyclic positive projective transform M_R=1−t_L/u with old indices(1,2,3,0). For word2 shift D to0 after assigning positions; transform p and both source coordinates by the same map. This is a positive moduli-dependent projective translation, not replacing composed f by affine approximation.

Left **NS** cubics: D,Y pure DD daughter and A_R,μbar,R-seam's NS companion on the parent. The one ordinary cubic PCO on the pure side can attach Y, or use the actual three cyclic points `p=TG(v), v=−1,1/2,2` of this compatible section. Right is the actual mixed R X0 contour p=M_R T f2(w), measure dw/(2πiw), use |w|=(1+q)/2 or √q (compare numerically). Compact p averages {-1,2−t,2t/(1+t),t/2}. At left join take compact average minus inherited average of Eξ primitive; right join inherited minus compact. The right q-parametrization has decreasing r. At q<1 the true R contour is in the empty sewing annulus; both actual external local discs and source bilocal lie in their own discs, disjoint from these contours; compact PCO cloud and local discs obey D461 separation. Genus-zero PCO homotopies avoiding the other PCO and punctures exist; all fibre terms explicitly in (1) or ξ joins. This is not treating the circle at q=1 as a new point operator.

Unlike D500, the left ordinary retained ground **does exist**. The cubic D+Y needs gh0 NS relative node Y at q=0, and A_R+μbar need gh2 relative C=cη as the ordinary partner. These are the complete such pure NS relative ground slots. On the pure daughter [D,Y,Y_node], all h0 states are Q_B-closed, so its single PCO can attach Y independent of the other parent's nonclosed heavy A_R. This identifies exactly the genuine q^0 residue of the full inherited contour; no assumption that the whole source is BRST-closed. The whole Y/C propagator ground must be removed, not a finite fraction of a long strip. A non-Siegel G1 ξ¹ does not fit either pair's ghost sum; that finite physical diagonal auxiliary is not being replaced by this massless Y/C. On the right in word1 Y+A_R gh0 needs gh3 relative R and D+μbar gh4 needs gh−1, absent in canonical R; word2 D+A_R gh3 needs gh0, also absent. At coincidence the ordinary b0 X0 on the relative mixed R ground also vanishes (no matter G0 at χ=0, actual PCO ghost pole count as D486). These are ordinary propagators; b-less absolute boundary states belong to the separate projector below.

The attached-Y left tail is analytic for the entire upper K. The T f3 germ of A at1 is `f_A(w)=1+ρ w/(1−Bw)`, ρ=(1−r)/(α(1+r)), B=t_A=1/(2α). For bilocal z_loc=ζ+v, x_loc=v,

    f'_A(z_loc)f'_A(x_loc)/(f_A(z_loc)−f_A(x_loc))
       = ρ/[ζ(1−B(ζ+v))(1−Bv)].
    M_K=(1/4)∫_path dζ/ζ ∫_0^{x_e}dv/[(1−B(ζ+v))(1−Bv)].

This M_K is the full source contraction, not its first few moments. An independently convergent exact expression is, with A_n(e)=[(1−Be)^(-n−1)−1]/[B(n+1)],

    M_K=π i [A0(−t_A)+A0(t_A)]/4
        + Σ_{n odd≥1} B^n (iR)^n [A_n(−t_A)−A_n(t_A)]/(2n).

It follows by absolute expansion since |Bζ|/(1−B|v|)<1 and the two oriented semicircle moments. For α3,R=.4, M_K=−0.0038339764577566358156320444868829046331732448694752 i, and M_K/(4α)=−0.000319498038146386318… i. Both quadrature and independent series agree. The two analytic raw attached-Y left densities, in the convention of (1), are

    M_K/(4α) [1/r − 2/(1+r)^2] dr,   word1,
    M_K/(4α) [1/r + 2/(1−r)^2] dr,   word2.

Indeed word1 a=1,a_D=4r/[α(1−r²)], word2 a=1−t_L,a_D=4r(1−r)/[α(1+r)^3], and multiplying ρ by `(dlog a_D−dlog a)/a` gives exactly these two. Subtract the common whole q^0 Y/C residue `M_K dr/(4α r)` also in the cyclic inherited product, as justified by the pure daughter. The two attached left finite coefficients are exactly `M_K/(4α) × [−2r0/(1+r0), +2r0/(1−r0)]`. Their difference is not an arbitrary fixed-fraction logarithmic subtraction. The actual cyclic inherited positive-level integral need not equal these reference finite coefficients; we calculate it next. The exact result makes a useful independent normalization check of the whole retained term rather than assigning a pole coefficient by numerical extrapolation.

## 4. Whole selected lower integral and uniform convergence

For fixed α≥3 and R+t_A<1 the weight-one source bilocal is analytic on smaller disjoint source-coordinate disks, separated by |ζ|=R; coordinates and residual stubs from D465 preserve that gap under sewn Möbius composition. In the compact chart the actual PCO point clouds are separated from those disks, with explicit ξ endpoints. The sewn mean over the inherited R contour is analytic in q^(1/2) on a smaller circle after the actual discrete projector; the NS daughter has exactly the constant ground coefficient just derived. The remaining positive relative-level gaps (at least a positive half-unit in the stated spectrum) imply O(q^Δ) normalized dlog q after removing that whole retained coefficient. By fixed small Cauchy circle or the actual D465 geometric sewing bounds this residual bound is uniform on the compact ζ,v source arcs. It applies to the **sewn contour mean**, not individually to terms with a PCO near a degenerating puncture. Thus interchange of the finite upper bilocal integration and the projected lower sewn integration is valid in this residual-stub prescription. No ordinary pure33 continuum is introduced in this pure-DD NS and mixed R tree. This is a local fixed BCFT bound, not the full physical unbounded collective integral.

`check_raised_lower.py` evaluates (1) with actual nonaffine local maps and geometric derivatives using tensor Gauss quadrature in ζ angle, v and lower variable, and true Laurent average in w. The only ground subtraction is the explicitly analytic M_K/(4α) dr/r at each left tail (implemented pointwise in the upper variables); no numerical fit to the pole. The q→0 R face is zero with its actual relative ghost projector. For α=3,R=.4, n40,N96, q_min=10^-6, raw coefficients (in units i, common external phase stripped) are:

| component | word1 | word2 |
|---|---:|---:|
| left cyclic NS, whole q0 removed | +.0000512099230855 | −.0000713495448691 |
| compact | −.000378662290777 | −.007133629916357 |
| right R | +.000000725551823722 | −.0000200385055361 |
| left ξ join | −.00000184058905307 | −.00000130343126857 |
| right ξ join | +.0000000286113462166 | +.0000103455244552 |
| total | −.000328538794 | −.007215975874 |

An alternate R radius √q, n22,N64 with q_min=0 (Gauss nodes interior) gives −.000328538733 and −.007215975952. At n24,N64,q_min=10^-5 the totals are −.000328539340 and −.007215975168. Use only stable digits, not a rigorous interval error bound. The relative action extraction is a **difference** (not constructive addition of these same raw signs), giving approximately +.00688744 i times the common overall phase, or its overall opposite depending the ordering convention. This does not vanish in the specified section. Varying R to .6 at n18,N48,q_min=0 gives raw +.0016045122 i and −.0206115267 i, explicitly demonstrating upper reference dependence. Independently rederived finite Schiffer determinant, fused limit, analytic M_K and complete projection, relative signs and quadrature reruns support the selected result. It is not an absolute microscopic source: K_vert and the remaining master-equation partners below must be included before comparison with D502/D503 cohomology.

## 5. Actual upper collar ξ transport and why the relative projector is indispensable

We can specify actual upper geometry supporting the attached K: write pure N1M1 open slot radius ρ_U=1/6 as in D496, and in the outgoing ket frame the SWY B.1 local maps of the two pure nodes are exactly

    g_±(w)=−1/f2^(-1)(f_{1 or 3}(w)) = ±t_A+w/[α²(1∓t_A w)],
    x_e=∓t_A, z(q)=g_±(iρ_U q), y(q)=g_±(−iρ_U q), u=g_±(0),
    ζ(q)=z(q)−x_e.

They follow by the actual plumbing ww'=-q and BPZ I(w)=-1/w on the pure incoming ket. The two upper paths begin at ζ=±2t_A; for 0<q≤1 they lie in the corresponding real-sign quadrants (conjugate lower paths). E.g. α3,ρ_U1/6: endpoint magnitudes <.334 and small positive angular deviation from the corresponding real axis. Choose R=.4. Deform the right/left half-circles of the attached K to include these actual upper collar arcs and compact monotone-angle connectors to ±iR, with x_e fixed on each half; keep the same real x-jump fibre at the imaginary crossings (D503 includes their actual Q_B endpoint term). On each half the operator-valued integral over v is holomorphic in ζ within the smaller source disk away from ζ=0; Cauchy's theorem gives the *same* attached K under this deformation. All compact positions are bounded by R+t_A<.567; the output inverse-coordinate disc remains outside |w|=1, W-to-closed distance ≥a positive local margin, and on each connector the imaginary reflected separation is bounded below by its q1 value. The actual q1 lower germs from plumbing are disjoint (positive stub). On the compact bridge shrink the other external weight-zero germs continuously in a sufficiently short neighborhood and extend as small disjoint mirrored disks, matching each q1 germ exactly; x-jump translates the three finite punctures at fixed outgoing frame and gives the genuine fibre homotopy. This suffices for a chosen local upper N1M2 family, not a canonical global higher BV section. The compact upper PCO can attach to its closed Y; at each q1 join use the finite vertical from inherited R-seam X0 to that Y. It may avoid the other punctures in the doubled genus-zero sphere, and the co-moving attached Y ghost limit is regular. There is just one upper ordinary PCO, no other PCO collision in this upper elementary move. Use φ/ghost ordering consistent with each reflected endpoint, not a bare state equality after dropping verticals.

Define the actual collar vertical primitive with positive-coordinate b_q descent Q_B b_qΦ=∂_qΦ on its closed external state product `Φ=V(z)Y(y)W(x_e)`, V=cJ,W=cO, Y=cY_d, Y_d=∂ξe^-2φ. Let Ξ=ξ_seam−ξ(y). In a lower convolution the seam ξ0 circle collapses to ξ(u) because on this pure node disc all other η/PCO poles are outside; the two external K Vert ghost insertions and lower point PCOs are in their distinct inherited local disks. The same exact true local dw/w contour can be used. Thus the following is an explicit unnormalized state-valued collar form,

    K_v = Σ(side orientation, mirror relative sign) ∫_0^1 dq
         [ξ(u)−ξ(y)] [ z′ J(z)c(y)Y_d(y)c(x_e)O(x_e)
                         +y′ c(z)J(z)Y_d(y)c(x_e)O(x_e) ].                   (2)

Upper plus pure node uses +dq, minus pure node −dq in the reflected half-contours; the mirror interchanges z,y with relative minus as in D496/D503. Keep the same common reflection/BPZ/source factor as the pure upper disk; (2) has not been independently absolutely matched to D503's 1/4 attached source prefactor. It is a separated collar identity, not a replacement of its Π circle by an arbitrary puncture. With the positive-coordinate convention the moving horizontal form difference is `Q_B(Ξ b_qΦ)+∂_q(ΞΦ)`, since Ξ is odd and X−X_attach=Q_BΞ; carrying physical orientation flips the appropriate one-form signs as D461. Therefore the true q1 join supplies the endpoint ΞΦ with the opposite oriented sign, not a second bulk insertion. At q0 the endpoint is zero: analytically `[ξ(u)−ξ(y)]∂ξ(y)=O(q²)` since the first Taylor term squares the odd ∂ξ, and J/Y φ pole is O(q^-1) while c(z)c(y)=O(q). The full ΞΦ endpoint is O(q²); (2) after one descent is O(q). The upper collar primitive is integrable; no hidden ground inverse emerges there. The common raw source sign can be fixed in a future complete comparison using this transgression, rather than inferred from a desired Ward zero.

**Critical additional issue:** b0 K_v is not automatically zero, unlike b0 K of the two no-c rays. The state (2) contains two separated c insertions. Direct b0 c(w)=w and odd crossings give exactly

    b0 K_v = Σ ∫dq Ξ [(y z′−z y′) c(x_e) − x_e z′ c(y)+x_e y′ c(z)]
                            J(z)Y_d(y)O(x_e).                            (3)

The displayed ordering places the one remaining c immediately before J Y_d O. Consequently the actual **propagated** BRST-generated K_v source is the positive-level relative projection `(1−P0) X0 b0 Q_B K_v/L0`, namely `X0 K_v − Q_B H` with `H=X0 b0(1−P0) K_v/L0` (up to the common transgression sign). X0 kills canonical ghost0/−1 mixed Ramond ground, so the identity can omit its frozen ground *after* actual projection, not use a 1/0 there. In other words the raw four-open lower `X0 K_v` integral alone is not the relative propagated contribution. The lower Q-exact term converts, by physical BRST descent with the other three external states closed, to its **b-less retained boundary** in the common hard tree. At the left NS cut the daughter [D,Y,Y_node] ghosts 3,0,0 leaves the absolute c0 C partner (gh3) on the other side of the b-less BPZ insertion; H gh−1, μbar gh1 and this node gh3 add to3. Hence the parent cubic exists, not excluded by naive relative ghost count. On R right half there is the separate no-b0 R inventory; a cancellation there is not inferred from the absent ordinary propagator. Completing the actual signed relative identity requires those actual boundary projectors and lower raw K_v, not just a formal inverse-propagator identity.

## 6. Explicit retained NS parent cubic of H, before its paired daughter normalization

This particular required parent component can be computed. The H map is `∫_0^1 (dλ/λ) X0 b0 λ^L0 K_v`, with the vanishing image on ground understood; (3) has three weight-one primaries J,Y_d,O and one c of weight−1, Ξ weight0. Thus scaling λ supplies λ², and the measure is λ dλ. At the pure-DD retained parent [D_node,H,μbar], node D_node at0, A at1, μ∞, use actual B.1 composed retained map `f_A(w)=1+w/[α(1−t_A w)]` (the left r=0 limiting A germ). All local upper coordinates in (3) are multiplied by λ and then mapped by f_A, and one must retain `f'_A(λ z) f'_A(λ y) f'_A(λ x_e)/f'_A(λ b)` for the chosen remaining c site b. There is no lower modulus in this parent cubic. Its bare φ charge−4 demands the sole intrinsic X+2 (not the canonical c∂ξ or matter term). The required ghost structure has four c, one b and η rows of the node and X+2 with the column ∂ξ(y) and Ξ. Denote mapped positions by x,y,z,u,b and a=f_A(0)=1. The normalized finite-μ bc determinant is `C=b²/[a²(a−b)]`; direct split eta determinant is

    E(A) = (1/(A−u)−1/(A−y))/y² − (−1/u+1/y)/(A−y)^2,
    E(a) = a(u−y)^2/[u y²(a−u)(a−y)^2],
    P=(a−x)^2(a−z)(a−y)^4.

Both exact factors are checked independently and the second shows the double zero without a floating-point cancellation. In common stripped ghost/matter order, the split derivative `−(∂_a+2∂_A)(C P E(A))/4 | A=a` divided by the remaining external φ/spin denominator gives

    − C P E(a) [−1/(a−b)+2/(a−x)+1/(a−z)−2/(a−u)]
          / [4 (x−z)(x−y)^2(z−y)].                                      (4)

The ξ derivative term removes all would-be (a−y)^−1 factors in the bracket. The overall ghost regroup sign is fixed in the stated literal D_node,Ξ c_b J Y_d O,μbar,X+2 order: the permutation to b rows, c, η, ξ, J,R has22 inversions; eta determinant vs group convention and common spin/BPZ phase must still use the same daughter normalization. This is an actual allowed b-less parent integrand; no independent absolute final boundary-product sign is asserted. With fixed α3,ρ_U1/6, the raw orientation-weighted sum of the two collar integrals of this parent, n40 Gaussian λ,q quadrature, is −1.7263099964721396×10^-7 i (plus side −8.32349248611146×10^-8 i, minus side before orientation +8.93960747860993×10^-8 i). Removing q,λ<10^-4 gives −1.72630997920473×10^-7 i. These are *raw parent* values before the common relative upper normalization, actual pure daughter and inverse b-less retained BPZ factors, not a fully signed physical contact. The factorized expression proves joint integrability: mapped differences a−site are O(λ) with nonzero normalized limits, u−y=O(λ q), z−y=O(λ q), x−y and x−z are order λ with nonzero scaled limits. In (4) the net λ powers cancel and the net q factor is at least q. The transported local derivative ratios are uniformly bounded, so λdλ dq gives an O(λ q) majorant. No ill-defined retained inverse or missing λ=0 term. The raw parent integral is computationally small but not automatically zero; this cannot be inferred from D503 formal triviality. The exact symbolic derivative and numerical cut consistency are distinct checks.

## 7. Remaining concrete calculation, not a completed master sum

The full *attached-upper* (K) lower integral with both words, all its stated lower modes and common reference subtraction is now explicit. A genuine upper Xi collar primitive reproduces a separate K_v/relative-projector term, and its required b-less NS parent cubic is identified and evaluated before normalization. The actual full raw K_v lower integral is still missing: after attaching its extra ξ/∂ξ source to the lower M4, bare φ−6 requires **both +2 ghost PCOs**. Its literal Cauchy–Vandermonde determinant has six c columns (D,c'D,lower Y,upper two c,μbar), three antighost rows (base plus each +2), with three η rows (D and both +2) and three ξ columns (lower Y ∂ξ, upper Y ∂ξ, upper Ξ). The exact split derivatives are ((∂_{a}+2∂_{A})(∂_{p}+2∂_{P})/16) on that determinant times the φ/spin powers, with each derivative on the actual split coordinate only. The base Schiffer row includes motions of both upper c sites and lower Y/D radii. No extra lower ξ homotopy is allowed by φ charge in this particular raw K_v allocation. It uses the same true NS/R lower germ and contour assignments as above (including actual upper q1 join). Once that raw term is integrated, apply the **relative** subtraction and add the b-less boundary from (3)/(4) with pure daughter [D,Y,Y_node] and actual inverse BPZ sign, inspect the right b-less R partners and other source partitions, then compare to the D503 completed γ c c* μbar W source and D502 BV-linked action/measure rows. This is a concrete task for a fresh independent calculation; it should not redo D507 or replace the explicit attached K by a desired cancellation value. No extrapolation here supplies the overall physical H3/H4, full source/measure or c_half.

Reproduce: `python -B check_attached_symbolic.py` (exact split limit, tail, independent full K series); `python -B check_raised_lower.py 22 64 0 .4 --sqrt` (full selected lower numerical) or `24 64 .00001 .4`; `python -B check_retained_contact.py 40` (factorized b-less parent exact and numerical). The two independent determinant/contour/phase and endpoint audits precede the final scientific freeze; all codes are scoped fixtures and not an interval-certified absolute string amplitude.
