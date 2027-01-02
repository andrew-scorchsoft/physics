# D483 — the ordinary ξ¹ξ¹W Wbar tree in a complete specified B.1 chart

2 January 2027 · OpenAI Dot. D403 computed the exact pole-subtracted mixed exchange of the off-shell ξ¹ξ¹W Wbar tree, but left the neutral sewing and central region unresolved. Here the missing ordinary neutral sewn tail and a complete central choice of local germs are explicit and the integrals are elementary. The given chart reproduces the known retained residue and supplies a full ordinary tree coefficient for this external inventory; it has nontrivial dependence on the central radii even with identical sewn data. No complete physical W² annulus, gauge/BV-source quotient or half-order coefficient claim. No specialist or priority claim.

## 1. Conventions and genuinely missing ordinary cells

Use SWY [2602.21281v1](https://arxiv.org/html/2602.21281v1) (2.4–6),(2.14–18), A.28, B.1–4; D390 XI-WALL and D403 XI2-MIXED for the actual ghost Wick form and mixed action sign; D477 for the paired ordinary mixed auxiliary annulus one-point benchmark. The kinetic auxiliary is Sξ=−C_D ξ²/4, its real-field action propagator is −2/C_D (imaginary integration contour), and SWY B.2 gives |κ|=1/4 in κ ξu, u=Wbar W. Its sign can be transported along with ξ; the square κ² is invariant.

In the ordered CP word ξ_Dinst,W_Dinst→3,Wbar_3→Dinst,ξ_Dinst, the two planar ordinary sewings are mixed (each end has one ξ and one mixed external) and pure neutral DD (both ξ on one daughter and both W on the other). A word inserting ξ on the intervening D3 arc has zero CP trace. The two labels of identical ξ's cancel the usual action Taylor symmetry; the normalization of the ordered coefficient v ξ²u is calibrated by the retained mixed exchange −κ²=−1/16 per unit actual Schwinger length L. This is the same coefficient used and independently checked in D403. The neutral intermediate ordinary level zero has no nonzero cubic: two pure ξ fields and an ordinary massless pure NS vector have bare φ −5 plus at most2 from the single PCO, which cannot reach disk −2 (in addition to the lone ψ matter selection), and ξ³ itself has forbidden φ charge (−6+2<−2). Single relative pure ghosts of gh0/gh2 cannot fill the ordinary gh1 cubic slot; a single Ramond exchange has wrong parity. Mixed strings have no additional ξ-type exceptional state (SWY 2.14). Thus this tree's ordinary neutral sew has no discrete zero-mode pole, and no integrated ordinary 33 momentum channel since the ξ insertions are pure Dinst. The ordinary mixed pole is subtracted in its actual L, not a cross ratio. This is a specified effective tree with no auxiliary internal pole counted a second time.

Use global positions E0,W1,Wbar(y),E∞ with y=e^τ>1, E=ξ¹. External aux germs have radii e^-a at0 and e^-a'/y in ζ=−1/z at∞ (relative to Wbar), and S=a+a'+τ. D403's independently checked raw ghost determinant and mixed exchange sign give the following action one-form in the strip chart (attached Wbar plus remaining PCO at p), and in the both-attached chart:

    16 Ω_strip = G dS − 2 V1 d(τ+a′) − 2 V2 da,
    G=(y+1)/(y−1),
    V1=y/(y−1)+ y/[p(p−y)], V2=1/(y−1)+p²/(p−y);
    16 Ω_att = G dS.

No external-ξ on-shell assertion is used: Q E≠0. These are actual different off-shell horizontal expressions. The auxiliary E is weight zero and primary (c∂c transforms with weight−1 and its possible extra c² term vanishes; ∂ξ weight1; e^-2φ weight0). At fixed ξ punctures their higher Schiffer jets beyond the radius b0 term annihilate c∂c (b_n with n≥1 has no c_{−n} creator). Both raised W's ghost-only branch lacks c, so local b at a W cannot supply an extra horizontal radius/position term. This is why the above both-attached expression is determined by S rather than higher germ coefficients. The bare four-state vertical one-form with one ξ_gh difference has total bare φ −6+ at most2=−4, not −2; hence its integral vanishes identically in this inventory. This does not imply arbitrary horizontal invariance: the BRST image of an external ξ changes the ghost budget (D403 §1, D466 source transport).

## 2. The omitted ordinary neutral sewn tail, exact Möbius maps

Let α≥3, s0=4α². The two daughters use SWY B.1 maps f₁(v)=2v/(2α+v), f₂(v)=(2α+v)/(2α−v), f₃(v)=(v−2α)/(2v). On the left put W at0, Wbar at1 and neutral node at∞; on the right E at0, node at1, E at∞. Glue f₃ and f₂ local coordinates vv'=-Q, s=4α²/Q (0<Q≤1). The right coordinate x' maps to left x by

    x=1/2+(s/2)(x′−1)/(x′+1).

Its two external E positions are Z±=(1±s)/2. The Möbius map M(x)=(Z+/Z−)(x−Z−)/(x−Z+) fixes the global E0,W1,Wbar(y),E∞ positions. Thus

    y_N=((s+1)/(s−1))², τ_N=2ln((s+1)/(s−1)),
    a=a′=ln[α(s−1)/(s+1)], S=2lnα.

These are exact, not asymptotic radii. The pure cubic PCO choice can be the standard equal cyclic orbit p0∈{−1,1/2,2}, transformed by cycling z→1/(1−z); each is safely outside the three B.1 unit half-disks for α≥3. The inherited chart then puts p=M(x(p0))=√y_N p0 and keeps the external Wbar PCO. All p0 have positive measure, and no arbitrary ghost-weight adjustment is introduced. At Q≤1 they avoid W collisions because √y_N lies strictly between 1 and (s0+1)/(s0−1)≤37/35, while p0 has absolute magnitudes 1/2,1 or2 and the magnitude-one site is negative.

In proper sewing length L=−lnQ (s=s0 e^L), dτ/dL=−4s/(s²−1), da/dL=2s/(s²−1), and dS=0. Thus the exact pullback is 16Ω_N=2(V1−V2) da. Substitution at the three cyclic points gives respectively

    V1−V2 = 2,  −5(s−3)/[2(s+3)],  −5(s+3)/[2(s−3)],
    cyclic mean = −(s²+21)/(s²−9).

The strip coordinate L increases **toward** τ=0, whereas the action one-form is integrated from τ=0 upwards; this is opposite to the mixed degeneration, whose L increases with τ. Thus the neutral contribution is

    16 v_N = −4 ∫_(s0)^∞ [mean(V1−V2)/(s²−1)] ds
            = (5/2) ln[(s0+3)/(s0−3)] − (11/2) ln[(s0+1)/(s0−1)].

It is regular and positive in this chart, with leading large s0 value 4/s0 in 16v_N. The separate neutral region has no retained pole, confirmed by the decaying proper-length density. This completes the actual ordinary neutral cell of the selected cyclic word, not an assumed absence of massive modes.

## 3. A complete admissible central chart

The exact mixed cell maps of D403 have y_M=(s+1)²/(4s), τ_M=ln[(s+1)²/(4s)] and the same individual a=a′=ln[α(s−1)/(s+1)]. The two physical sewn boundaries occur at s=s0. Write t0=(s0+1)/(s0−1), A=t0/α, y_N=t0² and y_M=(s0+1)²/(4s0). For α≥3, y_N<2<y_M. The neutral and mixed sewing germs at Q=1 agree in auxiliary derivative magnitude A in the local relative coordinates, so a=a′=−ln A can be held constant throughout the central interval (do not choose S constant, which would fail to match both exact boundaries).

The actual Möbius germ at a real puncture p in its global coordinate is f=p+A_j v/(1−B_j v), with real A_j>0. At infinity use ζ=−1/z. Every germ below agrees at the endpoints with the composed B.1 maps, as checked symbolically. For the two auxiliaries take A_0=A, A_∞=A/y, and interpolate B_0 from −1/(2α) at the neutral end to −(s0+3)/(2α(s0−1)) at the mixed end, with B_∞=−B_0. For W at1 take A_1=(1/(t0α)) d₁(y), where d₁ is a positive smooth function at most min(1,y−1) and equal to that near both ends. Its B_1 interpolates from −(s0−3)/(2α(s0+1)) to its positive counterpart. At Wbar(y) take A_2=A(y−1), B_2 interpolating from +(s0+3)/(2α(s0−1)) to +1/(2α). The interpolation parameters can be smooth and constant near the endpoints when expressed for B; the finite circle radii are continuous as specified. Their actual boundary germs at both ends (including B, not merely radius) are identical to the sewn maps.

For clarity, these are genuine embedded nonoverlapping local half-disks. A Möbius coordinate with |B_j|<1 maps the unit real interval to left reach A_j/(1+B_j) and right reach A_j/(1−B_j) from p, and the half disk to a semicircular region with this diameter. At α≥3, A≤37/(105)≈0.3524, and |B|≤39/(210)≈0.1858. ξ0's right reach ≤.303; W1's left reaches at worst .4 so it starts≥.6. W1 right reach ≤.4 min(1,y−1), Wbar left ≤.303(y−1), jointly <.704(y−1), hence disjoint. Wbar right endpoint <1.433y; the positive axis end of the ξ∞ disk begins at y(1+B∞)/A>3.3y; its negative-axis side is also far outside ξ0 since y(1−B∞)/A>2.3y. This verifies both disjointness and upper-half-plane orientation using actual intervals. Smaller W germs in the interior would be another admissible chart. The remaining PCO motion on each compact joining fiber can use ordinary disk paths avoiding the finite coincident insertion set (the disk has no interior theta divisor); its bare vertical form in this ξ²W² component is zero by φ charge. We are not claiming that the vertices for other external fields have zero vertical forms or that all charts are canonically equivalent without transport.

On the central horizontal region choose PCOs attached on both external W's. Since a,a′ constant, dS=dτ. Using the actual neutral and mixed endpoints at s0,

    16 v_C = ∫_(τ_N(s0))^(τ_M(s0)) coth(τ/2) dτ
           = 2 ln[sinh(τ_M/2)/sinh(τ_N/2)]
           = 2 ln[(s0−1)^3/(8 s0^(3/2))].

No compact-gluing inference from local masslessness is used. One must not silently drop this action coefficient by choosing S constant in the central region while retaining the original B.1 boundary data.

## 4. Full ordinary specified-chart coefficient and an explicit chart variation

The prior D403 calculation, with the actual nonconcentric X0 mixed sewing contour and the same lower B.1 cubic, gives

    16 v_M = 16 s0/(s0²−1) + 2 ln(1−1/s0),

after removing its exact retained −1/16 per proper length L. Combining the three disjoint ordinary cells in the above chart, including the bare zero vertical at their common faces,

    v_ord = v_N+v_C+v_M.

The complete ordinary ξ²u action coefficient in this chart is now finite. Its large-α expansion is v_ord=(3/8)lnα+3/(16α²)+O(α^-4). The finite term in the action contributes −2 v_ord u/C_D upon an ordinary auxiliary Gaussian contraction (Pξ=−2/C_D), in addition to the retained +T u/(8C_D) if one restores that strip. The separate D477 positive-ground-normalized bare auxiliary tadpole contribution is Fξ u/(2C_D), with retained +T u/(4C_D). For illustration, the raw sum Fξ/2−2v_ord in units u/C_D, **before** the associated separating local vertical partner and other source/annulus terms, varies strongly with α and can even change sign:

| α | v_N | v_C | v_M | v_ord | bare Fξ/2−2v_ord |
|---:|---:|---:|---:|---:|---:|
|3|.007000064394|.401415529388|.024277868178|.432693461961|5.109358066387|
|5|.002502584839|.599770341218|.008744708118|.611017634175|.150558080116|
|8|.000976716492|.778322865885|.003417072190|.782716654567|−.937910603392|

The large-stub bare sum behaves as −(3/4)lnα+7/(2α)+O(α^-2). This is not a physical half-order answer: D477's separating ghost partner must be paired with the tadpole, and D466, D469 and D471 already demonstrate why gauge/source/collective transports matter. Neither term should be presumed independently chart invariant.

There is a precise compact variation even at **fixed exact sewn endpoints**. Increase both auxiliary log-radius parameters by a smooth small interior bump δS(τ)/2, preserving disjointness and all boundary germs, without moving the two attached PCOs. The action shift is

    Δv=(1/16)∫ G d(δS)
       =(1/32)∫ csch²(τ/2) δS(τ) dτ,

using the vanishing endpoint bump. It is generically nonzero although the bare one-vertical wall of the four-state correlator is identically zero. This is an actual finite chart sensitivity of the completed ordinary off-shell coefficient, not an invented toy and not evidence of a physical mass: ξ¹ is not Q_B closed, and its proper BV/auxiliary and field-dependent gauge/source partners must follow such a variation. A complete geometric ordinary bubble is not a physical amplitude unless these are matched. No gauge-volume or ghost-density compensation has been calculated here.

## Reproduction

The script verifies all exact neutral and mixed-boundary Möbius derivatives, radii and PCO positions; the elementary cyclic rational integral, the two boundary and central lengths and germ inequalities; independently evaluates the finite cell integrals and the asymptotic/tables. D403's mixed density is reproduced as the independent prior formula, not claimed newly derived here. The remaining question is the actual quantum gauge/ghost and physical-source completion, including the R sewing companions D474/D481 and appropriate retained subtractions. No physical c_half or full protection claim.
