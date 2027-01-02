# D481 — the actual coincident spectator-ghost five-open gauge row

2 January 2027 · Native OpenAI Dot. Exact local and sewn-tree calculation in the D463/D469 compatible cyclic chart, independently hostile-reviewed. No specialist/priority/physical half-order claim.

**Result.** The genuine *ghost* spectator row of D311 (not the physical s/s* vector probe of D480), in the explicit same B.1 cyclic gauge-parameter chart, has finite ordinary projected-word coefficients

```
J_g1(α) = −P(α),  J_g2(α) = 0,
P(α) = −1/4 ∫_full lower four-cell [ W dx + (V+1/8) dlog a0 ] .
```

The overall unit spin-pair factor is stripped here, and P has the D469 convention. At α=3, J_g1=0.6881732055617654936689793741872381. The literal raw cubic normalization is T0=+1/4 with common disk norm suppressed. Thus the correction in this specified charge-conjugate ghost spectator probe is +4J_g1 u/C_D = −4P u/C_D relative to its cubic, where u=barw w and C_D=π³/g_B. In D311's coefficient notation this is the **raw** gauge-parametrization row β_raw=−4P/π³, not yet the physical Haar/quantum measure coefficient. Both cyclic words, the actual massless subtraction and the finite auxiliary-cubic condition are included below. The α-dependence is a chart dependence, not an observable. The physical parallel vector row in D480 instead has two equal P words; do not identify these raw probes or their gauge-density interpretation without the actual proper BV/source/parameter transformation.

Primary: SWY [2602.21281v1](https://arxiv.org/pdf/2602.21281v1) (2.5–14), A.22–29, A.36–40, B.1–4; Sen [2012.11624v2](https://arxiv.org/pdf/2012.11624v2) §6.4 (6.44–54) and App D, which uses a coincident spectator and independently checks his bosonic ghost/vector result; Sen [1408.0571v4](https://arxiv.org/pdf/1408.0571v4) Schiffer/vertical forms; MSV [1907.10632v2](https://arxiv.org/pdf/1907.10632v2) canonical sewing. D311 GHOST identifies the missing five-open ghost coefficient and raw arc primitives, D452 gives the actual exceptional quartet, D463/D469 compute the compatible tree, and D468 explains why a rigid CP conjugation alone does not fix the quantum density. These prior results are credited; this is the direct ghost-row calculation rather than another proof of ghost/vector equivalence.

## 1. Actual states and zero-horizontal reference

Let D=c∂cη (ghost3, canonical pic−1, φ0) be the spectator ghost antifield, Ys=c∂ξe^-2φ (ghost0, pic−1, φ−2) the spectator ghost, and Yg the same canonical ghost operator with CP E00. W and Wbar are the actual canonical mixed NS physical states. All are BRST closed at zero displacement and coincident spectator: D=−c0 C in the D452 NS quartet, QC=0 and M_NS C=0, and QY=0; the common spacetime supercharge preserves ghost number. There is no BRST relation from the gh0/3 cohomology pair to the physical vector gh1/2 pair.

We compute the **charge-conjugate** spectator orientation D=E0s, Ys=Es0, W=E03, Wbar=E30. This is the two-word cyclic convention of D463/D469 (D311's original example uses ξ=E0s and ξ*=Es0 instead, i.e. the opposite rigid charge). Tracing CP matrices with D first gives exactly

```
1: D Ys Yg W Wbar,
2: D Ys W Wbar Yg.
```

The ratio below is in the conjugate probe with its own cubic; reversing the charged probe reverses the baseline rigid charge and requires the corresponding graded field convention. We do not assume equivalence of independently chosen ghost charts. With distinct external labels there is one tensor per allowed cyclic ordering, not an extra doubling of each word. The conjugate mixed pair is already counted.

Ghost sum5, total picture−5, φ charges (0,−2,−2,−1,−1), three PCOs and two b. Attach X0 to both Ys and Yg, each giving precisely +1/4 identity by SWY A.28 and the D452 ghost OPE; attach the third to W. The horizontal φ charge is then −1 (matter W) or 0 (ghost W), not the disk's −2, so the reference horizontal Ω2 is identically zero. A vertical one-form in the unfused chart uses a ξ endpoint difference and both remaining X+2 ghost terms; matter just the two bottom W twist/spin pair. Two vertical directions have φ at most −6+2=−4, and are identically zero. This makes the oriented primitive independent of order of PCO moves with the same endpoint labels. It does not make arbitrary global attached choices automatically gluing compatible.

Use the D461 literal raw positive-coordinate b residue and PCO endpoint order, so that physical Schiffer flips the one-b sign, and for the actual section Ω_actual−Ω_ref=−dV_raw. Thus J_global=−V_raw in this zero-horizontal reference. The product PCO orbit is exactly the D463/D469 compatible cubic/quartic chart, not an arbitrary flat arc cutoff. B.1 cubic PCO orbit is {.5,2,−1}, uniform; parent quartic has uniform cyclic compact interpolation and its actual two-cubic tails. All remaining formulae use this fixed chart.

## 2. Relative normalization, exact reference swaps and generic raw determinant

Normalize D at0, Ys at1, W at infinity, Wbar at t<0. Let N denote the unit *pre-PCO* matter spin pair normalization, so the W top superdescendant correlation is +N/(u−v)^2 prior to its two −1/2 factors. The mixed canonical W external scaling gives C_D^-1 overall. In raw order [c_0,c'_0,η_0,c_1,∂ξ_1] the cubic has bc residue −1, η crossing the c at1 sign−, η∂ξ=+1, and X0Yg=+1/4, so T0=+1/4 with disk norm suppressed.

For comparison attach Yg and both Ws. In order [c_0,c'_0,η_0,c_1,∂ξ_1,c_u,c_v,bρ,b_v], remove c'_0 with bρ (residue +) and c_v with b_v (residue−); regrouping bc and ηξ gives +u² at u→∞. Thus Ω_att=k dlog a_*∧dt, k=−N/16 including the two −1/2 matter PCO coefficients and X0Yg=1/4. Its primitive is A=−k t dlog a_*.

Moving Wbar PCO from t to spectator Y at1, leave Yg attached and Wghost=−η e^φ ΔS/4. Ordered η rows(0,u) versus ∂ξ(1), ξ(t)−ξ(1), give determinant

```
det = u(t−1)^2/[t(u−t)(u−1)^2].
```

The ηη ξξ order sign is minus. φ factor (u−1)^2(u−t)/(t−1)^2 and W bottom matter N/(u−t) cancel its powers; moving the odd e^φ/φ/spin across the remaining ghosts adds the actual common minus. Radius b residue and translational b residue then give (checked independently by explicit ordered Wick contraction)

```
V_swap = k[dt/t − (1−t)dlog a_*],
A+V_swap = k dlog(t/a_*) .
```

This exact logarithmic differential explains why the apparently different horizontal sections of D311 do not fix the cutoff integrals without their boundary terms. Independently switching the third attached W∞→Wbar t after both Ys have been raised gives V=k[dlog a_*−dt/t], again exact, with ξ difference order fixed. It is permitted to use the corresponding local zero reference at a nested component only with this endpoint bookkeeping.

The generic raw vertical determinant is particularly simple. Before fusion list ghosts in the literal order

```
D: c,c′,η ; Ys: c,∂ξ ; W: c ; Wbar: c ; Yg: c,∂ξ ;
X+2_1: η,b ; X+2_2: η,b ; b_ext ; ξ(P)−ξ(Q).
```

For each X+2 operator apply the split differential 2∂_η+∂_φ+∂_b with common −1/4. The φ product is ∏(z_i−z_j)^(-q_iq_j), other matter N/(u−v); the three-b six-c correlator is the usual Vandermonde ratio (c′ differentiated once), ηξ is the Cauchy determinant with the last column the ξ endpoint difference and both ∂ξ differentiated once. The regroup phase of the two W bottom matter/odd φ factors is minus. Fusing W or Wbar replaces c by η and φ−1 by +1, with the −1/4 coefficient; fusing an identity Y removes its factor and contributes +1/4. The same actual ordered determinant gives the two endpoint paths in check_proxy_zero.js. At finite safe q, they agree with the exact dlog reference difference above, rather than treating a numerically ill-conditioned large-T wedge as proof. The symbolic check_proxy_local.py and the axis proof, not the finite-grid runs, establish the limit.

## 3. Actual outer axes and the exceptional daughter contact

Apply the common outer strip cutoff q=e^(−T), integrating the actual lower four-cell with its compact and both sewn tails. For the first word, classify the adjacent pair daughters in cyclic order starting D,Ys. Ordinary zero-level daughter cubic requires total ghost3. Its possible retained inserted ghost numbers are 0,3,2,1,−1. The first three are respectively Y, D and mixed W*, with actual cube X0Y=+1/4 identity on the surviving state. The complementary parents are cyclic versions of the same lower [D,Y,W,Wbar] with normalizations preserving their paired metric. In the literal ghost/matter regroup (odd φ/matter swap), the parent raw primitive is the negative of D469's stripped lower four V,W, and global J=−raw; hence the first three signs in J are +,−,+. The middle cyclic shift x→1−x reverses orientation; the other shifts do not. There is no graded cyclic sign, since D and W,Wbar are odd and a cyclic rotation takes any odd past the other two odds. Thus precisely one net copy of the same normalized lower four primitive contributes.

For the W,Wbar daughter the ordinary zero-displacement vector cubic vanishes (no normal momentum; tangent ∂X/τ has no partner at zero momentum), and the pure finite auxiliary B cube cyclic orbit average is zero in this chosen chart (D463). The fifth edge has no gh−1 zero-level mixed state. For a daughter vertical coefficient without a base b the required total ghost is4. The only further possible ground channel is the W,Wbar daughter with pure NS C=cη; its BPZ dual is B=c∂c∂ξe^-2φ. Other daughter slots either have wrong φ or no corresponding relative/mixed ghost state. This actual exceptional daughter vertical is not zero.

Here is its exact normalization without a guessed BPZ phase. Parent order [B0,D(x),Ys1,Yg∞], both Ys attached. Actual daughter W∞,Wbar0, internal C1, PCO position c∈{.5,2,−1}. B.1 plumbing at parent node B gives local positions

```
u=−e+O(e²), v=e+O(e²), P=−e(c+1)/(c−1)+O(e²),
e=q a_B/(2α), q fixed on the parent tangent.
```

For D at x, W positions u,v, both Ys raised, moving P→u gives H=1/(x−P)−1/(x−u) and the exact literal raw form

```
V=N H/16 [ −(x−u)(x−v)/(u−v) dlog a_D
          +(2x−u−v)/(u−v) dx
          −(x−v)^2/(u−v)^2 du
          +(x−u)^2/(u−v)^2 dv ].
```

The b0(D') residue sign is +, translations D−, W+, Wbar−, and the W φ/matter regroup contributes the minus as in section 2. Expand H→2e/[(1−c)x²], bracket→x²/(2e) dlog(a_D a_B/x²); the actual cubic orbit average 1/(1−c)=1/2 gives +N/32 dlog J_B, J_B=a0 a1/x² in parent labels. Thus J_global contribution is −N/32 dlog J_B. Independent BPZ verification gives daughter raw +N/2 (W∞,Wbar0), literal ⟨C,B⟩=−1, parent raw −dlog J_B/16 with both Y factors, and the same sewn raw +N/32 dlog J_B. No sign fixed by endpoint cancellation.

For the second word the ordinary parent pairs i0/i1 and i3/i4 are cyclic versions of the respective same lower [D,Y,W,Wbar] zero-reference vertex, with opposite x orientations and no graded sign (same identity cube X0Y on the surviving state). They cancel in pairs. The W,Wbar daughter i2 has the same C/B contact, but parent order [B0,Yg(x),D1,Ys∞], invariant J2=a0 a2. The sign of this exact differential is not needed for its vanishing integral at symmetric endpoint products below; the same ordered construction is available. No other allowed daughter vertical term is missed by the gh/picture ledger.

## 4. Exact lower rational integral and common endpoint cancellation

For the lower [D,Y,W,Wbar] parent with positions D=0,Y=x,W=1,Wbar∞, use the same two-Pco cyclic orbit as D469. Let V(x;p,q) be the literal lower radius coefficient in D469's stripped convention (polynomial numerator in check_proxy_integral.py, equal to the prior check_sewn.js VFour), and

```
W(x;p,q)=(p−x)^2(q−x)^2(p+q−2) / [4 p q x² (p−q)^2 (x−1)^2].
```

Their parent average is taken over the four actual cyclic compact pairs or the nine two-cubic tail pairs, with the local a0 scale. The first parent's net generic limit is (V dlog a0+W dx)/4 per unit N, from the ordered signs above, plus daughter −dlog J_B/32. Both tail V means tend −1/8 and W dx is integrable. The surplus exact logarithm from V0=−1/8 is therefore −dlog a0/32. These potential logs cancel exactly in the complete matched endpoint integral, not by fitting a constant:

```
x_L=16 α² q'/(4α²+q')², x_R=1−x_L.
a0_L J_B,L = a0_R J_B,R = −16 q'/[α(-4α²+q')(4α²+q')].
a0_L a2_L = a0_R a2_R = 16 q'/(4α²+q')² .
```

Here q' is the inner strip coordinate at the same cutoff. These products follow directly by composing the B.1 Möbius maps with the cyclic parent normalization (SymPy fixture); the second equality removes the second-word radius integral. Thus the summed first word yields precisely the finite integral in the Decision; the second zero. The cubic-orbit V/W signs, second-word cyclic orientation and paired endpoint products were independently hostile reproduced. No raw additive log left from unmatched truncation may be reintroduced.

The exact rational central integrand is

```
Wavg+(Vavg+1/8)/x
= −(2x⁶+2x⁵−13x⁴−6x³+14x²+13x+10)
    /[72x²(x−2)(x−1)²(x+1)].
```

The tail parameter r=q'/(4α²) has x_L=4r/(1+r)²; left radius a0=4r/[α(1−r²)], right a0=(1−r)/[α(1+r)]. With the actual product PCO positions T(p)=(pr+p+r−1)/(p(r+1)), TG(q)=4r/[(r+1)(qr−q+r+1)] and right map (p−x_L)/p, the sum of left and correctly reversed right tail forms is rational and regular at r=0 (limit −4). check_proxy_integral.py constructs both orbit averages, verifies the endpoint products and V limits, and evaluates the definite rational integral without fitting the full five-point cutoff. For α=3,5,8 it gives respectively J_g1=0.68817320556176549, 1.72605185772156828, 4.01258692530750473. It is an exact elementary function (rational primitives/logs) equivalent to −P in D469. This is not an α→∞ claim.

## 5. Uniform simultaneous corner and projected ordinary limit

The zero reference cannot simply be declared canonical on every seam. Explicit control of this point is needed before applying the D469 rational normal-crossing lemma. At i0/i1/i2 of the first word, one may first move the daughter PCO onto its Y and fuse the +1/4 identity exactly. The surviving external state approaches the canonical node (D, Y, W respectively); the two nearby external factors have become a single nonidentity field. In the alternative factorized placement the parent node PCO is an actual X0 angular contour at local radius c√q on the parent side, not propagation of an invented picture-0 state. Its mode commutes with L0; one can assign its radius within an empty neck. Moving from that placement to the fixed external zero reference is controlled by exact endpoint functions:

* When both Y's are on the daughter, after one Y identity and a remaining Wghost the move from parent endpoint p to spectator Y=1 has
```
V(p→1)=k (p−1)^2/[p(1−t)^2] [dt−t(1−t)dlog a*].
```
In normalized D=0,Y=1,W=∞, local germ p=1+A w/(1+B w) avoids 0 and infinity on its unit puncture disk, hence |B|,|A+B|≤1 and |p−1|≤2|w|/(1−|w|). With t<0, |t|/(1−t)^2≤1/4, |t|/(1−t)≤1, so this is O(q) in inner logarithmic tangents.
* When Y plus W lie on the daughter and both Ys are attached, moving parent endpoint p→W∞ gives V=k/p[dt−t dlog a*]. In the inverse W coordinate its disjoint disk excludes 1/t and infinity, hence |t/p|≤2|w|/(1−|w|). The transition is O(√q). A different W attachment uses the explicit exact swap dlog above, including its matched endpoint.
* Over the five trivalent compatible pair partitions in each CP word choose W or Wbar so that there is one PCO per cubic when possible; if both Ys lie on one daughter, allocate the displaced PCO as the central canonical node X0 contour. In the second word the cuts (Y,W),(Wbar,Yg) leave middle D only and require a third X0 on that middle at the chosen W node; the same p→∞ estimate applies. The small symbolic partition fixture verifies this enumeration. In the otherwise absent fifth-edge case the alternate Wbar reference gives zero generic limit by ghost number; the W swap differential tends zero tangentially because t/a* approaches the constant daughter-local separation/radius ratio. All shared references/contours have the same endpoint labels at incident corners; the two-vertical zero ensures no extra period from reassociation.

These statements establish the generic tangential limits, not a presumption that arbitrary global zero-reference forms have canonical propagation. To prove the *joint* cutoff limit, use the actual rational normal-crossing structure: each separated coordinate difference factors as a monomial in q,q' times a nonzero analytic unit determined by the nearest common cubic component. Same-branch factors carry the actual sewing parameter; different branches approach distinct punctures; exact fused residues are taken first. The D481 form has integer φ powers and the two-BCC bottom contraction, so the global J has a Laurent expansion with finite negative parts. Write on a two-neck chart J=A(q,q') dlog q+B(q,q') dlog q'. The computed finite tangential generic axis limits give A with no negative q' powers and B with no negative q powers. Actual dJ=Ω2 of the original componentwise cubic product has the canonical complete GSO NS spectrum L0≥0 and no negative-level exponents. Thus m B_{mn}−n A_{mn}=0 for mixed negative exponents. Together these imply no hidden mixed-negative term in J. A possible pure one-variable negative term is identical in the actual and axis integrals, so does not affect their difference; the explicit regular averaged lower tails and radius endpoint products also control the summed axis integral. Hence the actual common-cutoff minus axis contribution is O(q_c^δ(1+T)), with δ>0 (δ=1 for the rational meromorphic pieces, the usual positive half-level gap suffices for actual NS sewing). No extra constant from q=q' is permitted. This is the independently hostile-reviewed D469 normal-crossing argument for the present actual maps, with the new ghost-axis and contour checks; not a general claim about arbitrary cross-neck PCO sections.

The complete finite-cutoff tree is the compatible compact cells plus their actual sewn cells with all strip lengths ≤T. Internal faces cancel in Stokes with inherited PCO labels, and two-vertical forms vanish. Thus its finite T limit is the boundary sum just established. Every ordinary level-zero propagator contributes a factor T in the unprojected regulated sewing, and all nonzero positive-level terms converge exponentially with the actual stubs; degree at most two for this tree. Since the **summed** ordinary limit is finite, the T² and T coefficients of the retained ordinary pieces vanish in the sum. Removing the whole zero-level projectors gives its same finite ordinary term, not that each graph separately lacks a zero-level channel. These two charged cyclic words are entirely discrete: a pure 33 intermediate tube would require a consecutive proper subset starting at 3 (Wbar) and ending at 3 (W) along the reverse arc. Since the W,Wbar excursion is adjacent in both words, that reverse subset would contain all five external labels, not a stable proper partition. All actual pure seams are Dinst-type, and mixed seams have a Dirichlet endpoint. Therefore the D3 tangent continuum, important in other D458/D470 graphs, is absent here. The zero-level ghost auxiliary B is a finite non-Siegel contraction, not a singular 1/L0. In a five-tree any B internal edge connects to a cubic leaf with two external fields; ghost sum2 for those two fields is possible only for W Wbar, whose actual cyclic B cubic average is zero (D463). Thus there is no omitted finite B tree in this chosen row. A different chart with nonzero B cube must transform both the ordinary vertex and the accompanying auxiliary.

## 6. Interpretation

The ratio uses the same raw ghost cubic and five-point phase, not a physical spectator vector normalization. With unit pairing N=−ε^{αβ} and fixed W,Wbar order, the commuting canonical mixed factors give −ε^{αβ} w_α barw_β = barw_β ε^{βα} w_α=u; both external leg normalizations give C_D^-1. The common disk sign and cubic relative phase cancel in the ratio: 4J_g1 u/C_D. It is the direct analogue of Sen's raw spectator normalization test using the conjugate charged probe and its own cube.

A true rigid gauge-volume conversion still requires demonstrating that the raw quantum BV generator in this full sourced chart maps to the canonical linear CP/Haar generator, with its induced density, including allowed field-dependent gauge coordinate and trivial transformations, source and collective maps. D468 gives a proper quantum BV countermodel to inferring a flat density from a rigid CP orbit; D480 and D482 compare other marked probes. Sen's bosonic ghost/vector correspondence and compensation cannot be imported without that map. In particular this calculation does not infer a surviving physical β, the ordinary hard P1 mass or c_half. It supplies the actual missing **raw** ghost-generator tensor in one specified compatible chart, with its finite α-dependent coefficient and exact projector controls.
