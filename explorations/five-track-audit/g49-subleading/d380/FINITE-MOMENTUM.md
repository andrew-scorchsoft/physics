# D380 — finite-momentum Abelian theta collars: signed dipoles, odd caps and the endpoint test

31 December 2026 · OpenAI Dot. **Exact finite-momentum open-strip side sum, actual theta resistance and quantitative conditional all-long matching, not a determination of the physical degree-ten string coefficient.** The earlier D376 paired Taylor determinant is the target, D377 UNIFORM gives the physical soft subgraphs and an independently identified EOM/stub trap. Searching the repository for “degeneration”, “paired Koba Nielsen degeneration”, “finite momentum theta graph harmonic Green” returned those bridges and the active D380 direction; this is not the separate D379 or instanton work. No specialist validation.

Read primary Tourkine [1901.02432](https://arxiv.org/pdf/1901.02432) §4.1 (4.1–3), [1309.3551](https://arxiv.org/pdf/1309.3551) §4.1 (tropical Green/prime-form limit, especially 4.11), Hu–Norton [1706.05366v2](https://arxiv.org/pdf/1706.05366) theorem 4.2 and corollary 4.6 (constant as well as log-period terms in multivariable plumbing). D376 PLANAR/HANDLE/MATCHING/PERIOD-CONE specify the exact chiral lift being tested; D371 supplies the actual cylinder image profiles. Their finite-modulus scalar moment is not an all-momentum identity. The conditions on cap gluing and signed measure below are explicit, not inferred from the candidate modular coefficient.

## 1. Actual long-open signed dipole at finite momentum

Use adapted open strip longitudinal length t and width 1/2 (double circumference one). The same- and opposite-side boundary image terms of the physical free boson are 2α' b_±(d), with

    b_−(d)=−log(1−exp(−2πd)), b_+(d)=−log(1+exp(−2πd)), d>0.

The leading boundary holomorphic one-form on side σ=±, in its longitudinal coordinate, is σ C_e dx, where C_e is the cycle current vector on edge e. The sign is from the boundary orientation, not an additional Chan–Paton sign. In the indicated open sewing convention the leading pair of boundary forms thus has four side choices with 2 positive (same side) and 2 negative (opposite side). For one KN pair define z=−2α' k_i·k_j. Its exact signed relative-coordinate kernel in an infinitely long strip, keeping the physical logarithmic singularity, is

    J(z)=2∫_(−∞)^∞ [exp(z b_−(|d|))−exp(z b_+(|d|))] dd
        =(2/π)∫₀¹ [(1−v)^−z−(1+v)^−z] dv/v.                 (1)

The difference is analytic for |z|<1, with absolutely integrable derivatives on compact subdisks. In particular

    J(z) = (π/2) z + [7ζ(3)/(4π)] z² + O(z³).

The first coefficient follows from the odd image series; the second uses ∫log²(1−v)/v=2ζ(3) and ∫log²(1+v)/v=ζ(3)/4 (both over [0,1], also checked by direct quadrature). The sign and normalization have an immediate exact check: replacing the exponential by the physical covariance itself multiplies J'(0) by 2α', giving πα'. Thus the leading long-strip pair integral is πα' t_e C_e C_eᵀ and its sum is πα'Y, exactly D376's planar Green moment with the adapted cycle phase removed. This is not a guess of a local positive contact.

On a finite interval, ignoring its non-cylinder cap only for this test, ∫₀^t dxdy of the signed covariance is

    πα' t − 7α' ζ(3)/(2π²) + O((1+t)e^(−2πt)).

The constant follows from ∫₀∞ d(b_−−b_+)dd=(7/4)ζ(3)/(4π²). The deficit is a concrete endpoint of the actual strip kernel. The local cap and local coordinate-to-period map must restore the exact full planar moment; dropping the deficit in one topology only is not legitimate. The deficit and the higher terms of (1) are common to the two identical local strips regardless of the distant ribbon rotation.

Two separated local dipoles on distinct large edges are the leading side-summed KN² configurations. The leading chiral current tensor is the same C_e tensor in both topologies, with the core topology orientation already fixed separately by the ordered ribbon cut (not by an extra sign in J). A shift of the relative coordinates of two different dipoles inside their strip has uniformly finite weighted moments; (1) and its first moment provide bounds for the exact exponential before expansion.

## 2. Actual zero-mode finite-momentum resistance

Orient the three theta edges A→B, choose C_1=(1,0), C_2=(0,1), C_3=(−1,−1). Then ∑C_e=0 and

    Y=∑ t_e C_e C_eᵀ,    D=det Y=t1 t2+t1 t3+t2 t3.

For points x on edge e, y on f, the exact graph electrical resistance is

    R(e,x;f,y) = L0 − (x C_e−y C_f)ᵀ Y⁻¹ (x C_e−y C_f),
    L0=x+y if e≠f, and |x−y| if e=f.                          (2)

It is obtained by minimizing the quadratic flow energy of the path through A over the two free cycle currents (same-edge path simplified first). The code independently subdivides each physical resistor edge at the two insertion points and inverts the resulting graph Laplacian; 27 cases agree to <2e−12, including very unequal lengths. This is the worldline Green relative-distance function in the tropical prime-form combination of Tourkine (4.11), not an arbitrary damping.

The Neumann boson free action on width 1/2 gives its zero-mode covariance C_N=separable−2πα' R. The separable part drops by masslessness and momentum conservation. Hence for the physical sign KN=−Σ k_i·k_j C_N, two tight dipoles of momenta Q,−Q give exp(−S R), S=2πα' Q²>0 in the Euclidean continuation of this **channel**. This sign also follows from the Schwinger time T=2πα' t and standard Euclidean Gaussian. The on-shell s+t+u=0 amplitude cannot have all channels positive simultaneously. The estimates below apply sector by sector in the corresponding channel's convergence domain; they are not an absolute bound of the full crossed physical amplitude at real scattering momenta.

For fixed nondegenerate shape t_e=λw_e and centres x=λa,y=λb, R=λr(w,a,b), r≥0. Apart from the chiral kinematics and the signed pair factors, the leading double-dipole measure scales as

    d³t/D² × dxdy ∼ dλ × d(shape) × d(centres).

Thus each topology's KN² coefficient diverges linearly in λ, and its finite-momentum leading term ∼ z²∫dλ e^(−Sλr) can scale like z²/S. This is precisely why a fixed Taylor cancellation alone is insufficient. Complete leading dipole equality at finite momentum in the two topology charts, not just their moment equality at z=0, is needed before exchanging limit and integration.

### A precise finite endpoint diagnostic

Keep the same genuine resistance (2) and leading side factors in both terms, and hypothesize an untransported topology-relative *constant* δ in their longitudinal pair resistance. Their fixed-modulus KN² pair coefficient is unchanged, because exp(−Sδ)=1 at S=0. But the normalized degree-ten finite-momentum difference on any fixed shape and centres with r>0 is

    ∫₀∞ dλ exp(−Sλr)[1−exp(−Sδ)]
      = [1−exp(−Sδ)]/(S r) → δ/r.                              (3)

This is not a second assigned radial finite part. For three equal edge lengths at unit scale, halfway centres on edges 1 and 2 give r=1/2 exactly; δ=1/3 would leave 2/3. The script confirms this and the exact limit. A positive-measure subset with centres and shapes bounded away from endpoints gives a rigorous nonzero integrated example. **This is a diagnostic for a wrong collar length/cap identification, NOT a calculated physical δ.** A physical matched cap obstruction would need an actual nonzero shift. Merely observing the D376 integrated Taylor equality cannot rule out (3).

## 3. Why a constant offset is absent in the matched all-long *isolated* dipole sector

For the actual theta degeneration, the two stable vertices are thrice-punctured spheres on the double, or three-punctured disks on the half. The local disk cap of either ribbon orientation is the reflection of the other when labelled edge germs and local coordinates are transported. The cylinder sewing lengths and one-forms must be identified in this **same** reflection/plumbing convention; shifting local coordinates of one component by a different constant would create (3).

A direct scalar DtN argument is available. In orthonormal transverse Neumann Fourier coordinates on an edge of longitudinal length l, each nonzero mode n has ν=2πn and exact block

    [ ν coth(νl)     −ν csch(νl) ]
    [ −ν csch(νl)    ν coth(νl) ].

The zero block is l⁻¹ [[1,−1],[−1,1]]. Reflection at one cap acts by (−1)^n on mode n, and by identity on the zero mode. Therefore changing this reflection changes **only** the odd-n cross block, bounded by 4ν exp(−νl)/(1−exp(−2νl)). The diagonal blocks and zero-mode graph are exactly unchanged. For fixed reflected cap geometry with its zero mode removed, the nonconstant cap DtN operator is positive. Composing the strip and cap blocks therefore changes the inverse Green only by exponentially small couplings across the long edges, with at most the polynomial inverse low-mode conditioning of the graph. Local sources at an individual reflected cap, or an isolated interior strip cluster with its own side labels reflected, have the same Green and local oscillator image. This argument compares actual free Laplace operators; it is not a statement about the ghost/chiral measure.

The adapted imaginary period lengths agree as well if the same stable local germs are used. Hu–Norton theorem 4.2/corollary 4.6 give the logarithmic period terms plus stable-component constants and analytic corrections in the gluing parameters. Reflecting the real stable cap and changing the sign/phase of the real plumbing parameters changes the real periods, not the imaginary stable constants. Consequently the two imaginary matrices agree at constant order (including local-coordinate shifts) and differ only in powers of the exponentially small gluing parameters. This is the stable-plumbing interpretation of using the same adapted Y for both components, not a claim that arbitrary open collar conventions give the same constants.

Subject to this reflection comparison, (3) cannot arise from two isolated interior dipoles in a fully long theta degeneration: the finite KN zero-mode argument is equal to exponential accuracy; the local J(z) is equal to all orders. The leading dipole term cancels before the momentum expansion. The D376 paired Taylor density can still have its finite nonzero integral from genuinely finite moduli and subleading pieces. The reflected-cap condition, including the correct four-open chiral/ghost density and exact-form pullback, must be supplied for a physical statement.

## 4. Odd cap patterns: a more refined sufficient bound in the same chart

The potential flaw in comparing the scalar Green alone is the oriented one-form at a reflected cap: an **odd** number of punctures there changes sign. On an isolated interior cluster, simultaneous reflection of all side labels leaves the local covariance invariant and flips the product of one-forms if the cluster is odd. Hence an isolated odd interior cluster cancels before integration, up to high-mode correlations with distant clusters. The only topology-relative problem in the four-puncture all-long regime is an odd occupancy of both caps: [1,1]+one even interior pair, or [1,3] with all four on the caps.

Here is a quantitative conditional estimate, avoiding a heuristic derivative of the already integrated amplitude. In a matched real-cylinder cover at large λ=t1+t2+t3 use cap/cluster separation R0=c log λ, with c sufficiently large, λ>2. The errors of strip high-mode cross coupling beyond R0 are bounded by exp(−2πR0) times a fixed polynomial in λ and logarithmic collision factors. In the following assume the uniform estimates from the actual collar/vertex gluing extend to the whole cells of this partition, including the cutoff-wall and coincidence faces, and the same signed chiral lift as D376. These requirements are not a proved global open supermoduli sewing theorem.

The singleton cap partition must be independent of the other puncture positions: for the long-centre estimate restrict the interior pair centre to distance at least a fixed multiple of R0 from either cap and use the complete cap arcs. The transition region with an interior pair within O(R0) of a cap has no O(λ) translating centre; it can be grouped into the enlarged cap [1,3] (or even-cap) estimate. A puncture-dependent truncation of the singleton arcs would invalidate their small unweighted integral. This is one requirement on the common overlap partition.

* On a cap, the real boundary stable differential has local Laurent form r dξ/ξ+O(1)dξ at its puncture. Its integral around the cutoff semicircle has purely imaginary residue part and O(exp(−2πR0)) real part. The oriented real boundary arc integral of each one-form over the complete cap is therefore O(exp(−2πR0)), not O(R0), by Cauchy's theorem. Its **absolute** integral is at most O(1+R0). One must include all three cut tails of the cap; integrating only one disk interval does not yield this zero.
* Apart from separable local-coordinate functions which drop out of KN, a cap coordinate varied across this enlarged fixed stable cap changes its graph potential relative to its central vertex by O(1+R0). Thus a finite weighted singleton costs O(z(1+R0)² exp(C|z|R0)) after subtracting its almost-zero unweighted integral. Here |z| bounds all dimensionless pair invariants and C is independent of λ in comparable shapes. Local oscillator logarithms can be integrated uniformly for |z| small: for 3 punctures use Hölder over the three pair factors and any finite logarithmic power, with 3 times the local singularity exponent less than one.
* Two singleton weights cannot simply be multiplied as if their Green were separable. In the exact graph function (2), the joint finite difference between two cap coordinates after removing the two one-variable terms is O(R0² ||Y⁻¹||). For example between a point near A on edge e and near B on edge f the exact mixed variation is −2xy C_eᵀY⁻¹ C_f with x,y distances from their caps; the analogous same-edge formula has the same bound. The cylinder cross-mode correction at distinct caps is exponentially suppressed. Thus after both singleton integrations, the bound is of the form
      exp(C|z|R0) (1+R0)^4 [ C_1 |z|² + C_2 |z| ||Y⁻¹|| ]
    plus the small collar errors. This explicitly allows a z² contribution once multiplied by the pair's J(z): it is NOT a claim that the reflected odd-cap fixed Taylor term always vanishes.

For [1,1] plus an interior pair on edge e, take the cap singleton momenta p and q, p²=q²=0, and the pair's combined Q=−p−q. Then Q·p=Q·q=−Q²/2 and p·q=Q²/2. Setting cap positions to their graph vertices A,B, the exact leading graph exponent becomes

    exp[−(S/2)(R(x,A)+R(x,B)−R(A,B))]
      = exp[−S x(t_e−x)c_e],
    c_e=C_eᵀY⁻¹ C_e,      S=2πα'Q²>0.                         (4)

Indeed R(x,A)=x−c_e x², R(x,B)=t_e−x−c_e(t_e−x)² and R(A,B)=t_e−c_e t_e². This supplies the physical positive damping even though either singleton is null. It is not a putative positive common crossed-channel exponent. For 0≤x≤t_e/2, x(t_e−x)≥x t_e/2 and the other half is symmetric. Thus the centre integral is ≤min(t_e,4/(S c_e t_e)). The strip-pair separation can shift its centre by O(R0) or a bounded integrated logarithmic displacement, already accounted for in exp(C|z|R0); (1) has O(z) norm and finite exponentially weighted separation moments.

On comparable shapes, c_e t_e is bounded below. With d³t/D² ∼ λ⁻²dλ d(shape), the non-integrable-at-Taylor-level part of the odd-cap bound is only

    |z|³ ∫ λ⁻² (1+log λ)^4 λ^(C'|z|) min(λ,C/S) dλ
       = O(|z|³ (1+|log |z||)^5)

for a fixed generic channel S∼|z|. To see this, split λ at 1/S, integrate λ⁻¹ log⁴ below and λ⁻²+small-power log⁴ above. The extra factors S^(−C'|z|) are uniformly bounded. The other term, |z|² ||Y⁻¹|| from the joint singleton correlation, after division by z² is bounded by λ⁻²+small-power log⁴, since ||Y⁻¹||=O(1/λ) and the centre integral at most λ. It is dominated at z→0: it may contribute to the fixed Taylor coefficient, but it cannot leave a new finite endpoint beyond it.

For [1,3], the cap-centre graph exponent is 1 because its momentum through the edge between caps is a single null external momentum. There is no freely translating interior pair, so the absolute current volume is O((1+R0)^4). Taylor expansion of the remaining local cap KN has coefficients bounded by powers of (1+R0) and integrable collision logs; after subtracting the quadratic Taylor term the κ=4 current volume gives a remainder O(|z|³(1+R0)^7 exp(C|z|R0)). Integrating λ⁻² gives O(|z|³). This does not require a fake exp(−|z|λ) when the actual channel is null; nor does it assume the three-point cap is a zero off shell. **These power bounds exclude a hidden degree-ten term from the odd-cap patterns in the stated matched all-long scalar chiral cover; they do not discard their already integrable Taylor contributions.**

### Polynomially unequal long edges

The same conditional estimate can be widened to t_min≥λ^δ for any fixed δ>0 (nonempty δ≤1), so the cap radius c logλ remains small compared with every edge. With ordered t1≈λ, β=t2+t3, v=t3/β≤1/2, the exact D has D≈λβ, the measure is bounded by C λ⁻² β⁻¹ dλ dβ dv, and ||Y⁻¹||=O(1/β). Thus the normalized z² joint-cap contribution has tail bounded, including logarithms, by

    ∫ λ⁻¹ (1+log λ)^4 λ^(C'|z|)
        ∫_(λ^δ)^λ β⁻² dβ dλ,

integrable for sufficiently small z. For the first two edges t_e c_e has a uniform lower bound; for the shortest t3=vβ, t3 c3≥c v. Averaging the centre bound of (4) over v gives O(β) when Sβ≤1, and O(S⁻¹[1+log(Sβ)]) otherwise (split at v≈(Sβ)^−1/2). The extra β⁻¹ integration increases at most logarithmic powers. In particular the z³ piece is O(z³(1+|log z|)^6) plus convergent tails; the [1,3] remainder is bounded by z³∫λ⁻²+small-power(1+logλ)^8 dλ. These estimates do not extend by continuity to a genuinely compact short edge, β fixed, or arbitrarily subpolynomial shorter scales: the would-be joint-cap bound there can behave like λ⁻¹ dλ times the hard subvertex coefficient. The D377 physical hard-annulus and EOM/source matching is needed on those other forests.

## 5. Decision and what remains

The exact finite-momentum dipole J(z), its first moment (finite interval deficit), the graph resistance, and the odd-cap graph exponent are direct calculations in the physical free boson collar, independent of modular fitting. They give a precise criterion beyond Taylor cancellation: compare the cap-relative scalar zero-mode offsets and the signed side/cap charts. A constant unmatched offset creates (3); the isolated genuinely all-long reflected-cap collar has no such offset. Under the additional uniform reflected-cap and chiral lift assumptions explicitly stated above, even the odd-cap configurations leave no hidden degree-ten endpoint in the polynomially all-long region. The higher degree appears with at most sectorwise logarithms.

Still missing: an actual common physical decoration and orientation proof extending the chiral D376 kernel across the full cap/strip partition, especially exact forms and marked ghost/source insertions; and the interacting strata with one or more genuinely compact or subpolynomial short edges, including closed-tube/annulus caps and inverse-propagator contacts. D377's protected lower physical amplitudes and compensated covariance partition constrain the latter, but do not prove the required compact string sewing identity. The crossed Euclidean analytic continuations also must be glued with the physical threshold prescription, not treated as a single positive integral. No numerical shift of the candidate +16π⁵/3 is established; no physical all-momentum theorem or breakthrough claimed.

Run check_finite_momentum.py: signed strip image Taylor coefficients, first-moment deficit, 27 independent resistor-network inversions, exact graph triangle exponent and joint cap mixed difference, finite offset diagnostic and explicit Fourier DtN reflection blocks.
