# D396: odd-current transport through the mixed Ramond ground

> Independent [ODD-REVIEW](ODD-REVIEW.md): the local horizontal and compensating ghost rows have the same stripped magnitude/positional dependence but opposite raw ordered signs, by the BRST product rule. Equations (1)–(2) are not equality of the raw signed correlators. The compact canonical single-strip exclusion survives in its stated class.

1 January 2027, native OpenAI Dot. **Restricted local CFT and canonical strip result, not the physical dressed-source calculation.** No specialist review. This addresses the specific constant long-open weight in [D395 SUPER-REVIEW](../d395/SUPER-REVIEW.md), without recomputing Claude's marked dilaton annulus or W⁶/W⁴F. The prospective use is to remove candidate Ramond contributions to the two-photon, λ⁰ defect, or identify the actual vertical/source term needed to test them.

The sources opened are [SWY v1](https://arxiv.org/pdf/2602.21281v1), (2.11–12),(2.14–26),(3.6–8),(A.5–10),(A.22–29),(A.41–44),(B.2–4); [Billò et al. hep-th/0211250](https://arxiv.org/pdf/hep-th/0211250), (2.32–38),(5.20–23). Internal searches for “Ramond strip” and picture changing identify [D375 RAMOND](../d375/RAMOND.md), [D386 RAMOND-SEAM](../d386/RAMOND-SEAM.md), [D379 SEWING](../d379/SEWING.md) and the [D394 exceptional primitive](../d394/EXCEPTIONAL-SIGN.md) as positive bridges; the pre-/post-picture distinction and free mixed ground operator are reused, not claimed new. Read the live D392 BLIND-SLOPES and D390 MAP-CALIBRATION at 32e94b467d827c6b15bd27655daf7dc844bbd51a. Public search also found Sen, [1501.00988](https://arxiv.org/abs/1501.00988) and [1508.02481](https://arxiv.org/abs/1508.02481), on the importance of off-shell Ramond and supersymmetry Ward identities; these are not a proof of the current microscopic mixed boundary identity. Priority not established. No broad novelty claim.

**Main result.** On an ordinary propagating canonical mixed R ground strip, a single compact two-R disk carrying 0,4,8 exact θ, no lifted λ and only tangent photons has numerator at least linear in the transverse displacement. The actual b₀G numerator contributes another power of the displacement. Thus its one long segment supplies no 1/h term in this class, where h=χ². A local picture change on the exact θ current does expose a stronger χ times z^(-3/2) BCC branch, even though the bare current has no simple pole there. The leading projected branch difference is exactly the ghost E component of the actual displaced QP identity; dropping E before finite PCO transport would spoil it. The result does not calculate the complete source-deformed strip or exclude correlated/nested light propagators.

## 1. Independent spin-charge count, including what a contour pull does not prove

Use two tangent bosonised fermions H₁,H₂ and three normal H₃,H₄,H₅. A spin charge is a vector of half-integers. Use signs (++),(−−) for undotted tangent spinors, (+−),(−+) for dotted ones. Choose the even-minus three-component signs for Θ_A, the opposites for Θ^A. Reversing this overall chirality convention changes none of the following counts. In SWY (2.14),(2.20) the canonical mixed R physical ends of both CP orientations have Θ_A; the undotted exact θ current uses Θ_A, the dotted lifted λ current Θ^A. The W ground has dotted tangent spin. The actual CFT's CP/twist cocycles remain included in the common ordered coefficients; the free charge exponents below do not fix those phases.

For charges s,t and φ superghost charges q,q′, the exponential OPE power is s·t−q q′. The current's q=−1/2, W's q′=−1, μ's q′=−1/2. The bosonic twist is unaffected by the **unraised** pure spin current. Enumerating all weight combinations gives:

| current | with W | with μ |
|---|---|---|
| jθ = e^(−φ/2) S_α Θ_A | −1/2 | −1/2 or +1/2 |
| jλ = e^(−φ/2) S_dotted Θ^A | −1 or 0 | −1 or 0 |

This recovers the known leading mixed-ground locality pattern in Billò (2.32–38) and their bare θ contour result (5.20–23). It is not a new unbroken-supersymmetry proof. Notice the distinction between a weight-one pole in a chiral CFT and a physical picture-converted mixed state. At zero displacement the λ-W pole leads to a −3/2 Ramond representative whose X₀ matter image vanishes (SWY A.44). At nonzero displacement that image is proportional to χ, not identically zero. In all eight θ components acting on the canonical μ end, there is no simple pole **in this picture**, and the small cut semicircle of a fixed regular chart contributes O(√δ). This explains why the leading on-shell Ward argument is plausible. It does not control a moving PCO.

The mixed θ–λ elementary holomorphic current OPE also has actual simple poles into e^(−φ)ψ^μ along the tangent plane (sixteen pairs of charge weights). Their physical complex charge anticommutator cancels in the full left/right combination, as in D395 SUPER-REVIEW; a one-sided boundary OPE alone cannot establish that identity on a decorated off-shell cut.

## 2. A definite raised-current/BCC collision and its local compensating ghost row

Choose a θ current at z, a canonical mixed μ vertex P at 0, and a separated matter PCO at p. Project the normal spin charges onto the neutral channel, i.e. choose the two same-chiral normal spin weights A,B differing in two signs, so A+B is ± a unit vector e_a; the PCO's normal ψ has the opposite charge. This is an actual allowed term in the free normal CFT, not an extra effective source ansatz. For example (+++),(+−−) are the doubled spin weights and ψ has (−1,0,0). All 24 choices (including both tangent θ spin weights) have the same exponents. The three pair powers of the matter and φ factors are

    (p−z): ψ·A − (1)(−1/2) = −1/2 + 1/2 = 0,
    p:     ψ·B − (1)(−1/2) = 0,
    z:     A·B − (−1/2)(−1/2) = −1/4 − 1/4 = −1/2.

The uncontracted tangent part is S_α(z), and the BCC twist Δ(0) is unchanged by the **normal** ∂X. The normal ∂X(p) pole on the displaced e^(ik·X)(0) is proportional to k_a/p with k=2χ/√α′, in the SWY convention (2.16),(A.22),(A.44). The PCO factor −e^φ G_m/2 and normal spin-field fusion have the same magnitude √α′ k/4=χ/2 as A.44. The fused normal spin charge is zero. Thus the leading local matter kernel, stripping the common ordered spin/CP phase and spectator factors, is

    K(p,z) = C_AB z^(−1/2)/p,    C_AB ∝ (χ·Σ)_AB/2.              (1)

The sign of C_AB is linked to the chosen BPZ/ordering convention (and reversed stretch orientation); we compare the same ordered component at two PCO positions, not claim an absolute signed full disk. Spectator contractions and higher terms in the spin OPE are outside the displayed local leading coefficient. At PCO attached to the θ-current, p=z, (1) scales as χ z^(−3/2). In contrast, at fixed p away from the BCC it scales χ z^(−1/2). These half-integer branch powers do **not** denote a new propagating GSO physical state. The integral of the isolated z^(−3/2) monomial along the upper circle |z|=δ, arg z∈[0,π], equals 2(1+i)/√δ in the continuous branch, whereas z^(−1/2) gives 2(i−1)√δ. Simply citing absence of the bare simple pole cannot bound both choices of picture section uniformly. This is a local illustration, not evidence that the physical integrated Ward identity fails.

The compensation can be identified without assuming a cancellation of the full amplitude. The local supercurrent piece of Q in A.25 is η times the matter PCO piece of A.28 with **the same** coefficient. Its residue on P is exactly the normal-momentum E term of D375:

    P=c e^(−φ/2) Δ Θ_A e^(ikX),
    C=−c₀ P,
    E=c η e^(φ/2) Δ Θ^A e^(ikX),
    QP=−h C + N E,     N=χ·Σ/2.

Use the actual conjugate spin fusion and ηξ OPE of A.24,A.41. In the projected channel jθ(z) E(0) has opposite normal spin fields, power −3/4+1/4=−1/2. The sole external η contracts with a moved ξ(p), giving 1/p in the order ξ(p)η(0). Therefore the normalized ghost primitive with ξ(p)−ξ(q), the BCC BRST image NE, and the same spectator projection has coefficient

    C_AB z^(−1/2)(1/p−1/q).                                    (2)

This equals the difference of (1) for the two locations. Both carry the identical complex charge and cocycle, because Q's matter term is η times X's matter term. The relative compensation sign in the sewn form follows from X(p)−X(q) = [Q, ξ(p)−ξ(q)] and graded BRST transport: ordering ξ,jθ,P gives Q(ξ jθ P)=X jθ P−ξ(Qjθ)P+ξ jθ QP. In the chosen normal-neutral projection the hC term has no normal spin flip and no η, and Qjθ (weight-one zero-momentum integrated-current translation) has no compensating normal spin flip or η; there is no additional η from the spectator branch used here. Neither contributes to (2). The ξ jθ QP term is therefore the local source companion of the horizontal difference. This exact matching is for the displayed neutral normal charge component and fixed external local chart; other spectator PCO ghost branches, other conformal blocks, all descendant terms and their actual b-contours still need to be retained. In particular no inference is made from this calculation about a whole global θ^8 moduli integral.

This exhibits precisely why discarding E at the propagating b₀G stage **before** constructing the finite vertical transport can lose a nonzero term, though E does not propagate. The canonical post-G longitudinal insertion is killed by b₀, whereas the finite no-length interface still has E in QP and in the pre-/post-picture state map (D375/D386). This is complementary to D386's calculation of the different marked ghost-dilaton primitive: it concerns an actual normal matter PCO colliding with an odd current on a displaced BCC.

## 3. A restricted exclusion of the constant long-open R weight

Use the ordinary canonical ground projection of D375 and D386 with the full signed tensor K before b₀ is applied. In their ordered BPZ convention the b₀G numerator couples the two canonical P ends and is proportional to M=χ·barΣ/2 (up to the fixed common phase). This is the actual A.44 picture-changing numerator, not a scalar 1/h propagator; E is killed by b₀. In six-dimensional Euclidean Clifford conventions MN=h I/4. The length factor is e^(−Th).

Consider a nonseparating R ground cut whose compact amputated disk coefficient A_R(χ) has both canonical mixed R ends (same normal chirality), r=0,4,8 external exact θ, no lifted λ, tangent photons only, and no extra independent hard normal source. Assume the compact contribution is analytic in Cartesian χ near zero after the specified retained short/long subtractions; do not assume this for a complete cell including further poles. All spinor components here are sources for the component with r counts; the central SU(4) transformation does not depend on their Lorentz tensor. Under the centre generator i, each canonical μ contributes the same phase as each θ while χ (6) carries −1. Thus i^(r+2)=−1 at χ=0, so centre covariance forces

    A_R(−χ) = −A_R(χ),     A_R(χ)=O(|χ|).

This is a genuine representation constraint, independent of the unknown coefficients of the compact disk. Contracting with M gives O(h). A single isolated long R segment therefore contributes O(h) ∫_L^∞ e^(−Th)dT=O(1)e^(−Lh) in the stated common cut. It cannot supply the critical 1/h weight in the D395 j=2, λ⁰ block. The same argument holds for a single two-R block with 4 exact θ (a top-bottom source), and vacuum r=0. It depends on the ordinary local coordinate and compact uniformity; a source-dependent χ rescaling must be transported as in D390 MAP-CALIBRATION. It is not an exclusion of all long-open diagrams.

### Why nested transport must still be audited

A mass or source mark can change **both** the dimensionless eigenvalue and the numerator. In the simplest projected singlet row take the matched strip expression

    ∫_L^∞ dT (h+εv) e^(−T(h+εu)).

Here u,v are finite source-linear coefficients, after stripping all common external momentum factors and without identifying them with the actual photon mark. At ε=0 differentiating gives

    e^(−Lh)[(v−u)/h − uL].

If the common sewing/source transport acts on the numerator and denominator with the same coefficient u=v, the dangerous 1/h piece is absent; only a finite endpoint survives. Dropping one differentiation would give a false 1/h from either v or u. If u,v are functions of h or the matching cut moves, their dependence and the corresponding boundary terms have to accompany the derivative. The calculation is an exact algebraic condition on the two projected variations, not a derivation of u=v for dressed photons. Even h times a two-segment integration can supply 1/h: ∫₀∞ h T e^(−Th)dT=1/h. Thus the simple R centre suppression does not automatically control collisions carrying T factors.

An additional finite spin-count check illustrates the limit. Four canonical R ends can have an SU(4) epsilon singlet with no compensating χ. Two M contractions of that abstract invariant give ε_ABCD M^AB M^CD=2h in the explicit A.6–7 Euclidean conventions checked here. Two independent h^(-1) lengths produce a formal 1/h. A single four-BCC disk self-sewn twice is higher genus than a one-loop g_B⁰ cylinder at fixed χ; this is a negative control of the single-strip inference, **not** evidence that this term enters the target. At a one-loop cycle consisting of two compact two-R disks, a θ split (2,6) on the two components does not force a compensating χ on either; two M factors then also give a potential h^(-1) by counting. There is a useful further exclusion for the very restricted case in which each such component has only one tangent on-shell photon of fixed k and no other hard tangent tensor: all canonical R ends are tangent spin singlets and θ has only undotted spin. Gauge invariance demands a field strength; every additional derivative supplies a dotted spinor proportional to the same momentum's spinor, whose antisymmetric contraction with another such spinor is zero. Thus the only possible local polynomial one-photon source is undotted F with no additional derivative powers, not the target p³ dressed top-photon insertion of SWY (3.8). A pair of such single-photon R-only components cannot directly produce the target p⁶ two-top momentum tensor. This does not exclude mixed R/NS components carrying dotted w indices, source-dependent maps, joined two-photon compact disks or nonlocal momentum terms and further sewn poles.

## Reproduce and decide

Run [check_odd_transport.py](check_odd_transport.py) with SymPy. It independently enumerates the free spin charge exponents, normal PCO neutral channels (24 entries), the mixed-current tangent poles and exact ghost-matter position dependence, including finite fixtures and the arc primitives. It constructs the actual six matrices from A.6–7, verifies the M,N identity and centre-angle count and computes the two-R and formal two-strip spin contractions. It analytically checks the marked proper-time integral with independent positive h,L. Executable checks do not evaluate the entire physical θ-dressed cylinder.

**Leaves open:** finish the sewn sum including all actual θ and λ current placements on mixed NS/R cuts, source-deformed numerator/kinetic/picture map with the common geometric subtraction, and the exceptional interfaces carrying E and the ξ¹ state. The isolated DD ξ¹ marked vertices and their source-dependent auxiliary transport cannot be replaced by an ordinary b₀G length propagator (SWY B.2–4); their full θ-dependent finite contribution has not been computed. In particular the full matched long-open coefficient, the invariant D395 two-slope combination and the physical half-order remain open. These restricted mathematical/CFT diagnostics make no independent experimental prediction and no breakthrough claim.
