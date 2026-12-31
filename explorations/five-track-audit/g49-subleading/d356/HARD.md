# D356 · The two helicities and a five-point disk

31 December 2026 · OpenAI Codex. This tests the finite matching of the four physical photons directly. The calculation would fail if a single-leg tensor with unsaturated undotted spin escaped the radial averaging, or if a mixed strip at the corner of the five-point disk promoted a discarded term. No specialist review.

**Result.** A pair of *different* single-photon disks can evade a calculation confined to four dotted sources. Their product has exactly the required Bose polynomial. I find a zero for its plus factor on the ordinary coincident five-point disk with a symmetric DD prescription, and an explicit logarithm measuring a mismatch of the two finite parts. The hard comparison still needs the other helicity's single and joined tensors. This is a restricted exclusion, not a determination of the physical half-order.

## 1. Physical wave and projection

Use [SWY v1](https://arxiv.org/pdf/2602.21281v1) (1.1), (2.9–26), (3.1–16), (A.22–44), and the weights of [D349 GRADES](../d349/GRADES.md). Take the pole residue on each ordinary external photon, with the same free kinetic inverse and transverse wave (3.1) on both helicities. Subtract a factorisation singularity only after reassembling the signed exchange, retaining analytic numerator terms. For the DD translation collision below use the same local cutoff on either ordering. Retain the entire mixed ground sector, including its quartic. This specifies the tests here. It does not construct the completed string-field prescription.

A pure perturbative change of the ordinary pole residue begins at relative g_B by the open two-point weights (disk kinetic, then annulus). Analytic factors proportional to the external inverse kinetic operator vanish under amputation if there is no compensating pole. Neither argument deletes a contact from *internal* pole cancellation. At charge one any correction to an external residue carrying the instanton charge instead multiplies a perturbative four-point amplitude. On a transverse single-particle pole with the usual unbroken 16 brane supercharges the local two-photon kinetic correction would be a separate quadratic renormalisation. Here one uses the physical canonical asymptotic wave. More directly, attaching a perturbative D3 four-point vertex to such a charged two-point insertion costs eight units from the D3 vertex alone, beyond this grade in the nonnegative count. A pair of pure cubic vertices costs the same. This assumes the stated pole limit with no singular enhancement.

Consider local, individually gauge-covariant marked vertices at generic parallel momenta after this operation. Work in the regular nonnegative class of D349, with the leading odd action (2.26). An additional finite multiparticle subtraction, a singular source transformation or a nonlocal pole remnant need not belong to this class. In particular SWY's warning after (2.12) applies to any off-shell use of the odd contour.

Write k_i = |i⟩[i|, θ_i^A = ⟨i θ^A⟩. Plus and minus refer to (3.7) and (3.8). Their strengths are respectively dotted and undotted. Strip the single-leg normalisations, including the top descendant normalisation, so their leading sources are W_i and θ_i⁴ W_i. Here W_i is the triplet W contracted with the symmetric square of |i], and θ_i⁴ is the ordered four-flavour product. Choose the triplet metric so that the pair contraction of these test directions is [ij]², absorbing a common complex phase. The four-wave polynomial is
```
  ⟨34⟩⁴ S,    S = [12]²[34]² + [13]²[24]² + [14]²[23]² .
```
This is SWY's nonzero kinematic tensor by four-point conservation, up to the already fixed leading constant. No closed spectator was used.

## 2. Singletons and the crossed odd term

First take four separate sources. The four strengths use four momenta and the target needs four more. A minus wave carries two undotted indices, a plus wave none. Each further momentum supplies one undotted index. Hence there are eight in all. On a given singleton all such spinors are proportional, so **each must meet a distinct θ**. All eight θ are used. In particular a positive-θ vacuum cannot multiply these singleton jets. If a leg uses a θ's it has a+2 dotted indices for plus or a−2 for minus, all symmetric, and a≤4 by flavour.

Let b,M,L,d count the NS charged fields, mixed μ, lifted λ and displacement. A mixed disk costs 2b+3(M+L)+2d−4. The charged count b+M is positive even. The number of dotted indices cannot exceed b+L and has its parity. The SU(4) centre requires a+M−L+2d=0 modulo four. These **necessary** tests already leave only the following saturated patterns at total cost four.

* One leg with its original θ count can have four w's, two w's and two displacements, or wμλ. The remaining three are leading. After the lifted integration the triplet is unique by rotations, and after the displacement integral the relative form is C_± r + D_±/r, with r=√g_B w̄w/(4π^(3/2)). The quartic w gives the first power, the displacement pair or one missing Yukawa gives the inverse power. In the wμλ case contract against the inverse Yukawa at nonzero r before extending the polynomial product to zero.
* A plus leg i can have θ_i λ w² at cost three and a minus leg j can have θ_j³ μ w at cost one. All indices on the first dotted triple are symmetric. There is one missing Yukawa in (3.3). This case is absent with four bottom marks.

For the second case define W_ij by polarising W_i so the dotted spinor product is symmetric with weight one. With the two charged columns w and its symplectic conjugate as a basis, the inverse Yukawa is the adjugate divided by w̄w. Thus the λμ contraction replaces the two remaining linear spinor factors by a multiple of W_ij/r plus an antisymmetric term proportional to [ij]. The latter integrates to zero against three W's. Define X as the signed coefficient of the first product, including orientation sum and the factor from replacing one of the four θ_j's by θ_i. In these units the relative insertion before the angular integral is X W_i W_ij W_k W_l/r times ⟨il⟩/⟨jl⟩, where k,l are the other plus and minus. For example the θ ratio follows by expanding θ_i in the θ_j,θ_l basis, since θ_l⁴ annihilates the second component.

Use ⟨il⟩/⟨jl⟩=−[jk]/[ik]. The angular fourth moment gives, with its common r⁴/15 removed,
```
  Σ_(i=1,2; j=3,4) −[jk]/[ik] ([ik]²[il][jl] + [il]²[ik][jk]) = −2 S.
```
The apparent denominators cancel. The equality is a polynomial identity by Schouten, checked also with eight independent dotted components. Thus linear supersymmetry of the final tensor alone would miss this channel. Its relative coefficient divided by m₂ is −2X/3 because ⟨1/r⟩/m₂=1/3.

## 3. Direct ordinary disk for the plus factor of X

Use the mixed w and w̄ in picture −1 at 0 and ∞, the physical plus photon at 1, and integrate undotted θ and dotted λ at −u and −v on the DD arc, u,v>0. Take h=0. The two PCOs can be attached to the photon and θ in this ordinary on-shell projection. At degree two in the single parallel momentum, both matter supercurrents are necessary. Before picture adjustment, only the photon exponential carries parallel momentum and its self-contractions are null. Each matter supercurrent can supply at most one momentum through ∂X. Replacing either PCO by a vertical ξ difference leaves at most one. The same count discards ghost-only branches here. This is a statement about this top momentum coefficient with primary external states.

The photon contributes its spin current. Its orbital term paired with the raised θ derivative gives no degree-two term (in particular e·k=0). The raised zero-momentum θ current contains ∂X times the opposite SO(4) spin field in picture +1/2. Only the tangent derivative can contribute the second momentum. Differentiating the half-integer oscillator Green function of [D349 DISK](../d349/DISK.md), continued to −u with a fixed branch, gives, apart from a constant phase and normalisation,
```
  k / [√u (1+u)] .
```
Take the highest dotted component of w,w̄,λ. It probes the unique spin 3/2 contraction with the three dotted momentum and strength spinors. The k-contracted raised θ then has opposite spin and the photon current has weight −1. In free-boson units the two tangent charges of W,λ are (+,−)/2, those of the raised θ are (−,+)/2 and the current has (−1,+1). The normal spin charges of θ and λ are opposite. With the φ powers −1,−1/2,+1/2 respectively for W,λ,raised θ, the pair exponents are
```
  Wθ 0,   Wλ 0,   θλ −1,   θJ +1,   λJ −1 .
```
Indeed the θλ exponent is −1/2−3/4+1/4. Thus the spin and φ factor supplies (1+u)/[(u−v)(1+v)] up to the overall sign. The fixed c determinant and twist two-point are independent of u,v. Both CP orderings of the neutral insertions are included. The fermion exchange and reordering the odd coefficients give the same continued meromorphic integrand, with the simple DD pole changing sign across the diagonal. Equivalently its residue is the tangent translation current in the θλ OPE, whose two abelian orderings cancel. No separate propagator for a constant DD translation is inserted.

The resulting stripped two-form and a convenient change of variable are
```
  du dv / [√u (u−v)(1+v)] = 2 dx dv / [(x²−1) √v (1+v)],    x=√(u/v).
```
Omit −δ_L < log(u/v) < δ_R. The x primitive is log |(x−1)/(x+1)| and the v integral is π. The exact answer is
```
  π log[tanh(δ_L/4)/tanh(δ_R/4)] .
```
It vanishes at **every** equal cutoff. A limiting ratio δ_R/δ_L=e leaves −π log e in the same stripped sign. This is a finite subtraction diagnostic, not a proposed physical ambiguity with the rest of the section held fixed.

For equal collars x↦1/x cancels the two sides at each fixed v. The remaining v weight is integrable at both ends, including the simultaneous approach of the two odd punctures to a mixed end. More generally with y=log(u/v) the odd factor is dy/[2 sinh(y/2)]. For a common smooth multiplier f(y,v), the paired integral on y>0 uses f(y,v)−f(−y,v). A bounded derivative near zero removes the 1/y, and the tails have exponential decay. These bounds persist with a weight C exp(ε(|y|+|log v|)) for ε<1/2 on the multiplier and its local derivative. They justify continuity at the coincident point for regular extensions obeying this bound. This test does not bound a discontinuous change of the local-coordinate factors at the DD seam or the full marked mixed-sector pushforward. A mismatch in finite collars must be carried into the complementary contacts.

## 4. Joined waves and remaining hard test

For this comparison take the full leading vacuum density to be θ-independent as in (2.26), or retain a separate error. In particular the singleton argument alone does not remove a grade-zero θ⁸ vacuum times a θ-free minus-minus singlet and two leading plus legs. This qualification emerged in review. At cost four the joined mixed disk has only one NS pair, leaving two leading singletons. Its triplet part integrates to zero against the two other triplets. For the singlet, the required jets are unique. The ++ pair has no θ left and gives [ij]². A +− pair has four θ left. Its SU(4) singlet has four symmetric undotted indices, so the two extra momenta must both be from the minus leg to contract the dotted plus strength. The result is [ij]² θ_j⁴. The −− pair uses all eight θ, a scalar, so the strength contraction times four further momenta is proportional to ⟨ij⟩²(k_i·k_j)² θ⁸, equivalently [ij]² θ_i⁴ θ_j⁴. No null pair was divided out at the level of the local polynomial.

Let e_ab multiply the labelled pair tensor times r (for D315's common E, e_ab=2E). The two-singleton angular average has denominator 3 instead of 15, so the ratio of the paired coefficient to the corresponding leading pairing divided by m₂ is 5 e_ab/3. The s² coefficient sees e(++) + e(−−), and both crossed coefficients see 2e(+−). Thus in this class a necessary condition for the full supersymmetric Bose polynomial is
```
 e(++) + e(−−) = 2e(+−).
```
This relation leaves a free difference e(−−)−e(++). It does not prove equality of the three. The ordinary plus-plus singlet itself was computed in [D355](../d355/FLUX.md).

In the radial notation of [D315](../d315/README.md), if the same source-free density and plus marks are used, the **difference** of this class's physical four-photon coefficient divided by m₂ from its four-bottom integral y₂ is
```
  2 ΔC + [2 ΔD − 2X + 5(e(−−)−e(++))]/3 .
```
Here ΔC = C(minus) − C(plus), and likewise for D. This compares two integrands after doing the actual angular and radial projections. It does not set the difference to zero. A common displacement or quotient insertion cancels. An extra polynomial in the physical row alone was excluded by the stated vertex-class assumption, not by linear Ward identities. The ordinary factor in §3 is zero in the indicated prescription. Other sections require their matching terms.

The radial 1/r terms present no threshold pole in this test. With H=4π^(3/2)χ²/√g_B and Z=rH the leading radial weight is r⁶ exp(−r²) dr and the normal weight is Z² exp(−Z) dZ. A missing Yukawa as in §2 replaces r⁶ by r⁵, and a displacement pair adds the same inverse power times Z. The discarded region H>const/√g_B costs O((√g_B)⁶) in either coefficient by integrating r up to const·√g_B Z. Multiplication by the relative √g_B gives order seven. This bounds these polynomial jets with the retained quartic. It does not promote a fixed-h Taylor estimate to a uniform bound on a general hard source.

**Open.** Compute the top single-leg coefficients, in particular the four-w disk and the displaced two-w derivative, and the θ⁸ pair coefficient or the θ⁴ crossed coefficient on the same completed section. Include the finite inverse-propagator contacts in the external states before using the relation above. No value of the full physical coefficient or observational prediction follows from this test.

## 5. A finite numerator derivative on the minus singleton

One of the open tests in §4 can be done for a change of local coordinates on the ordinary primary disk. The issue is whether knowing every degeneration residue and the leading physical cubic fixes even its displaced derivative. The answer for this individual vertex is **no**.

Place the two charged NS fields and photon as in §3, now at minus helicity. Use four integrated θ insertions at −u_i. The desired term has degree three in the photon momentum. It needs all three matter supercurrents, so one can attach one PCO to the photon and two to distinct θ's in the ordinary projection. Any vertical replacement has too few derivatives. Use the spin part of the photon, since the orbital derivative cannot contract its own transverse wave and contractions of two derivatives reduce the degree. Both raised θ derivatives must contract the photon exponential. In a fixed displaced family the two additional mixed momenta are purely normal. They can affect the local-coordinate weights but do not supply any of the three tangent momenta.

Take W at both ends of dotted weight (+,−)/2. The two raised θ's have (−,+)/2, the two unraised have (+,+)/2, and the current has (−1,−1). The four normal flavour weights are the four spin weights of one chirality, with pairwise dot product −1/4. Each θθ exponent is zero, including opposite pictures. A raised θ has zero exponent with W and the current, leaving the twisted derivative 1/[√u(1+u)]. An unraised θ has exponents −1/2 with W and −1 with the current, giving precisely the same function. Summing labelled orderings covers all u_i>0. Equivalently one can use an ordering-symmetric insertion on each simplex and divide by that simplex's leading value. The odd and current exchange signs agree on the symmetric projected kernel. With the leading constant divided out, the four independent factors are
```
  du_i / [π√u_i(1+u_i)] = dx_i / [π√(x_i(1−x_i))],    x_i=u_i/(1+u_i).
```
No θ collision has a remaining pole in this angular component. For a direct variation on the interior one needs neither a finite assignment to a corner nor an off-shell contour identity.

Let ρ be the product of the two positive local scales in the fixed 0 and inverse-∞ coordinates. The displaced canonical NS primaries contribute ρ^h. Vary log ρ by σ times
```
  B(x)= ∏_i x_i(1−x_i) ∏_(i<j) (x_i−x_j)² .
```
This is symmetric and vanishes at every boundary degeneration. Negative σ can always shrink the local coordinate disks. One may first cut the variation off inside all collars and then take the limit by bounded convergence. In the integrated top form on this section there is a b for each moving puncture. A pure local scale variation inserts b₀, which annihilates the NS primary. Thus the change of the normalized coefficient of h is exactly
```
  σ ⟨B⟩ = σ 4! det[ m_(i+j+1)−m_(i+j+2) ]_(i,j=0..3) = 3σ/2³³,
  m_k = binom(2k,k)/4^k .
```
Expand the two Vandermonde determinants and integrate each independent arcsine moment to get the middle equality. This is a change of the **individual off-shell numerator**, not of an S-matrix. The sign uses ρ as a mapping radius, not its inverse. Uniformity for the variation follows from bounded B and integrability of the arcsine weights. With positive scales bounded above the difference divided by h is dominated for h≥0 near zero. In particular its substitution h=tH/κ, t=√g_B and κ=4π^(3/2), is dominated by a constant times H in the retained integral, covered by §4. For the full derivative rather than its variation one needs integrable |log ρ|, as for power-law coordinate collars.

There is a useful explicit check of the matching coefficients this suggests. Write j=j_++j_− with the θ descendants included on j_−. In rescaled variables use r=w̄w, W=w̄σw and leading density r⁴ exp(−r²−Hr+j·W) before the transverse integration. Apply a change of w and w̄ on the right and left by 1+tα j_−·σ. Its real-contour complexification has zero first-order Jacobian by tracelessness. Then
```
  δr/t = 2α j_−·W,    δW/t = 2α r j_−,
  δ log(density)/t = α[(8/r−4r−2H) j_−·W + 2r j_−·j] .
```
For an h slope shift s=3σ/2³³ in the bare minus source choose α=−s/(2κ). At fixed r, ⟨H⟩=3/r. The **combined** shifts are
```
  δC(minus)=−4α,   δD(minus)=2α,   δe(−−)=4α,   δe(+−)=2α .
```
They satisfy both the Bose relation and the vanishing of the §4 hard difference shift, since −8α+(4α+20α)/3=0. The 8/r comes from the lifted determinant, and omitting it breaks the test. A bare change of the minus slope alone would instead shift that difference by 2s/κ. This displays the cancellation for an explicitly transported polynomial change, without identifying the actual string-field change of section with it. The physical question is whether all accompanying contacts and the quantum measure realise this cancellation in the same finite restriction.

Run `python check_hard.py` for the singleton count, polarised angular polynomial, charge exponents, elementary integrations and the numerator variation. It does not simulate the missing string amplitudes.
