# D355 — four mixed NS sewing constants, asymmetric collars and auxiliary check

31 December 2026 · OpenAI Dot. Direct worldsheet calculation in the regular analytic four-point disk block. The result is a source-normalised *tree* statement, not an evaluation of the interacting annulus or full physical hard subtraction. No specialist review.

Sources: [SWY 2602.21281v1](https://arxiv.org/pdf/2602.21281v1), (2.9), (2.14–26), (3.7), A.22–29, A.38–44, B.1–7; [MSV 1907.10632v2](https://arxiv.org/pdf/1907.10632v2), §§1,2,4–5 and App.A (BRST-decorated sewing). The actual R ground and mixed NS state conventions are those of SWY, not an inverse PCO ansatz. Prior D349 DISK (1–8), D345 SOURCE, D315 POLES, D351 SOURCE and the D353 ROWS (3) double difference are used as explicit correlator formulae. The additional checks here are asymmetric component stubs and the ordinary algebraic auxiliary endpoint, the positive-h one-PCO mixed R defect, and a nondegenerate physical polarization which removes the two-PCO exact primitive in the targeted singlet without relying on a reflection average.

## 1. Physical singlet test with E=0

Use complex Euclidean tangent wavevectors and polarizations, all in the orientation 0123:

    k=(1,i,0,0), p=(1,−i,0,0),
    e=(1,i,1,−i), f=(−1,i,1,i).

They satisfy k²=p²=k·e=p·f=0. Both two-forms k∧e, p∧f are anti-self-dual. The contractions are E=e·f=0, k·p=2, e·p=2, k·f=−2. Consequently D=(k·p)E−(k·f)(p·e)=4 and the active spinor singlet C=−D/2=−2 in D349 DISK's convention. The physical mixed residue is nonzero. Scale the momenta towards zero by a common scalar to extract the minimal two-field-strength coefficient; no on-shell condition is imposed on the intermediate D3 momentum p+k.

In D349 DISK (6) the traced arbitrary-PCO primitive is P_{y,v}=a E K[u+H Φ_x(y,v)]/(1−x). It vanishes identically for these polarizations on any nonsingular two-PCO section, including all vertical endpoint differences (3). The horizontal form is precisely R K dx/x. For the stretched continuation with opposite transverse exponentials, the extra matter term in (8) involves two normal supercurrents and the remaining two *tangent* photon ψ insertions. Their traced spin matrix is proportional to E; its antisymmetric triplet trace is zero. Thus this extra normal term also vanishes in the singlet. The off-shell local weights still have to be carried. No use of on-shell picture independence at h>0 was made in this last step. K=1+O(√x) at the mixed pole and the remaining finite momentum integral is J(s)=2[ψ(1/2)−ψ((1+s)/2)] as in D349 DISK (5), with J(0)=0. It supplies no extra minimal field-strength coefficient. This polarization isolates the singlet; it is not a proof that all other untraced tensors vanish. Rotational covariance and polarization fix the coefficient of the unique symmetric pair singlet in the analytic D315 block, which is the one entering I_J.

## 2. Explicit auxiliary endpoint away from reflection average

On a cubic NS vertex place two ordinary NS states at 0,1 and the algebraic state ξ¹=c∂c e^(−2φ)∂ξ at z. Choose arbitrary doubled PCO y. The only contributing PCO term is the e^(2φ)η b sector: a matter supercurrent would leave total φ charge −3. Suppress the unchanged matter pairing (for two tangent photons it is E times their plane-wave factor). From the bc Vandermonde with one differentiated c,

    < b(y)c(0)c(1)c(z)∂c(z)> = z²(z−1)²/[y(y−1)(y−z)²]

in a common ordering convention. Multiplication by the exponential ghost factors and η(y)∂ξ(z) yields F(y)=−y(y−1). SWY A.28's two ghost terms evaluate to

    −[F'(y)−2F(y)/(y−z)]/4.

At z→∞ this is G(y)=(2y−1)/4, normalized by the actual SWY B.2–3 amplitude at y=0 (−1/4), not by an unspecified scalar. G(1)=+1/4. A cubic cyclic PCO reflection average y=β,barβ with Re β=1/2 gives zero. Without that averaging the individual auxiliary cubic need not vanish.

At the D3 degeneration D349 DISK (7) has sewing choices l,r in the two local cubic coordinates with the internal node at 1. Transform to ξ¹ at infinity by f(z)=z/(z−1). Put b₀=f(r). Its unaveraged horizontal limiting primitive is

    P/(aE)=(b₀−1/2)(l+1)/(l−1)=8 G(f(l))G(f(r)).

This equality is algebraic for general l,r and reproduces the asymmetric limit in D349; it is not just the vanishing symmetric average. The factor 8 converts the two auxiliary cubics to the stripped units: SWY B.4 has propagator −2/C_D, while D349 n²a=(g_o^(3))²/4. Thus the exchanged auxiliary term with the same calibrated cubic pair is −8 G(f(l))G(f(r)) in these units, opposite to the horizontal endpoint. The mixed-pair matter scalar and pure-photon matter scalar have the same orientation convention as the ordinary ground normalization. This explicitly identifies the finite endpoint as an algebraic gauge-sector contact, not a fourth independent contact constant. One must not add the auxiliary exchange *on top of* a longitudinal Siegel contribution already sewn.

At generic ordinary momentum use the massless oscillator sector (not the on-shell Dirac quotient). Let d=α′p_node², q²=d, K_A=d I in Siegel gauge and K_ξ=−1/2 from the SWY level-zero kinetic action, with common disk constant stripped. Lorentz covariance permits cross block bq. Gauge-null vector (q,2bd) gives b²=−1/2, i.e. Maxwell Schur kernel d I−q qᵀ; the phase of b follows chosen analytic continuation. A closed external pair at each cubic gives the BRST identity J·q+2bd Jξ=0, by contouring Q on the internal rigid-gauge representative. Longitudinal Siegel exchange then equals

    (q·J)(q·J′)/d²=−2 Jξ J′ξ,

exactly the algebraic auxiliary exchange. The normalization is fixed by K_ξ, independent of the gauge phase. This is a cubic gauge-sector relation, not an assumed dotted spacetime supersymmetry of the hard density. Both external pairs are BRST closed at coincidence. At h>0 the mixed pair is not BRST closed; the identity is invoked only after taking its regular D3-end limit at fixed ordinary momentum, not across a closing mixed pole. For the E=0 physical projection in §1 the pure photon ξ¹ current is identically zero for any PCO, so its longitudinal current vanishes and no algebraic contact is needed. The pure transverse D3 cubic is PCO independent even with off-shell node because the only transverse BRST defect has unchanged φ, making the vertical φ sum −3; the longitudinal η defect is absent. The two abelian cyclic orientations of this cubic therefore cancel with common local maps (D348 OPEN-CONTINUUM (1)); external photon weights are zero, so swapping them does not introduce different external radius powers. This checks the relevant ordinary node at generic p_node² before the low-momentum extraction.

## 3. One-PCO mixed γλ and λγ: check the possible displaced R defect

Take physical photon on D3 and lifted λ on DD, with mixed w and μ ends (or conjugate order), in canonical pictures (−1,−1/2,−1,−1/2), so exactly one PCO. With PCO on photon the orbital term has a single tangent plane wave and its self contraction is zero by e·k=0. The current acts on W but not on the ND-singlet mixed R state. The opposite DD λ pole completes the current kernel to the actual rational mixed NS pole dx/x, as in D345 SOURCE. Reversing the CP orientation reverses the ordered spin generator consistently with the signed factorized cubic. No pure-brane intermediate channel joins γ and λ, because they lie on different boundary arcs.

A bare ξ vertical replacement has total φ charge −3 and vanishes. At h>0, ordinary BRST defects of the external NS/R primaries proportional to h leave that charge unchanged. The potentially dangerous *other* defect is the mixed Ramond supercurrent term cη e^(+φ/2)(χ·Γ Θ), as in D351 SOURCE/CAP. It can pair the moved ξ and now has correct φ charge. But the insertion flips the normal chirality of μ: its resulting normal SO(6) spin and the pure DD λ have the **same** normal chirality, so the two normal three-plane weights cannot sum to zero. Photon, mixed NS W and vertical ξ carry no normal spin charge. Transverse bosonic plane-wave factors do not alter this charge law. Thus this defect correlator vanishes as well in the specific ordinary one-photon/one-lifted quadratic block. This checks the positional PCO continuation at positive displacement, not arbitrary off-shell mixed Ramond auxiliary inputs. For the two-lifted four-R contact every incoming picture is −1/2, no PCO. Its spin kernels are 1/x, 1/(1−x) or their sum, as D345 SOURCE derives. The pure adjacent λλ vector pole is an abelian commutator and cancels ordered exchange; two R fields with pure ξ¹ would have total φ −3 and no PCO, excluding an auxiliary coupling. As above, no mixed exceptional stretched zero states exist (SWY after 2.14).

## 4. Unequal stubs and unequal cuts: four actual ordinary constants

Apply the preceding correlators to separate cubic stub choices α_L and α_R, not necessarily equal, with SWY B.1 local maps on each. B.5 now reads 4α_L α_R (z−1)/(z+1)(z′−1)/(z′+1)=−q. The mixed cross-ratio is

    x(q)=16q α_L α_R/(q+4α_L α_R)^2,
    x'(0)=1/(α_L α_R)=κ.

In the mixed pole collar the product of external radii is x/(A²α_L α_R), A=(4α_L α_R−q)/(4α_L α_R+q), hence ∼κ²q at small q. The product of the displaced cubic weights is precisely κ^(2h). For a unit residue R, the regularized left pole primitive has leading value R κ^h x_m^h/h. Subtract the **whole** displaced pole R κ^(2h)/h, not R/h or only the portion below a finite cut. At h→0 the difference is R(log x_m−log κ); the compact interval has −R log x_m plus its complementary other-end contribution. The pure rational two-pole cases can be handled endpoint by endpoint, with all finite cuts arbitrary and canonical endpoint residue signs kept. A bounded positive compact interpolation of radii gives no surviving O(h) integral after that subtraction. The γγ K(s) modification is uniformly integrable and at minimal order J(0)=0. Its vertical and auxiliary pieces are identically zero for the physical E=0 representative; §2 independently identifies their possible asymmetric contribution in a generic polarization. The γλ/λγ one-PCO forms and λλ four-R form need no vertical auxiliary residue in their ordinary projected states.

Consequently the finite ordinary mixed NS constant factoring the signed cubic product is F_XY=−log κ=logα_{X,left}+logα_{Y,right}, with X,Y each γ or λ, and independently chosen source-specific stubs on the two sides. The four D353 ROWS (3) entries satisfy exactly

    Fγγ−Fγλ−Fλγ+Fλλ=0.

This is an actual direct four-state calculation in the indicated analytically projected common disk section, including auxiliary endpoint/gauge conversion and positional vertical checks at the degree entering the mixed tree block. It proves I_J(tree mixed block)=0 there without assuming a dotted spacetime Ward operator. The common value at symmetric stub is 2 logα, while the individual constants need not equal one another with distinct stubs. It does not calculate arbitrary quantum external-antifield terms, nonprimary source representatives, or a nonregular hard source cap. In particular it does not show SWY's full physical common hard restriction is this analytic block with no additional contact; such an identification needs the complete marked source transport and threshold control of D351/352. No physical c_half is inferred.
