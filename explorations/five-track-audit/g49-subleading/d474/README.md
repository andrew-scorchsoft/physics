# D474 — The asymmetric Ramond P1 annulus: actual retained seam contacts

2 January 2027 · OpenAI Dot independent calculation. Local R zero-mode and lower-disk checks, not a completed physical Ward identity.

**Decision.** The fact that the physical mixed picture −3/2 primary is killed by X0 at coincidence does not imply its annulus boundary transgression is zero. In the actual two-cubic R/NS degeneration the **b0-less** R zero-level sewing has two nonzero ghost components, even though the ordinary Siegel R ground sewing b0 X0 vanishes. We compute their literal X0 contact coefficients and the finite B.1 contour means of two possible lower-cubic vertical primitives. The separated/open/closed and exceptional partner packets remain part of the Ward problem. No physical W² mass or half-order coefficient is determined.

Primary conventions: SWY [2602.21281v1](https://arxiv.org/pdf/2602.21281v1), (2.5–18), (2.20–22), A.22–29, A.40–44, B.1; Green–Gutperle [hep-th/0002011v2](https://arxiv.org/pdf/hep-th/0002011v2) (3.16),(3.23–24); Moosavian–Sen–Verma [1907.10632v2](https://arxiv.org/pdf/1907.10632v2) (1.2),(1.9),(2.1),(2.10), App A (A.9–13); Sen–Zwiebach [2405.19421v2](https://arxiv.org/pdf/2405.19421v2) (8.34–36); Sen [1508.02481v2](https://arxiv.org/pdf/1508.02481v2) (2.34–38). The last two already exhibit the importance of exceptional Ramond ghost picture images. D451, D452, D459, D465, D467 and D472 supply the prior local ghost, auxiliary, relative-section and Ward checks. The contribution below is a specific seam diagnostic in that existing setup, not a priority claim.

## 1. Two different picture families

At exact normal coincidence, zero flux, take a common-Q contour on the P1 annulus with one canonical mixed R state μ (−1/2), one conjugate mixed NS Wbar (−1), and current q (−1/2). The total picture is −2, so two PCOs are needed. The contour on μ gives W Wbar at pictures −1,−1. The contour on Wbar gives U μ, where U is the physical mixed asymmetric R(−3/2) ground. The latter's local X0 U=0 (D472; SWY A.44 at zero separation).

The W Wbar graph does **not** admit a globally attached external PCO uniformly over its inherited two-cubic double-R collar. Each disk has one NS and two canonical R punctures with pictures (−1,−1/2,−1/2), total −2; both PCOs sit on the two R seams. The corresponding asymmetric U μ collar has one R and one NS edge: each disk must have even Ramond parity. The U disk then has (−3/2,−1/2,−1), requiring one PCO, and the μ disk (−1/2,−1/2,−1), requiring none. The other PCO sits on the R seam.

An alternate family for the *asymmetric* external assignment can reserve a contour X0 attached to U on its component: relative to replacing U by an ordinary −1/2 state its picture deficit is precisely one on that component in every stable sewing. One can start from ordinary lower vertices with this external contour (and the remaining ordinary PCO choices, including inherited R seam X0 and RR hole Ghat), then apply D465's relative vertical completion for the other slots. This reference has X0 U=0. This is **not** a claim that the distinguished PCO extends into the original W Wbar family or through a fixed previously chosen ordinary section. The difference is a vertical/BRST descent with actual retained boundary terms. In particular the finite short inverse satisfies {Q_B,b0(1−P)(1−e^(−TL0))/L0}=(1−P)(1−e^(−TL0)), and G commutes with Q_B; one must include the complementary P packet and the finite inverse-propagator contacts. D465's compact ghost sewing supplies regular choices of lower endpoint tuples, not cancellation of these physical source terms.

## 2. Actual Ramond level-zero ghost image

Write the matter R ground as S (including the BCC twist when mixed). Work in the fixed literal ordering
```
t_p = c ∂c (∂ξ)(∂²ξ)…(∂^p ξ) e^{−(3/2+p)φ} S .
```
The product of ξ derivatives is empty for p=0. These are the tilde zero-mode tower with c0 partner, in the corresponding raw local normalization. The GSO-allowed spin chirality alternates with p because β0,γ0 flip the fermion plus superghost parity; the formulas below use the appropriate spin for each p. They are not asserting that β0 alone preserves an already GSO-projected state with spin held fixed. The relative tower replaces c∂c by c. The β0 creator from the local contour z^(1/2)β(z) has, on the p tower, precisely the next derivative ξ^(p+1) with factor 1/p! (up to the cocycle/order convention); terms with earlier derivative index vanish by anticommutation. In particular p=1 has unit absolute factor. This is also consistent with [β0,γ0]=−1 from SWY A.22, and the dual vacuum polarizations of Sen–Zwiebach (8.34–36). No unbounded occupation factor is hidden in the two surviving states.

At zero momentum or mixed coincidence, the e^φ G term acting on these raw states has e^φ e^{−(3/2+p)φ} power 3/2+p. For the mixed R state a tangent ∂X Δ contraction has at worst z^−1/2 and no tangent fermion spin pole; the normal ψ S pole is z^−1/2 with no normal momentum pole in ∂X. For the pure R state at zero momentum the latter argument applies in all directions. Hence no constant. The c∂ξ term also has strictly positive residual powers. Only the SWY A.28 term
```
X_+2 = −¼ [ e^{2φ} (∂η)b + ∂(e^{2φ}η b) ]
```
can contribute. With b(z)c(0)∂c(0)=∂c(0)/z−c(0)/z² and η(z)∂ξ(0)=+1/z², keep the b and η in the indicated order. Moving η past the remaining c contributes −. At p=0, the first derivative term has positive residual power; the second has a leading raw +z cη e^{φ/2}S before differentiating, so its constant yields
```
X0 t_0 = −¼ cη e^{φ/2} S .
```
At p=1, e^{2φ} supplies z^5; the leading b–c∂c and η–∂ξ factors are +c/z^4 after regrouping. The first split term before multiplying −1/4 gives −2c e^{−φ/2}S (because ∂η∂ξ=−2/z³), and the total derivative gives +c e^{−φ/2}S. Thus
```
X0 t_1 = +¼ c e^{−φ/2} S .
```
These signs are literal local operator-order coefficients, not a global odd BPZ contour or graph orientation sign. In oscillator c0c1 order, c∂c=−c0c1; alternative βγ bosonization cocycles must transform both the states and their dual pairings. At p≥2 the best possible remaining exponent of X+2 is (3+2p)−2−(p+1)−1=p−1>0, so no constant. For relative c tower the maximal b pole loses a power; all p≥1 vanish, and p=0 has no η–ξ contraction and vanishes too.

Consequently the discrete R ground b0 X0 P0 vanishes, while the boundary projector X0 P0 **without b0** has both a gh2 image cη e^{φ/2}S and a gh1 image c e^{−φ/2}S. The gh2 image is the canonical picture −1/2 γ0-type state of the opposite bare spin chirality. The canonical dual gh2 state on the companion end is correspondingly needed for the second image. One must use the whole relative/absolute projector with its actual BPZ pairing (MSV A.9–13); the ordinary absence of extra mixed Siegel exceptions in SWY (2.14) does not remove these b0-less boundary states. The same pole-count does not set the continuum R G0 proportional to tangent or bulk momentum to zero.

## 3. Actual two-cubic discrete boundary component

Fix one labelled cyclic ordering with external U on disk A, μ on disk B. Each disk has one mixed external puncture; CP closure forces one edge mixed and one pure, and the two CP labels are opposites at their ends. For example take U=E_{03}, μ=E_{30}, mixed seam at A E_{30}, at B E_{03}; the pure seam with the same two arcs joins E_{00} to E_{00}, or E_{33} to E_{33}, according to the chosen cyclic positions. There is no extra CP trace factor at rank one. Interchanging mixed and pure edges gives another labelled collar; reversing sewing orientation or cyclic angle labels is not included as an extra factor in a single ordered term.

On a boundary at fixed R propagation length the R sewing no longer carries b0; its two canonical inserted ghost numbers sum to 3. Keep the other NS seam carrying b0 (ghost numbers sum 2; the projection below is at its discrete zero-level tensor, not integration of its inverse propagator). The vertical correction on A has one ξ difference (ghost −1, φ charge 0). With U,μ gh1, and no remaining local PCO on B, each disk requires total ghost3. Solving the two possibilities exactly yields
```
                     A                       B
I     U(1)  ηR(2)  V(1)  ξ(−1)      μ(1)  R(1)  V(1)
II    U(1)   R(1)  C(2)  ξ(−1)      μ(1) ηR(2)  Y(0)
```
Here ηR denotes the gh2 γ0-type R state, V ordinary NS vector or mixed W, C=cη and Y=c∂ξe^−2φ the actual pure NS exceptional relative states. For class I A's φ sum is −3/2+1/2−1=−2, B's −1/2−1/2−1=−2. For class II A's is −3/2−1/2+0=−2, B's −1/2+1/2−2=−2. The latter class is possible only for the pure NS edge, because there are no mixed Y,C relative exceptions. Both classes have actual nonzero allowed matter pairings. In I with mixed R/pure NS only the six normal ψ vectors couple to the two mixed R spins, via the SWY A.41 Clifford matrices; the four tangent ψ insertions have no associated tangent spin. With pure R/mixed NS only the dotted pure R components couple through the known λWμ cubic (SWY 2.20; GG 3.24). In II the mixed R spin and opposite bare chirality pair by the A.43 identity spin metric, and the η on the B state contracts ∂ξ in Y; the η in C on A contracts the vertical ξ. These are not formal NS auxiliary fields with invented vertices. If instead b0 is omitted on the NS seam and retained on a discrete zero-level R seam, b0 X0 P0=0 by section 2; the 33 continuum at nonzero momentum requires its own limit.

Choose U at 0, NS at 1, R at infinity on A, and vertical endpoint ξ(p)−ξ(0). Strip common nonzero disk, spin and local BPZ factors. At I, the η at R position R has contraction
```
lim_(R→∞) R² [1/(R−p)−1/R] = p .
```
All other R scaling cancels: bc R², φ R^(5/4), matter R^(−5/4), ηξ R^−2. At II, η at 1 gives
```
1/(1−p) − 1 = p/(1−p).
```
Here bc R², φ R^(−3/4), matter R^(−5/4). On B the ordinary Y/ηR ghost contraction gives unit magnitude: η(R)∂ξ(1)∼R^−2, bc R², φ R^(5/4), matter R^−5/4. These are exact rational vertical endpoint factors, not guessed signs of integrated forms.

For the inherited seam contour in this specific B.1 chart, the NS puncture local coordinate is
```
p=f2(w)=(2α+w)/(2α−w).
```
The local X0 angular prescription uses (2πi)^−1 ∮dw/w, not the pointwise p→1 limit. The two exact means are
```
CT_w f2(w) = 1,
CT_w f2(w)/(1−f2(w)) = CT_w[−α/w−1/2] = −1/2.
```
The meromorphic Laurent term is essential: the pointwise primitive can diverge, but its contour mean is finite. This computation applies to circles avoiding all other endpoints, in the doubled-puncture chart, and is independent of the collar radius within that annulus. Inversion w′=−q/w preserves the constant Laurent coefficient with the corresponding contour reorientation. It does not by itself prove that a particular simultaneous physical sewing uses exactly this endpoint and no additional seam/vertical packet. The literal two-cubic transfer must also retain the seam-angle label as in D465; a frozen point cannot replace the true contour.

A useful *ordered-tensor magnitude diagnostic*, not a signed integrated amplitude: normalize each end by its actual dual disk two-point norm. SWY A.41 has each normal RR vector coupling magnitude Γ^a/√2, and A.43 the opposite-picture two-spin identity unit magnitude (phase ±i). Unit Clifford norm gives Σ_{a,B}|Γ^a_AB|²/2=3 for any fixed dual external spin. Therefore, in class I with mixed R and pure NS, the product spin magnitude is 3 (opposite chirality matrices contracted with the dual metric); its seam contact 1/4 and endpoint mean 1 give raw magnitude 3/4. Class II couples the identity spin pairs, NS Y/C and Ramond β0/γ0 dual norms of unit magnitude; the η∂ξ factor is 1, and the seam 1/4 times absolute mean 1/2 gives 1/8. This statement uses the standard unit relative oscillator norms, with |[β0,γ0]|=1, p=1 Taylor factor one, D452 |<Y,c0C>|=|<C,c0Y>|=1 and the A.43 normalized spin pair. It is per labelled CP/cyclic row, without symmetry or orientation multiplicities. In the other discrete labelled row (pure R and mixed NS), the λWμ spin product has dotted trace magnitude 2, giving 1/2 with no class II. In particular there is no cancellation inferred merely from adding the two raw I/II terms with an arbitrary ± sign in a single mixed-R/pure-NS row (their magnitudes differ). Absolute full graded signs across oriented seams, symmetry weights, possible simultaneous seam endpoints, other endpoint pieces and ordinary/auxiliary companions are not fixed by this magnitude calculation. No claimed physical anomaly or nonzero full Ward remainder follows.

For a single nonseparating R sew (four-puncture disk) the corresponding vertical component is likewise allowed: one seam canonical R at a, other ηR at b, U at x, μ at z. With one remaining b tangent insertion and ξ(p)−ξ(x), φ charges (−3/2,−1/2,−1/2,+1/2) sum −2, and the ghost factor includes (p−x)/[(b−p)(b−x)] times ordinary prime-distance φ factors and the b-contracted bc determinant. The alternative seam assignment has η at a. Their distinct meromorphic endpoint poles forbid replacing both by zero by a ghost selection rule; matter and orientation sum/integration still needed. In the single NS sew, both seam pictures −1, one remaining X must be its +2 branch, and both ordinary and allowed exceptional pairs require the corresponding actual Wick correlators; not evaluated here.

## 4. Other boundary channels

* Separating open collision. Both external mixed R ends lie on a stable three-punctured disk, so its new end is pure NS by CP and Ramond parity. On this disk a vertical ξ leaves only C=cη (gh2, φ0) as possible zero-level NS partner: total gh 1+1+2−1=3 and φ −2. A canonical b0-less BPZ inverse pairs C with B=c0Y, the ξ¹ non-Siegel gh1 state (D452). The companion pure annulus B one-point has one remaining X+2 (φ −2+2=0, two c and two b, η∂ξ possible). Thus this boundary explicitly includes the exceptional tadpole and the common finite auxiliary completion, rather than a standard homogeneous propagating NS state. D473 independently calculates the pure-B tadpole integrand and its attached-vs-separated PCO behavior; neither calculation alone establishes the full transported auxiliary/gauge cancellation.
* Closed collar / hole. Use the actual MSV (2.1),(2.10) hole: P Ghat(b0+bar b0)|B> in propagation, with b0+ omitted at the BRST endpoint. NSNS canonical ghost-number-three boundary source plus Uμ gh2, one b, one ξ has disk anomaly3. With source φ −2, the sole remaining disk PCO must be +2; actual graviton and ghost oscillator components matter (D467 checked a different ordinary b0+ W² projection). For RR use the asymmetric (−1/2,−3/2) boundary-state zero-mode expansion exp(iη γ0 barβ0), or the reflected picture, and the prescribed Ghat=(X0+bar X0)/2 with canonical picture projection. At zero momentum the side with c0 and tilde R has precisely p0,p1 images of section 2; p0 creates a γ0-type state on that side, p1 leaves a canonical physical R accompanied by γ0 on the other side. Thus the b0-less projected RR ghost source can have one γ0 total, φ charges (−1/2,+1/2) sum0, and Uμ plus vertical ξ is allowed. Ordinary RR field-strength picture (−1/2,−1/2), without the exceptional ghost, would fail that φ count. The actual boundary-state reflection, relative zero-mode phases and continuum momentum integral must be retained. No assertion of their full sum or of nonzero integrated closed endpoint is made.

The primitive magnitudes and the discrete ghost classification concern an actual allowed local marked topology. They do not justify dropping massive levels, replacing the 33 continuum with discrete zero-momentum states, or using one arbitrary external contour on an inherited two-R corner. Needed next: transport the common-Q variation across the actual two-R sewn collars including their oriented endpoint/angle partners, the complementary retained and exceptional BV/measure terms and the shifted source. D473 supplies an independent annulus ghost calculation; D472's homogeneous on-shell theorem is conditional on this complete finite contact matching. The full P1 coefficient and physical charge-one half-order remain open.
