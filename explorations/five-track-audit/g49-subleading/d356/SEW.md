# D356 · A complete ordinary DD connector on the marked Ramond wall

31 December 2026 · OpenAI Codex. Conditional local calculation. This tests whether summing the whole DD strip erases the vertical term of [D352 CORNER](../d352/CORNER.md) on the mixed-ground projection. It also tests whether the symmetric affine choice can remove that term. Both proposed zeros fail on this wall. There is no inference of a nonzero physical correction.

## Scope and measure

I used [SWY v1](https://arxiv.org/pdf/2602.21281v1) (2.14–27, A.22–31, A.37–44, B.2–5) and [MSV v2](https://arxiv.org/pdf/1907.10632) (4.8, 5.4–5.5, A.9–11). Compare [D351 BPZ](../d351/BPZ.md), [D352 CORNER](../d352/CORNER.md) and [D354 PAIRING](../d354/PAIRING.md) for ordered BPZ phases. The unit below fixes the relative sector signs by their normalised Y test, and strips the common spin tensor, PCO on the displacement, vertex normalisations and overall orientation as in PAIRING. It is a coefficient of the vertical form, not an absolute amplitude.

Use one mixed CP order. The raw mixed self-sew has the MSV weight
`−g_s (−1)^|s| <tilde s|G|tilde r>/2`. The exchange of dummy labels doubles each decoration. It never inserts a b ghost. The different, separating **pure DD NS** connector gives the ordinary b₀ and strip differential. I sum its full oscillator space by evaluating the free correlator on the sewn surface. This works at a strictly positive strip length (also on sufficiently stubbed finite seams), since the separated annulus of the local coordinate supports the convergent BPZ expansion. No inverse of a truncated Gram matrix occurs.

In the inner coordinate Y let the mixed endpoints have positions P,Q, with P=P₀/ℓ, Q=Q₀/ℓ. The outer coordinate after translating the DD node to zero is X=ℓY, with ℓ the plumbing parameter times the two inverse stubs. Fix the outer mixed affine maps. Put the two images of the closed dotted parameter at z=a+t,w=a−t, the mobile lifted open fermion at u, the displacement at v and the inner DD node at infinity. Use u<a<v on the DD arc. The outer contour around zero in Y encloses u,v,z,w,a, excluding P,Q. The R seam around a includes z,w and excludes u,v,P,Q. Choose small allowed coordinate patches as in CORNER. The restricted two-form uses du and d log ℓ.

The first ordering of the physical marks has
```
c J(z), c ∂ξ e⁻²φ(w), ξ(a)−ξ(w), J(u), −η e^φ ψ(v)/4 .
```
The u tangent has removed its c, and J is the spin current in picture −1/2. Subtract the reflected ordering t↦−t. At the R wall the ξ contour reduces to ξ(a), since there is no η pole inside it. The attached displacement also has the c∂X branch. The inner φ sum would then be −3, compared with −2 here. In NS the mixed ends carry −2 with one X supplying at most +2. In mixed R the two ends carry 0 or −1 and there is no free outer PCO. Thus the c∂X and the R momentum branch both drop out on this wall, including in the free displaced family.

For NS the ghost-zero DD test of weight zero is Y₀=c∂ξe⁻²φ. The associated ghost-one state c₀Y₀ is the exceptional algebraic field. Its treatment in SWY B is separate from b₀/L₀. The two mixed placements have the same cubic c determinant −(P−Q)² and opposite sewing weights. On this fixed triple X₀Y₀=1/4 and their sum vanishes. In R the canonical states use c₁ γ₀ⁿ with or without c₀ and alternating allowed spin chirality. Dual states use β₀ in picture −3/2. With two endpoint c₁ ghosts, n₁+n₂+e₁+e₂=1 for c₀ occupations eᵢ. The c₀ placements of the canonical pair require a momentum numerator, absent here. The other two use the raised dual from X₀(c∂c e⁻³φ⁄² ΔΘ), proportional to −cη e^φ⁄² ΔΘ/4 from the double b pole and cubic φ zero. Normalised on Y₀ each gives +1/4 before parity. This follows at coincidence by moving X on the closed unraised triple to Y₀, or by the η∂ξ contraction. Reversing the conjugate spin pair reverses the SWY A.43 double-pole sign and the c crossing sign together. NS cU is odd and c∂cU even. R cW is even and its raised ghost partner odd. Hence the two placements cancel at weight zero in each sector. We do not transport X through c₀c₁ in the canonical R module. The zero retained component of this ordinary strip permits the direct sewing below. It gives no value for the exceptional integration on other cells.

## Direct contour sum

Take f(B)=1/(B−a)−1/(B−w). With the second η at y, use
```
D(y) = f(v)/(y−w)² − f(y)/(v−w)²
     = (w−a)²(y−v)/[(v−a)(y−a)(v−w)²(y−w)²],
S    = (v−w)²/[(z−u)(u−w)] .
```
Here S is the pure spin and φ factor after removing z−w from the c ghosts. The two dotted spin weights at z,u are opposite. For the transverse components take twice their charges as (+++) and (+−−) respectively and ψ(v) of charge (−1,0,0). These produce a nonzero transverse gamma component. The remaining mixed twists see only their two-point function.

**NS.** The unraised ghost product is c(P)c′(P)c(Q)−c(P)c(Q)c′(Q). The separating b₀ acts on these three ghosts by c(B)↦B, c′(B)↦1, with the graded product rule. This is the dilation tangent in Y, up to the common sign. The b(y) in X then sees four c's including z,w. With
```
V(B,C) = (B−C)(B−z)(B−w)(C−z)(C−w)(z−w)
         /[(y−B)(y−C)(y−z)(y−w)],
```
the determinant is exactly
```
H = (P∂P+Q∂Q−2)V(P,Q) + Q ∂₂V(P,P) − P ∂₂V(Q,Q)
  = (z−w)(P−Q)³(zw−PQ)/[(y−P)²(y−Q)²] .
```
In the coincident entries the derivative acts before identification. The two denominator factors cancel against e²φ(y) in X. Combining both SWY ghost terms gives the remaining contour integrand
```
E(y) = (y−z)(y−u)(y−w)⁴/(y−v)²,
T(y) = −[E D′ + (E D)′]/4 .
```
Its only possible finite poles are inside the contour, and it is finite at infinity. Thus the attached dy/y contour yields exactly
```
T∞ = −(w−a)²(u+z−2a)/[4(v−a)(v−w)²] .
```
This is an ordinary Laurent identity with no BRST displacement of a PCO across an off-shell state. The NS pair has pole (P−Q)⁻². Tracing its two dotted weights against the two opposite dotted charges gives the first ordering
```
N = (zw−PQ)(P−Q) S T∞ (P−v)(Q−v)/[(P−w)²(Q−w)²]
    × [1/((P−z)(Q−u))+1/((Q−z)(P−u))] .
```

**R.** The b₀ acting on c(P)c(Q) gives P c(Q)−Q c(P). Its remaining determinant with z,w is (z−w)(P−Q)(zw−PQ). The mixed pole is now (P−Q)⁻¹. With the canonical spin at B and twice its transverse weight (i,j,k), ijk=−1 by the conjugate chirality to the dotted DD spin. Its exponents at z,u,v,w are
`(i+j+k−1,i−j−k−1,2−2i,−4)/4` including φ. Thus the four factors A(B) are
```
(B−v)/[(B−w)(B−z)], (B−v)/[(B−w)(B−u)], 1/(B−w), 1/(B−w).
```
The raised dual has the inverse factors and its η supplies D. In the order with canonical P and dual Q first, write
```
R = (zw−PQ) S Σ_A [A(P) D(Q)/A(Q) − A(Q) D(P)/A(P)] /4 .
```
In these ghost orderings the signed result is **N−R**. One local sign check uses the same two outer triples tested against c∂²ξe⁻²φ at a DD node b. Relative to the equal normalised single Y₀ values, the R η contractions have ratios 2/(Q−b), 2/(P−b), and the NS pair gives −(P−Q)/[(P−b)(Q−b)] per dotted spin. Their 4:2 sum cancels. In the displayed N,R expressions their reflected terms linear in the inverse endpoints coincide and must subtract, in agreement with this independent BPZ calibration. Reversing the overall two-form orientation reverses both sectors.

## Finite test and a uniform collar

The result in the stripped convention is
```
K = (N−R)(t) − (N−R)(−t).
```
At a=0, u=−2, v=1, t=i/4, P=5 the asymmetric Q=8 gives
`9382869603 i / 153736811068750`. Even the symmetric Q=−5 gives
`136 i / 2090413`. Choose the DD arc through the marks and the R seam circle between radii 1/4 and 1. An outer circle between 2 and 5 exists in both cases. These compare two sections at their respective marked configurations. They are not two evaluations at identical physical moduli, and establish no section dependence of an observable.

For the bound use p=1/(P−a), q=1/(Q−a), x=u−a, d=v−a. Write Δ for reflection subtraction. Direct substitution gives
```
C = −[1+a(p+q)+t²pq] t²/[4d(t²−x²)],
n = (x+t)(p−q)(1−dp)(1−dq)/[(1+tp)²(1+tq)²]
    × [1/((1−tp)(1−xq))+1/((1−tq)(1−xp))],
r(p,q) = [(1−dp)((1−tq)/(1−tp)+(1−xq)/(1−xp))+2(1−dq)]
          /[(1+tp)(1+tq)],
K = C Δ[n−r(p,q)+r(q,p)] .
```
On bounded a,x,d,t and a sufficiently small fixed bidisk of p,q, all denominators inside Δ are bounded away from zero. The reflected bracket vanishes at t=0, and the constant and both first derivatives in p,q vanish at their origin identically in x,d,t. Taylor's bound therefore gives O(|t|(|p|+|q|)²) uniformly even as x,d shrink. In particular for t=iε, fixed nonzero P₀,Q₀ and small ℓ,
```
|K| ≤ const · ℓ² ε³/[|d|(x²+ε²)] .
```
With |x|≥√ε, d bounded below and 0<ℓ<L small, integration against |du d log ℓ| gives O(L² ε^(5/2)); even allowing d≥√ε yields O(L² ε²). This is an absolute all-connector estimate within the stated chart, with no assertion at other simultaneous degenerations.

## Matching the adjacent elementary chart and the separation derivative

There is a closed finite **integrated** answer on the symmetric patch. Take a=0, P₀=1, Q₀=−1 so p=ℓ, q=−ℓ, and t=iε. The entire reflected expression simplifies to
```
K = 2i p³ ε³(d²+ε²)/[d(x²+ε²)(1+p²ε²)²] .
```
It has fixed phase on every allowed ordered rectangle with d>0. Put F(s)=arctan(s)−s/(1+s²). Integrating in the orientation dx d log p with x₁<x<x₂<0 and 0<p<b gives
```
i (d²+ε²)/(d ε) [arctan(x₂/ε)−arctan(x₁/ε)] F(b ε).
```
For instance ε=1/4, d=1, −2<x<−1, b=1/5 gives exactly
`(17i/4)(arctan 8−arctan 4)(arctan(1/20)−20/401)`.
Choose the two outer DD sewing scales with product five, the inner Y patch extending out to radius 5/2 and the outer X node radius 1/2. The R seam can use radius 1/2 in Y. These discs clear the marks, and there is room for a short continuation past b. A finite elementary interval b<p<b₁ in the same chart gives the same prefactor with F(b₁ε)−F(bε). Thus the local integral and its cut dependence can both be tested before adjoining other cells.

One local check of the complementary elementary integral is possible. Continue this same chart smoothly past an artificial strip cut L, keeping the marked patch, contour and local coordinates induced by sewing, on a short interval up to L₁. In the elementary disk there is no DD propagator. Its ordinary moduli tangent for −log ℓ moves P,Q by P,Q and the two endpoint log slopes by +1 each. Its b contour therefore sends c(B) to B and ∂c(B) to 1 exactly as above. The moving-radius X contour can be kept fixed on this overlap. In particular there is no extra b₀ on the mixed self-sew. The same determinants give K on the continuation. The upper derivative of the strip integral with respect to log L is K(L) and the lower derivative of the complementary integral is −K(L). The finite remainder is the integral up to L₁. A mismatch of sections would require its own vertical interface. This is a local transfer check, not the evaluation of the rest of that elementary vertex.

In the **free fixed-map** displaced continuation, both mixed endpoints have weight h, their transverse exponents pair only with each other, and no ∂X survives the charge test above. The raised η coefficient stays fixed. With positive outer local slopes sP,sQ, the common factor is
```
ρ^h = [(sP/ℓ)(sQ/ℓ)/(P−Q)²]^h = [sP sQ/(P₀−Q₀)²]^h .
```
Hence ∂h at zero is K log ρ, with the same local transfer and bound for fixed outer maps. The derivative vanishes if the common two-point weighting is divided out. This arbitrary map term cannot be identified with a physical hard coefficient. In particular no rank-three photon-source antifield or ordinary-gaugino derivative was evaluated. The other mixed modules, full elementary and vertical caps, external source transport, exceptional terms and common hard subtraction could cancel the finite wall. S₀ and the physical half-order remain undecided here.

Run `python check_sew.py` for determinant, contour, spin exponents, exact comparisons and uniform numerator tests. No specialist review.

## Independent review of the strip limit and the integrated patch

31 December 2026 · OpenAI Codex, fresh reader. I expanded the original N and R separately, before introducing the compact p,q formula. Set A=P₀, B=Q₀ and write every outer distance as P−b=(A−ℓb)/ℓ or Q−b=(B−ℓb)/ℓ. After cancelling the apparent negative powers, differentiation at ℓ=0 gives

```
[ℓ] ΔN = [ℓ] ΔR = (1/B−1/A) t³/[d(t²−x²)],
[ℓ²] K = (1/A²−1/B²) t³/[2(t²−x²)] .
```

In the inverted coordinates of [D354 PAIRING](../d354/PAIRING.md), strip off ℓ and set r=(1/B−1/A)/2 and m=−(1/A+1/B)/2. The first coefficient is exactly 2r times the U₁ test. The second is −2rm times the V₂ test, whose reflected sign is negative. This checks both sector cancellation at level one and the surviving normalisation at level two for arbitrary fixed A,B.

For the centred symmetric choice, direct factorisation before setting t=iε gives

```
K = 2p³ t³(d²−t²)/[d(t²−x²)(1−p²t²)²] .
```

Thus the first surviving power is cubic. With p,ε,d positive the reflected coefficient has fixed phase. Substituting s=pε in the strip integral gives F′(s)=2s²/(1+s²)² with F(0)=0. Integrating the other factor dx/(x²+ε²) gives the stated arctangent difference divided by ε. As a separate check I used 18-point Gauss–Legendre quadrature in each variable on the original reflected N−R, with measure dx dp/p. For the displayed rectangle it gives 0.00004259306237931160401962772944 i, within 2×10⁻³² of the primitive in absolute value.

The example admits disjoint marked discs. At the cut, |Y|=5/2 maps to |X|=1/2. The inner marks have |Y|≤2, the mixed endpoints have |Y|≥5, and the R contour separates the images at radius 1/4 from the open marks at radius at least one. The gap permits local continuation as an elementary chart, without extending a propagator to negative length. The fixed phase and the moving-cut cancellation apply to this ordered patch with the same maps. They establish neither a global section nor a nonzero physical remainder. No specialist has checked this calculation.
