# Independent check of D374 FIBRE-SQUARE

31 December 2026. **Pass in the stripped ordinary-ground fixed-base chart; no physical invariant or all-state chain established.** I reran check_fibre_square.py; symbolic R and ten NS basis cases passed, and the nonzero crossed changes agree in both orders. Here is an additional separated-potential certificate, derived using a different rational representation of the Wick factors.

## Factor and sign check

With the χ c restored, the one-b R determinant uses the four c columns x,u,v,t. Multiplying that row by its common product denominator and reducing its cubic polynomial modulo 1,r,r² leaves a constant Vandermonde. The denominator in a is ∏r(a−r). At the +2 ghost PCO, the external φ factors are +2 at x, −1 at the raised dual d, +1 at the field f, λ and z, +4 at y. Removing the four denominator factors gives exactly (a−x)(a−z)(a−y)^4/(a−d)^2. For NS the two-b determinant is the Cauchy–Vandermonde determinant, with the extra derivative column at d defined by confluent limit of a fifth c column. Its moving-Pco factor is (a−b)/∏_{r=x,d,d,f,t}(a−r)(b−r). The external φ factors yield +2 at x,d,f, +1 at t,z and +4 at y. The pair factor (a−b)^−4 gives G=F(a)F(b)/(a−b)^3, with F=(r−x)(r−f)(r−z)(r−y)^4. The common determinant sign is fixed for each placement; neither factorization changes that order.

The R and NS η row order is precisely D373 MARKED. Exchanging the stationary R position and the moving ξ exchanges an even X and an odd ξ, so no extra permutation minus is generated; in NS the exchange of stationary PCO labels gives two signs, from ghost determinant and η determinant, which cancel. The clockwise convention of D351 reverses both fibre primitives globally. Two simultaneous moving ξ's carry zero φ charge. R allows no other outer PCO, hence −4, and NS permits one remaining +2 PCO, hence at most −4, instead of −2. In this projection there is no other η allocation allowing a double-vertical component. At coincidence the intrinsically raised R dual has precisely the +1/2 exponential; replacing any matter branch at nonzero displacement could only lower that φ charge, but would require a fresh horizontal calculation. This does not examine the exceptional or doubled states.

## Explicit separation certificate

Translate y=0. In R use the basis F(a)=a^k/(a−d)^2, k=4,5,6. The primitive difference P(a,c)−P(c,a) is exactly U(a)−U(c), with U respectively

    0
    a/d²+1/(a−d)
    2a²/d²+2a/d+2d/(a−d).

This proves vanishing mixed derivative for the complete quadratic numerator without differentiation of the full external-coordinate expression.

For NS define T(a,b)=[G_a−4G/a]/a². Expanding both η derivatives before setting α=a,β=b gives the independently grouped expression

    P(a,b;c)=∂b T(a,b)/(b−c)−2T(a,b)/(b−c)^2
             +∂a T(b,a)/(a−c)−2T(b,a)/(a−c)^2.

The second bracket has the plus sign because G is antisymmetric. For the symmetric monomial basis G=(a^i b^j+a^j b^i)/(a−b)^3 (diagonal once), partial fractions of P(a,b;c)−P(c,b;a) separate exactly as U(a)−U(c). Write U(a)=A a²+B a+C/(a−b)^2+D/(a−b); coefficients are:

| (i,j) | A | B | C | D |
|---|---:|---:|---:|---:|
|4,4|0|0|0|0|
|4,5|0|0|0|0|
|4,6|0|0|−2b⁴|−4b³|
|4,7|0|−3b²|−6b⁵|−15b⁴|
|5,5|0|0|0|0|
|5,6|0|−b²|−2b⁵|−5b⁴|
|5,7|−2b²|−6b³|−6b⁶|−18b⁵|
|6,6|0|−2b³|−2b⁶|−6b⁵|
|6,7|−4b³|−12b⁴|−8b⁷|−28b⁶|
|7,7|−6b⁴|−12b⁵|−6b⁸|−24b⁷|

These exact potential identities were checked by check_audit_fibre.py for all thirteen basis elements. They independently certify the complete fixed-base fibre closure (not just one rectangle). They also show why the primitives need not themselves be symmetric, even when their crossed derivatives agree.

## Scope readback

MIXED-CHAIN's ordinary local prism is consistent with this result: its horizontal NS BBC and BMM, R BC and MM exhaust the φ-allowed partitions at coincidence, while its vertical remaining B factors agree with the counts above. Fibre-square alone tests no base derivative. Conversely a numerical local prism equality only tests the chosen BRST-closed coincidence representatives and free-field allocations against BRST descent; it does not establish completion of physical projector sums, local-map and source transport off shell, or seams at a retained/massless threshold. The local finite equality is not the physical canonical-invariant response. D374 INVARIANT gives a concrete relative-cutoff counterexample to inferring that equivalence from a full parent master equation alone.

The two companion notes also have compatible physical signs in the explicitly checked charts. The ND double-cover current in MIXED-CHAIN follows independently by taking w(A)=sqrt((A−u)/(A−v)). The odd current projection on the two sheets yields the kernel w′(A)w′(C)[(w(A)−w(C))⁻²+(w(A)+w(C))⁻²]. Since w² is Möbius, this reduces to [w(A)/w(C)+w(C)/w(A)]/[2(A−C)²], the displayed ND enhancement on the ordinary DD pole. Thus the pair of supercurrent PCO matter factors has the same +1/4 normalization prior to the further −1/4 ghost coefficient, not the ghost-only +1/16. The radius antighost acts b₀ c∂c=−c, directly by graded contraction, consistent with the separate radius tangent. In CHAIN, for NS primary weight 1/2+d and picture −1, the total unintegrated vertex cV has weight d; Q(cV)=−d c∂c V follows from the cT and bc ghost transformations, and Q(c∂c V)=0 in the stated bottom-state sector. Since A is even and P odd, Q(A⊗P−P⊗A)=−d_v A⊗A+d_u A⊗A=0 only if paired L₀ values match. This supports the claimed elementary displaced source and cancellation for that complete pair, not its transfer to the rest of the string projector. I have not independently recomputed their numerical three-box integrals. Their reported nonzero horizontal difference, with a compensating vertical boundary, is exactly the type of relative rather than absolute identity required in the invariant argument.

**Exceptional-quartet extension (§4).** This is not among the thirteen ordinary rational potentials above. Reading PROJECTOR, E/Y carry φ charge −2 and ∂ξ, Z/H carry φ charge zero and η. Thus external sum still −6; one moving ξ and two +2 ghost PCOs give three η rows (including Z/H) and three ξ columns (including E/Y and the unattached inverse-picture closed half). Two moved ξ again cannot supply the missing +4 φ charge. The raw signed tensor uses opposite coefficients on E⊗Z and Z⊗E, consistent with their inverse BPZ norms +1 and opposite parities; their reported equal numerical crossed-square discrepancy therefore cancels. The additional Y/H terms individually vanish in that fixture, but a numerical zero of one selected square is not a symbolic identity for arbitrary exceptional coordinates. In particular the E state is not BRST closed, and only the full raw signed coevaluation can be expected to have BRST covariance; no independent proof of its equality to the source-dependent rotated exceptional Gaussian and rigid orbit quotient follows. This caveat is present in §4 and PROJECTOR. No new physical obstruction or vanishing established.
