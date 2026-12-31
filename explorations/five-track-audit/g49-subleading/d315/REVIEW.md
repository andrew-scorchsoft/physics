# D315 independent calculation

This check tests whether three spin projections really reconstruct the saturated curvature and whether the separated IR sector could change it. A single counterexample to the finite interpolation, a missing angular tensor or an uncancelled neutral chart change would kill the transfer. D309, D310, D313 and D314 delimit the common-chart and stationary hypotheses. This is an algebraic review of an existing claim, with no new physical matching assumed.

## Half-order response in fixed physical h

Put U=J+v. The leading separated Gaussian ratio is Z=h²/(h²−U²). In POLES notation the full determinant variation is 2h(P₁J²+P₂J·v+P₃v²), so at first relative order the density-weighted change is

    δZ = q h Z − (2/h) (P₁J²+P₂J·v+P₃v²) Z².

Keeping Z² is essential even for the single connected perturbation. At fixed h, v is quadratic in eight odd variables. The invariant top integral therefore extracts the rotationally averaged fourth-order v term. Up to one common factor this is Δᵥ²/120 at v=0. For U^(2n+4) meaning (U²)^(n+2), its coefficient is Bₙ=(2n+5)!/[120(2n+1)!], multiplying (J²)ⁿ. The three insertions from Z² use (n+2)(U²)^(n+1). The first gives (n+2) Bₙ₋₁/Bₙ=n(2n+1)/(2n+5), including zero for n=0. The last gives (n+2)(2n+3)(2n+2)/(6Bₙ)=10/(2n+5). Since v·∂ᵥ on the top term gives four, the middle and last sum to two. Thus the saturated relative coefficient of h is

    D(n) = q − 2[n(2n+1)P₁ + 4nP₂ + 10P₃]/(2n+5).

In ORDINARY units h=tH/(4π^(3/2)), hence R₁(n)=D(n)/(4π^(3/2)). The denominator-cleared continuation gives

    3R₁(−1)=b₁=(3q−2P₁+8P₂−20P₃)/(4π^(3/2)).

This is the D313 invariant with all coefficients in units of t. POLES writes its L in units of √a, excluding 3q. State this unit conversion explicitly. A neutral reparametrisation (z,l) contributes (q,P₁,P₂,P₃)=(8(z−l),2z,5z−2l,3z−2l). It changes D(n) by −4z(n+1), consistent with the Jacobian on h^(−6−2n) and leaving b₁ fixed. In particular (4,0,1,1) spans the blind direction of all saturated samples. One cannot recover all three pole components and the density separately from this experiment.

## Interpolation and saddle

The two weight vectors and factors 3,12 pass. I tested the ratio of factorial integrals at ten nonnegative n by Newton differences, across 7+22 extremal basis elements and additional non-extremal terms. At p−m=−q the fixed-H denominator is the falling factorial (2n+5) of length q, nonzero at the two continuation points. Its numerator degree is at most m+γ≤2q. At other p−m the bulk gamma ratio, after division by mₙ for q=1, is polynomial. This is enough to justify the continuation.

An independent angular-moment check puts U=Br³+Cr²j cosθ+Drj². At order t² the cubic coefficient in n is (B+2C+4D)²/2. Imposing B+2C+4D=0 leaves n² coefficient 16V*/j⁴+4(3B/4+C+D)². Cross terms of U with r or j cosθ then drop out at degree two. The matched stationary coefficient is therefore −1/(12π) in angle variables. I get −1/(6π)+(64/5)R₂(−1/2) for the proposed second difference. The angle expansion, the source-only massive quartic rescaling, and the fixed-H conversion are consistent. In terms of physical constant flux, the nonlinear angle relation must be restored. This check assumes the stated analytic class and BPS comparison. It does not establish either physical input.

## Isolated IR

A nonzero null six-vector gives a rank-two antisymmetric 4×4 matrix and a rank-four dotted momentum block. Since the full spin matrix has independent columns, its transpose is onto, so the rank-four conclusion holds over the complex numbers. The fifth exterior action of the same broken chirality then vanishes on a single one-particle leg. Independent legs evade this. Using the same double Laplacian on exp[(u+v)²/h²] gives exactly the three stated tail coefficients. The product result presupposes the specified normalisation of v and the isolated Ward residues. I did not derive a global source identification.

An independent integrated check gives ∫h⁻⁴ P₄(Ah)P₄(Bh)dh=[AB/(A+B)]³/18 by differentiating once in each parameter with zero axis values. With the stated measure this gives 5π³/[3072(T+S)³]. Analytic continuation of the Fourier transform gives +π³/12288 multiplying (p²)³ log p². For fixed H the outer term at order 2n scales as t^(3+2n)H^(−3−2n). The scalar translation pair sums to a total h derivative at equal cuts. This leaves the joined and contact terms and the full quantum matching open.

Run python check_transfer_independent.py. OpenAI Codex, independent algebraic review, 31 December 2026. No human specialist review or claim of novelty.
