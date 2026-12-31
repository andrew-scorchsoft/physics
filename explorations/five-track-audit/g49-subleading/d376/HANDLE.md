# D376 — handle: analytic reduction of the all-ordering cubic Koba–Nielsen coefficient

31 December 2026 · OpenAI Dot. **Exact handle puncture integral in the standard genus-two chiral integrand; its scalar moduli integral has a power divergence and a computable cutoff finite part.** This is a zero-instanton Euler −1 calculation, not D375's instanton Ward problem. The matched physical coefficient is not proved: the global open-supermoduli lift, relative topology normalization and shared infrared prescription remain necessary. No specialist review.

## 1. Actual topology, real locus, Green operator

An oriented genus-one surface Σ with one boundary C doubles to a genus-two surface D. In the original basis of Kiem/Park/Sato [hep-th/0011019v2](https://arxiv.org/pdf/hep-th/0011019v2) (2.6–7), or Antoniadis/Taylor [hep-th/0403293v2](https://arxiv.org/pdf/hep-th/0403293v2) (2.1–2), use

    Ω = [[x+iy, −il], [−il, −x+iy]],   y>l>0,
    ρ: a1↔a2, b1↔−b2; C homologous to a b^−1 a^−1 b in Σ.

The latter reference fixes l positive, not merely |l|, by (2.10). Let ω_i have unit a-periods and these b-periods. At C, ω1=barω2. Use the real boundary basis η=(ω1+ω2,−i(ω1−ω2))/sqrt(2), α=Reη, β=Imη=*α; η|C=α|C, β|C=0. In this basis α and β are even and odd under the involution, respectively. The determinant of this basis change is i; a product of two Δ's obtains sign −1 if comparing directly to the original complex ω basis. This phase accompanies the chiral measure transformation, and the calculation below specifies the real η basis; it is not a topology-relative absolute sign calibration. Since C bounds the half-surface, every cycle integral ∮C η_I is zero.

Kiem/Park/Sato (2.54–55) give the ordinary NN boundary Green function at zero background B; the topological noncommutative terms vanish and the physical covariance is α' times the scalar G,

    G(z,w)=−log|E(z,w)|²+2π (Im Abel(z,w))ᵀ (Im Ω)^−1 Im Abel(z,w).

This is the full doubled Green with local singularity −2 log|z−w|, up to separable local-coordinate functions. On zero-mean boundary currents every such separable term disappears. It is crucial here that G is the globally monodromy-corrected function (not prime form alone), i.e. 4π times the doubled inverse Laplacian on zero-mean sources. Equivalently 2π times the inverse-Neumann boundary source response on Σ, since the even doubling reflects the boundary source. No integration over an imaginary or spurious transverse open zero mode is involved in this identity.

For the supersymmetric kinematic factor, Tourkine [1901.02432v2](https://arxiv.org/pdf/1901.02432v2), §4.1 (4.1–3), uses a single chiral D'Hoker–Phong factor in the orientable two-loop open-string amplitude. The actual chiral result of D'Hoker–Phong [hep-th/0501197v1](https://arxiv.org/pdf/hep-th/0501197v1) is (11.31–32). We test that standard representation on the handle, rather than infer its coefficient by the Garousi conjecture. The closed derivation removes exact insertion-point terms; for the physical open decorated chain the transfer and all collision/collar terms must be verified. In particular neither the Cartan low-energy color cancellation nor the closed absolute value squared integrand is a substitute for the oriented open-string density.

## 2. Sum boundary orderings first

All external photons are U(1), so each cyclic Chan–Paton factor on the one boundary is the same; the union of insertion-order chambers is C^4 (a common cyclic symmetry factor belongs to overall normalization, not to the shape integral). No identity stack factor allows us to discard the handle. On each compact modulus before taking degeneration limits, use the scalar coefficient of the gauge-invariant tensor K with

    s=−2 k1·k2, t=−2 k2·k3, u=−2 k1·k3, s+t+u=0,
    Y = −s Δ14 Δ23 + t Δ12 Δ34,
    Δij=η1(zi)η2(zj)−η2(zi)η1(zj).

This is the D'Hoker–Phong (11.32) polynomial in the real boundary basis. Expand exp[−α' Σ_{i<j} ki·kj Gij]. A term with any isolated insertion position vanishes exactly because ∮C η=0. Thus terms of KN degrees zero and one vanish, including the handle's K times one- and two-power Mandelstam coefficients at fixed smooth modulus. At KN degree two only the three disjoint pairings 12|34, 13|24 and 14|23 survive. The logarithmic coincidence singularities are locally integrable degree by degree on a smooth compact boundary, so ordering chambers meet on null measure sets and need no regularization for this projection.

Define the symmetric matrix

    M_ij = ∮C∮C α_i(z) G(z,w) α_j(w).

The independent contractions of the two epsilon tensors for those pairings give −2s det M, −2u det M and −2t det M, respectively. For instance G12 G34 kills Δ12 Δ34 by symmetry of M, while its crossed contraction against Δ14 Δ23 is 2 det M. The expansion coefficient after full puncture integration is therefore

    α'^2/4 [−2(s³+t³+u³)] det M
      = −(3α'^2/2) stu det M,

in the real-basis and KN convention just specified. Here the two orderings of disjoint Green edges cancel the 1/2!; the common kinematic normalization and possible overall cyclic symmetry factor are not fixed. Using the double sum convention instead of the covariance convention requires the corresponding change in the definition of G or α'. There is no arbitrary ratio fitted to a modular conjecture.

## 3. Exact Green pairing by Hodge projection: no theta quadrature

This step computes actual boundary Green integrals, not a model replacing them by a cylinder. Put h_i=1_Σ α_i as an L² one-form on the smooth closed double D. Its normal component at C is zero, so its distributional codifferential is zero (the interior harmonic α_i is coclosed and the step function introduces no normal flux). Its exterior derivative is the signed boundary distribution α_i|C; the common sign drops out of all bilinear pairings. Under Hodge decomposition h_i has harmonic and coexact parts only. For each scalar eigenmode of positive eigenvalue λ the coexact one-form *d f /sqrt(λ) has norm one; pairing d h_i with f reproduces its coexact coefficient times sqrt(λ). Thus the zero-mean scalar Green pairing of d h_i equals the inner product of the coexact components. The local −2 log singularity in G fixes its multiplier 4π relative to the scalar inverse Laplacian.

The full D harmonic Gram matrix of α_i is A=diag(y−l,y+l), from the standard Riemann bilinear relation; β_i has the same matrix and is orthogonal to α_j by parity. The h_i Gram matrix is A/2; overlaps against α_j are A/2, and against β_j are B_ij=∫Σ α_i·β_j. The latter is skew, because *β_j=−α_j. Subtracting both harmonic projections yields

    M = 4π [ A/4 − B A^−1 Bᵀ ].

No unknown harmonic periods of the Neumann potential have been omitted. The harmonic projection is precisely the subtraction that would be missed by treating an Abel primitive on a handle as globally single-valued.

One can get B analytically, without a boundary integral: *α=β gives α1∧α2=β1∧β2 pointwise, and β has zero tangential boundary value. For relative closed forms β_i the boundary term in the bilinear relation vanishes, so on the half a1,b1

    β(a)=(0,−1)/sqrt(2), β(b)=(y−l,−x)/sqrt(2),
    ∫Σ β1∧β2 = det(β(a),β(b)) = (y−l)/2.

Thus B_12=−(y−l)/2. As a separate source readback, Antoniadis/Taylor (2.9–10) give the half Hermitian period pairing (with their i/2 included in integration notation) H=[[y−l/2,−l/2],[-l/2,l/2]]. Transforming by the above unitary real boundary basis gives Re H=A/2 and −Im H=B, agreeing exactly. For any positive symmetric two-by-two A and skew B=b ε, B A^-1 Bᵀ=b² A/det A. Consequently the matrix and its determinant simplify to

    M = 2π l A/(y+l),
    det M = 4π² l² (y−l)/(y+l).

This is strictly positive for interior l>0, y>l, and vanishes at the small-hole limit l→0 at fixed y. Neither a generic argument about boundary null homology nor setting B=0 would produce this value. There is no further Green integration. It gives the real-basis handle's compact cubic numerator explicitly.

## 4. Scalar determinant and the whole modular integral

The genuine one-boundary handle has distinct NN and DD weights. Antoniadis/Taylor (3.1–2) show that each noncompact boson contributes the chiral oscillator square-root times (y+l)^−1/2 (NN) or (y−l)^−1/2 (DD), respectively. The ratio is fixed by the actual involution and their compact-winding derivation (3.4–6). In the D3 case, four NN and six DD directions therefore give scalar weight W=(y+l)^−2(y−l)^−3, apart from the chiral determinant. Do not take a literal square root of the ten-dimensional closed measure or multiply a planar det(Im Ω)^−2 in this chart.

There is a useful exact consistency check with the alternate Kiem/Park/Sato (2.8–12) chart, whose anti-real normalized ω are imaginary on C. Their symplectic transform has det(CΩ+D)=2i(y−l), and the new imaginary period matrix is

    T'=1/[2(y−l)] [[x²+y²−l²,−x], [−x,1]],
    Re Ω'=[[0,1/2],[1/2,0]],
    det T'=(y+l)/[4(y−l)].

The combined chiral d³Ω and Y has modular weight −5 in det(CΩ+D). Accounting for this, W transforms in magnitude to [2(y−l)]^5 W=2(det T')^−2. This reconciles the two primary formulas up to a constant and the chiral orientation phase. The handle cannot be integrated in the three-boundary imaginary-period cone.

For the standard chiral lift with this scalar determinant correction, use the relative modular group and domain of Antoniadis/Taylor (2.3–5),(5.14):

    |x|≤1/2, x²+y²−l²≥1, 0<l<y,
    integration d x d y d l.

Their relative S transformation is (x+iy)→−(x−iy)/(x²+y²−l²), l→l/(x²+y²−l²). Set v=sqrt(y²−l²), y=v cosh q, l=v sinh q. Then x+iv spans the genus-one fundamental domain F, q≥0 is invariant under the relative modular group, and d y d l=v d v d q. With det M and the scalar weight W, the entire integral reduces to

    ∫ dx dy dl W det M
     = 4π² ∫_F dx dv/v² ∫_0^∞ dq exp(−q) sinh² q.

The modular area is π/3. The q integral cut at Q is exactly

    e^Q/4 − 2/3 + e^(−Q)/2 − e^(−3Q)/12.

The zero-instanton candidate handle density thus has a positive power divergence π³ e^Q/3, and the finite part in this subtraction is −8π³/9. These are before the overall −3α'^2 stu/2, K, coupling, chiral orientation and topology normalization. **An isolated cutoff finite part is not the physical D6F4 coefficient.** In KPS variables the q→∞ limit at fixed x,v is the simultaneous large-T' open-channel degeneration, not a compact UV region. In an abelian theory the full low-energy SYM contribution decouples; the leading tropical piece may cancel only after other oriented topologies are combined. The expansion need not commute with the remaining degeneration integral. One must retain the common cutoff/propagator subtraction, including possible exact-form boundary contributions, before drawing a conclusion about the local coefficient.

Independent check of the scalar regularization: put r=y−l, z=y+l, A0=1−x², so z≥r and zr≥A0. Then W det M/(4π²), including Jacobian, is (z−r)²/(8 z³ r²). Cutting z≤Λ and integrating r from A0/z to z gives exactly

    (1/8)[ A0^−1 + (2 log A0−4 log z)/z² − A0/z⁴ ].

Its finite part after subtracting Λ/(8A0) is −2/(3 sqrt(A0)); integrating x from −1/2 to +1/2 gives −2π/9 before 4π², in agreement with the invariant q cutoff. This is a useful cross-check (two regulator families agree on this finite piece), not a proof all physical subtraction schemes coincide.

## 5. What remains

The puncture pairing and the modular scalar integral in the stated chiral representation are analytic, rather than numerical fits or modular conjecture input. The genuine compact handle contribution is generically nonzero at K stu; omission of the handle at U(1) is invalid. The physical normalization and relative sign between planar and handle pieces, faithful open supermoduli GSO lift (including any exact horizontal/vertical boundary terms), and common degeneration subtraction with the full planar answer remain to be matched. In particular the isolated handle power subtraction must not be promoted to the coefficient of the physical local Euler−1 D6F4 amplitude. The charge-one fractional correction and charge-two instanton calculation are untouched. Reproduce with python -B check_handle.py; exact checks cover all epsilon pairings, half-Hodge periods, symplectic basis transform, scalar modular factors and two analytic regulator primitives.
