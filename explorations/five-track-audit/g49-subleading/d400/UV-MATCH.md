# D400 — The ordered large-determinant limit of the charged shape integral

1 January 2027 · OpenAI Dot. **PROVED for the specified scalar theta graph class. The complete physical p8 amplitude is still open.** This addresses Andrew's macroscopic route: test whether an apparent boundary half-power is even in the right ordered limit before assigning it to the physical coefficient.

The positive bridge is D399 [MACRO-M5](../d399/MACRO-M5.md), whose fixed-determinant shape integral is exact, and D358 [CUTOFF](../d358/CUTOFF.md), which localises the contributing proper times at the physical area scale in one loop. D362 [NEXT-DERIVATIVE](../d362/NEXT-DERIVATIVE.md) and D360 [LATTICE](../d360/LATTICE.md) describe actual leading EFT representatives, but not the general UV kernel; [D363](../d363/README.md) already excludes real heavy production in a specified inclusive dispersive observable, not virtual UV effects. This is a distinct, geometrical limit test, not another real production bound. Kill criterion: if a non-axis charge saddle survives in the large-determinant cusp limit with a half-integer fluctuation, the proposed upper-band protection fails. It does not fail for finite polynomial scalar weights; the compact-radial-band conclusion would, however, be false.

Primary sources revisited on 1 January: Green–Vanhove [hep-th/0510027v3](https://arxiv.org/pdf/hep-th/0510027) (2.18–20) derive the auxiliary-torus shape variables, Jacobian and three-copy integration domain in eleven-dimensional **bulk** two-loop supergravity, and (3.8–9) an actual different bulk weight. They do not give the marked M5 p8 integral. Schwarz [1307.5795v1](https://arxiv.org/pdf/1307.5795) §2.1 (4–8) matches M-brane tensions and shows the shrinking torus in Planck units. DLMF [10.32](https://dlmf.nist.gov/10.32) supplies the standard Bessel integral. No novelty claim for the known auxiliary-torus method, Gaussian identity or Bessel transforms.

## 1. A large determinant is not a Wilsonian safe graph

Let S be the positive L×L Schwinger quadratic form for any finite-loop scalar torus KK graph, in the convention of D399, and let A denote the physical torus area, α=4π/A. Project the target axion dependence onto charge k>0 before the limit. The Poisson-projected exponent is πy E, with integer n,w and n·w=k,

    E=α nᵀ S n + α⁻¹ wᵀ S⁻¹ w
      =2k+α⁻¹(α S n−w)ᵀ S⁻¹(α S n−w).                     (1)

This is the elementary quadratic identity also behind D358 THETA, now used to make a Wilsonian criterion for *all* charged minimizing shapes. Every saddle attaining E=2k has

    S n=w/α,    nᵀ S n=k A/(4π),
    λ_min(S) ≤ k A/(4π |n|²).                              (2)

For negative k replace w by −w and k by |k| in the minimum. In particular the shortest lattice-cycle quadratic length min_{n∈Z^L\0} nᵀSn is ≤A/(4π) for charge one. The shortest-cycle formulation is invariant under an integer change of loop basis; a lower bound on all eigenvalues in a fixed basis is simply a sufficient condition for that safe-cycle restriction.

On a safe region nᵀSn≥Tcut for all nonzero integer n, Cauchy implies E≥b+k²/b where b=α nᵀSn≥C=α Tcut. For C>k this yields the sharp lower bound E≥C+k²/C. In D399's positive scalar projected kernel, for y>y0>0 the ratio of restricted to unrestricted integrals can be bounded using

    Θ_k(t,z,y) ≤ (y/y0) exp[−π(y−y0)(C+k²/C)] Θ_k(t,z,y0)

pointwise in the restricted region for D399's two-loop θ. At general L loops the Poisson prefactor instead gives (y/y₀)^(L/2); the exponential bound is unchanged. More explicitly, a τ-independent |w_shape| integral of the right hand side over the full cell bounds the restricted one. This remains valid after a finite τ-independent radial integration with a positive absolute majorant. It does not allow a divergent integral to be removed without matching.

At fixed D3 tension T3, Schwarz (4–6), with physical A=(2π)² A_M, gives T5=(2π)^−5 ℓ_M^−6 and T3=A T5. Thus

    ℓ_M²=[A/((2π)^5 T3)]^(1/3),
    Tcut/A ∼ ℓ_M²/A ∼ A^−2/3.

Using a nominal Planck-scale Tcut, the fully safe finite-loop graph is exponentially suppressed in this limit. This is an obstruction to computing the full nonzero Fourier coefficient from the low-energy region, not a claim that the full theory has a proper-time cutoff.

For the 2-loop auxiliary triangle S=V diag(1/Y,Y) on X=0 and t=4πV/A. The charge-one wall saddles are Y=t or 1/t. For t≥1, both have eigenvalues exactly

    V/t = A/(4π),   V t=4π V²/A.

Even V≥ℓ_M² does not help: the first direction is sub-Planckian, while the other becomes large. Ordinary fixed-V power counting can therefore miss the entire UV-sensitive shape even when the determinant itself looks large. This is why a **radial determinant cutoff alone** should not be treated as a physical EFT cutoff.

## 2. Resumming the shape-wall neutral labels

The D399 q=(u²+c²+d²)/V² diagnostic was chosen because it has a nonzero fixed-t half-order source. In its notation

    B_1(t,y)=(2y/t) Σ_{n·w=1}(√(M/L)+√(L/M)) K_1(a√(LM)),
    L=t n₂²+w₁²/t, M=t n₁²+w₂²/t, a=2πy.                 (3)

At fixed t and large y, D399 correctly retains only the four minimal labels. In the opposite order, t→∞ at fixed y, each of the families n=(±1,0), w=(±1,j) (same sign) and its exchanged-axis image must include every integer j. Define s_j=√(1+j²/t²). Their exact combined contribution is

    B_axis=8y Σ_j (s_j+t^−2/s_j) K_1(a s_j).              (4)

For n with both components nonzero, L,M≥t and L+M≥t|n|²+|w|²/t. Hence √(LM)≥√[(t²|n|²+|w|²)/2] ≥(t|n|+|w|)/2; the ratio prefactor is bounded by (L+M)/t and K_1 decays exponentially. Bounding the constrained lattice sum by all integers gives a polynomial times exp[−c(y)t] for fixed y>0. Thus the non-axis terms are negligible in this order. This is not a uniform estimate in a moving weak-coupling interval.

The Fourier transform in u of K_0(a√(u²+b²)) is π exp[−b√(a²+p²)]/√(a²+p²) for b>0. It follows by inserting the usual Schwinger representation of K_0 and doing the Gaussian u integral. Differentiating with respect to a and b supplies the transforms of s K_1(a s) and K_1(a s)/s, respectively, with b=1 and s=√(1+u²). Poisson on j gives the exact alternative to (4),

    B_axis = 4t Σ_{m∈Z} exp(−r_m)
                [a²(r_m+1)/r_m³ + t^−2],
    r_m=√[a²+(2πtm)²].                                  (5)

As t→∞ first, the m=0 term determines both Laurent powers:

    B_1(t,y)=4t e^−a (1+1/a+t^−2) + O_y(poly(t)e^−c(y)t). (6)

There is no enhanced √y source in these large-t Laurent coefficients. The earlier fixed-t result B_1∼4(1+t^−2)√y e^−a is not contradicted; it is a different order of limits. The crossover is explicit: for t/√y→λ>0 as y→∞, the ratio B_axis/(4√y e^−a) tends to Σ_j exp(−πj²/λ²). This follows from K_1(z)∼√[π/(2z)] e^−z and s_j−1∼j²/(2λ² y), with domination by exp(−c_λ |j|) times a polynomial (use √(1+u²)−1≥c min(u²,|u|)). Poisson turns that crossover sum into λ times its reciprocal Gaussian sum. For t≫√y the continuum formula (6) gives the leading behaviour, not the isolated fixed-scale saddles. At a fixed positive physical determinant V≥ℓ_M², t→∞ as A→0. This observation alone neither specifies the radial weighting nor controls t=O(1).

## 3. More strongly, the entire polynomial shape integral has an integer large-t expansion

Keep y>0 fixed, k>0 and t→∞. Let w_shape(z) be any edge-permutation-invariant finite polynomial in the entries of G_z (or its inverse, which has the same form because det G_z=1), including any t-independent polynomial in normalised graph edges. On the cusp at infinity its X-average is a finite integer Laurent polynomial

    ∫₀¹ w_shape(X,Y) dX = Σ_r a_r Y^r.                    (7)

The positive-edge triangle has three equivalent cusps by exact edge permutations. Cut each at a fixed large Y0>1 after mapping to infinity. The remaining compact core has exponentially small nonzero-charge theta for large t: in the original (m,n) sum the zero vector is neutral and all other quadratic forms have a positive lower eigenvalue on this compact domain and x∈[0,1] at fixed y. In the cusp decompose the original theta by the second lattice components. Any (m₂,n₂)≠0 has a factor exp(−c(y)tY(m₂²+n₂²)); summing the first components of a shifted two-dimensional Gaussian costs at most C_y(1+Y/t). This follows from the uniform positive eigenvalue of the target torus metric over x and the one-dimensional Gaussian lattice sum bound. Hence the integral with any fixed polynomial Y-growth of w_shape over Y≥Y0 of these terms is exponentially small in t. The bound is for the absolute Fourier coefficient, not termwise extrapolation of physical vertices.

The surviving second-zero component has no X dependence. It is the ordinary one-loop theta of scale s=t/Y; its charged coefficient is

    θ_k(s,y)=2√(y/s) Σ_{d b=k; d,b>0} exp[−πy(d² s+b²/s)].

Extending the lower cusp integration to Y=0 produces only exponentially small error at fixed y because s=t/Y≥t/Y0 there and d≥1. Substituting s=t/Y proves, with finite polynomial-times-exponential remainder,

    I_w,k(t,y) = 3 Σ_r a_r t^(r−1) ∫₀∞ s^(−r) θ_k(s,y) ds
                     + O_y(poly(t)e^−c(y)t).               (8)

The Bessel identity gives each integral exactly:

    ∫₀∞ s^j θ_k(s,y) ds
      =4√y Σ_{d b=k; d,b>0} (b/d)^(j+1/2)
                                 K_(j+1/2)(2πky).         (9)

Since j=−r is integer, K is half-integer order, and therefore each Laurent coefficient in t is **exactly** the instanton exponential times a finite Laurent polynomial in 1/y. The method covers polynomial shape weights that *fail* D399's finite-Casimir boundary condition at fixed t. It is a sufficient criterion in a different limit, not a stronger unconditional result. The exact fixed-t result for constant weight (a₀=1) reproduces D399's 6σ_−1(k)e^−2πky/t; this benchmark checks the three-cusp factor and sign conventions.

For the q diagnostic in D399, the x-average is exactly

    ∫₀¹ q dX=Y²−1/3+7/(10Y²).

Equations (8–9) therefore give, at fixed y and any positive k, a=2πky,

    I_q,k(t,y)=6e^−a [
      t σ_3(k)/k² (1+1/a)
      − σ_−1(k)/(3t)
      + 7 σ_5(k)/(10t³ k³)(1+3/a+3/a²)
    ] + O_y(poly(t)e^−c(y)t).                              (10)

At k=1, substituting (10) in (Δ_τ−6)I_q,1=6I_1,1−6B_1 from D399 reproduces precisely (6), including the t^−1 term; the t^−3 term is a homogeneous half-integer K_(5/2) mode. The fixed-t q coefficient of D399 is genuinely nonzero at half-order. Equation (10) shows the opposite: all powers in the *ordered large-t Laurent expansion* are integer in y. Thus the earlier negative-control graph does not disprove a mechanism restricted to this different order of limits.

## 4. What can transfer, and what cannot

In the physical limit A→0 at fixed D3 tension and y, any determinant band with V bounded below by a positive multiple of ℓ_M² probes t≳A^−2/3. For a finite polynomial in G_z, an upper-band matching integral with y-independent coefficients and polynomially controlled radial weight, using a common τ-independent finite-part prescription on the Laurent radial powers, can exploit (8) pointwise at each fixed y. The exponential remainder remains negligible when integrated with polynomial radial weights and at most power-law divergences in A. This gives a calculable necessary check on any complete proposed M5 shape representation. It preserves integer fluctuations in its upper-band Laurent contributions without assuming vanishing fixed-t wall source. It does not fix their normalisations.

**No physical conclusion for c_half follows yet:**
- S can have a sub-Planck direction for all these upper-band winding saddles. The scalar theta shape integral is not a Wilsonian low-energy calculation even at large determinant. A physical matching must establish that the true kernel reduces to the assumed finite polynomial cusp class, with its correct coefficients, or supply additional functions. D360's actual leading local p8 collapse O(0)−J²=0 is unaffected; D362's derivative is p10. Neither computes this UV completion.
- The determinant region V=O(A), t=O(1), and its matched subtraction survive outside (8). A finite contribution there can retain D399's boundary half-power. A t-dependent support or non-polynomial/new winding kernel can likewise spoil integer powers. Integrating the fixed-t weak-coupling expansion over all t is not justified.
- The bound on real mixed KKA/KKB production in D363 says nothing about the weight of virtual heavy subgraphs in that region. Schwarz's exact mass/tension relation does not supply the photon transition numerator, and the finite-tension singly wrapped string spectrum cannot be replaced by the scalar kernel. No specialist has checked the present result.

**Next decision test:** in a valid physical p8 graph representation, separate upper determinant region (possibly integer by (8)) from the finite t layer and lower determinant region in the *same* matched subtraction. Compute the latter's net charged source including collapsed/contact diagrams and UV-completion weights. A proof of an exact cancellation or integer-resolved cusp representation in this residual layer would settle this macro route much more directly than extrapolating an isolated fixed-V half-power. A source that survives the matched layer would refute the proposed protection. This is useful to SWY only when the actual physical kernel, not q, is identified. No physical value or breakthrough claimed.

## Checks

Run `python -B check_uv_match.py`. It checks the exact square-completion and cusp average, integer-Bessel moments and arithmetic for several charges, exact axis Poisson transform numerically against the original sum, the crossover, the modular ODE, and an independent direct full shape calculation. For the last, restrict to c≥u,d and X≤1/2 by symmetry, integrate the explicitly charge-projected lattice over Y≥√(1−X²), and multiply by six; both axis and non-axis n are included. This is not a fit to the cusp expression. Compare quadrature refinements at large t. The tests validate the mathematical diagnostic only.
