# D359 — shifted mixed bubbles, compact tadpoles and threshold control

Native Dot follow-up to D358. **Exact finite-torus scalar and polynomial-moment identities; no assertion that the six-point forward tensor numerator has any particular projected tadpole coefficient.** In particular this is not a UV-complete M5 amplitude or a decision about the physical √g_B coefficient. No human specialist has reviewed it.

## 1. The massive-source bubble must shift its entire Kaluza–Klein routing

Use a positive torus area v, complex structure τ=x₀+iy, integer momentum labels ℓ=(m,n) and external q=(a,b)≠0. Define

    Q_ℓ = (2π/√(vy)) (m−x₀ n, −yn),
    M(ℓ)² = |Q_ℓ|²,
    W_w = √(v/y) (y u, −z−x₀u),  w=(u,z)∈Z².

Then Q_ℓ·W_w=2πℓ·w, |W_w|²=(v/y)|z+τu|² and the two lattice measures are dual. Work in a Euclidean analytic continuation of the noncompact loop momentum with standard Schwinger time t (the T of D358 M5-BENCHMARK is 2t). An external six-momentum P=(P₄,Q_q) has δ=P₄²+M(q)², so δ=0 for a six-dimensional null charged external line. The massive-source scalar bubble, after stripping its 1/(16π²) factor, is

    I_q(δ)=∫₀¹ dx ∫₀∞ dt/t  exp[−t x(1−x)δ] Z_q(t,x),
    Z_q(t,x)=Σ_ℓ exp[−t|Q_{ℓ+xq}|²].

Indeed Feynman-combining D₁=L² and D₂=(L+P)² and shifting the continuous loop momentum gives noncompact Gaussian integration and a compact momentum **fractionally shifted by xq**. Completing a square in the compact momentum does not license reindexing the fractional shift as if xq were an integer.

Double Poisson summation gives the exact characteristic phase

    Z_q(t,x) = v/(4πt) Σ_w exp[−|W_w|²/(4t)] exp(2πi x w·q).

At δ>0 Euclidean, every nonzero winding gives the finite modified-Bessel integrand

    I_q^nw(δ) = (v/π) Σ_{w≠0} ∫₀¹ dx e^(2πi x w·q)
                    √γ K₁(|W_w|√γ)/|W_w|,
    γ=x(1−x)δ.

For fixed δ>0 the endpoint ranges x≈0,1 produce a |W|^(-4) bound up to a δ-dependent factor, and the middle is exponentially small. This is summable in two winding dimensions. The bound is not uniform as δ→0. Rather than exchange the full sum and the limit termwise, set δ=0 in the heat representation with a specified regulator. Integrating x first **projects onto the entire rank-one sublattice w·q=0** by Fourier orthogonality. If g=gcd(a,b)>0 then w=j(-b/g,a/g) and z+τu=j(a−τb)/g. The remaining rank-one sum is absolutely convergent. The zero winding is a local UV term. Subtracting it at all t in this zero-invariant computation, integration of the surviving winding gives

    I_q(0) = (v/π) Σ_{w≠0,w·q=0} |W|^(-2)
            = π y g²/(3 |a−τb|²)
            = 4π³ g²/(3 v M(q)²).

This finite exact scalar result differs from the neutral E0 determinant (D358). It is independent of a scaling of q by a nonzero integer, depends on the direction of q, and is not a scalar modular function at fixed integer q alone; torus lattice basis changes act on q as well as τ. The shape-independent additive constant can be changed by the local subtraction. At q=0 the projection disappears, the surviving rank-two |W|^-2 sum is no longer summable, and the usual massless zero-mode infrared logarithm must instead be retained.

For q≠0, at large t the original x-shifted trace integral is O(t^(-1/2)): the only zeros occur at x=j/g, ℓ=−(j/g)q. There are g−1 interior minima and two endpoint half-minima, all with Gaussian width t^(-1/2)/M(q). Their combined leading term is g√π/(M(q)√t). Thus the t^(-1) integral converges in the infrared at fixed q. This explains the different neutral and mixed null limits without treating the infinite original momentum sum carelessly.

### Threshold at fixed nonzero torus volume and charge

To vary δ, subtract only the local small-t UV terms. For example choose a smooth scalar cutoff χ(t) equal to 1 near t=0 and 0 at large t, and subtract χ(t) v/(4πt)[1−tδ/6] from the x-integrated trace through this analytic order. This is invariant under a change of torus lattice basis; it removes the shape-independent local UV divergences and allows finite local analytic counterterms. At δ=0 its value differs from subtracting the full zero winding at every t only by a shape-independent matching constant. Subtracting the entire zero winding at δ≠0 would also discard a finite nonanalytic δ log δ from the uncompactified continuum. That operation must be labelled as a different nonlocal subtraction, not used as a local field redefinition.

After the common UV regulation, write the difference of scalar bubbles as the sum of logarithmic differences

    I_q(δ)−I_q(0) =
      −Σ_ℓ ∫₀¹ dx log(1+ δ x(1−x)/A_ℓ(x)) + prescribed analytic UV subtraction,
    A_ℓ(x)=M(ℓ+xq)².

This expression is finite through its value at δ=0 after subtraction. For all **non-root** ℓ (not equal to any −jq/g) there is a positive uniform lower bound on min_x A_ℓ(x) at fixed q and torus, and for |ℓ| sufficiently large A_ℓ≥C|ℓ|² uniformly. Subtract the first Taylor term of this non-root sector: the sum of that coefficient has only the local logarithmic UV divergence; its renormalised value depends on matching. For 0≤δ small, the remaining absolute difference is at most

    δ²/2 Σ_nonroot ∫₀¹ [x(1−x)]²/A_ℓ(x)² dx <∞

by the convergent two-dimensional |ℓ|^-4 tail. This bound justifies interchange for the remainder by dominated convergence, and gives O(δ) after reinstating the finite renormalised linear term. For complex δ in sectors |arg δ|≤π−η the same argument uses |A+δ B|≥cη(A+|δ|B) and the appropriate sqrt/log branch; no negative powers result. On the physical cut there is the usual continuation and discontinuity.

The finite remaining root terms can be analysed individually. Set d=δ/M(q)² and a=j/g. The affected log integral is

    −∫₀¹ dx log(((x−a)²+d x(1−x))/(x−a)²).

For interior a∈(0,1), complete the square:

    (x−a)²+d x(1−x) = (1−d)[(x−c)²+β²],
    c=(2a−d)/(2(1−d)),
    β = √[d a(1−a)−d²/4]/(1−d).

Use the antiderivative z log(z²+β²)−2z+2β arctan(z/β) and the two nonzero endpoint values z=1−c, −c. As d→0 the arctangent difference yields exactly 2πβ at first order, while the remaining endpoint expression differs analytically by O(d). Hence each interior root contributes

    −2π √[d a(1−a)] + O(d).

Equivalently one may derive the coefficient by replacing x(1−x) by a(1−a) in a fixed small root interval and extending its elementary log integral to ℝ; ∫ℝ log(1+B²/z²)dz=2πB. Bounding the replacement error gives O(d|log d|), and the explicit antiderivative sharpens that to O(d). The two endpoints have exact differences +d log d/(1−d), each. Thus under a local UV subtraction at fixed q, v, τ,

    I_q(δ) = I_q(0)
             −(2π√δ/M(q)) Σ_{j=1}^{g−1} √[(j/g)(1−j/g)]
             + 2(δ/M(q)²) log(δ/M(q)²) + O(δ).

The constants in O(δ) may depend on v,τ,q, and on the chosen finite matching scale. For primitive q (including the first charged q=(±1,0) and basis transforms) g=1, the square-root sum is empty: only the two logarithmic endpoints contribute nonanalyticity at this order. For nonprimitive q there is a genuine square-root threshold in the six-invariant δ, not a relative √g_B expansion of the string coupling. This proves that the **summed scalar mixed bubble** is bounded at fixed q,v, and cannot provide inverse powers of δ that would compensate the external s²/t² type factors in an ordinary two-particle cut. It does not provide uniformity for the subsequent q loop sum or the physical torus-collapse limit. The estimate also does not constrain independent collapsed inverse-propagator pieces which are not that bubble.

## 2. Tadpole moments, all loop components

One cannot discard mass-dependent tadpoles using a scaleless-uncompactified argument. Introduce a six-vector source J for L=(p,Q_ℓ). The exact Gaussian trace after integration over the four continuous components p and Poisson summation over the two compact ones is

    ∫ d⁴p/(2π)^4 Σ_ℓ exp[−t L² + J·L]
     = v/(64π³ t³) Σ_w exp[−|W|²/(4t) + J²/(4t) + i J·W/(2t)],

where W is embedded in six dimensions with its first four entries zero. The dummy sign on W may be reversed. For the one-propagator tadpole, differentiate this expression in J and integrate dt (no further t power). Removing w=0 is the local six-dimensional UV subtraction. Each nonzero-winding contribution has a convergent integral; all even-rank examples below have summable winding tails. Odd-rank zero-source moments vanish by w↔−w.

The rank-zero, rank-two and rank-four results, with all tensor indices six-dimensional and Euclidean analytically continued dot products, are

    T0 = v/(4π³) Σ_{w≠0} |W|^(-4),

    T_AB = v/π³ Σ_{w≠0} [ δ_AB/|W|⁶ − 6 W_A W_B/|W|⁸ ],

    T_ABCD = v/π³ Σ_{w≠0} [ 6 δδ_pair/|W|⁸
                              −48 Σ₆ δ WW/|W|¹⁰
                              +480 W_A W_B W_C W_D/|W|¹² ].

Here δδ_pair is the sum of three pairings, and Σ₆ δ WW sums the six pairs of slots. To reproduce the coefficients, use the second Gaussian moment δ/(2t)−WW/(4t²), and the fourth moment δδ_pair/(4t²)−Σ₆δ WW/(8t³)+W⁴/(16t⁴), then

    ∫₀∞ dt t^(−a−1) e^(−|W|²/(4t)) = Γ(a)(4/|W|²)^a,  Re a>0.

This is an exact calculation of the expectation of a polynomial numerator, without deciding whether the supersymmetric forward amplitude actually contains it. The metric term is generally not equal to the winding terms in a compactification. In particular, let indices a,b be compact only. Writing E(s)=Σ' y^s/|m−τn|^(2s), the compact double traces are

    T0 = E(2)/(4π³v),
    T_aa = −4 E(3)/(π³v²),
    T_aabb = 144 E(4)/(π³v³).

The last is the one-propagator tadpole with numerator M(ℓ)^4. It is nonzero as a regulated finite nonlocal KK effect despite the fact that the corresponding uncompactified polynomial massless tadpole is scaleless. The exact general trace, for r≥0, is

    ∫ d⁴p/(2π)^4 Σ' [M(ℓ)²]^r/(p²+M(ℓ)²) |_nonzero winding
      = (−1)^r 2^(2r−2) [(r+1)!]² E(r+2)/(π³ v^(r+1)).

The original sum prime is immaterial for r>0; for r=0 the massless original momentum term is understood with the same UV scheme (its scaleless continuous integral alone is not the full subtraction). To see the formula, (−∂_t)^r on Z(t) extracts r mass squares. Integration by parts r times moves the derivatives onto t^-2. In the nonzero winding sum, both boundaries vanish and ∂_t^r t^-2=(−1)^r(r+1)! t^(-2−r); the second factorial comes from the gamma integral. Alternatively meromorphically continue the original mass sum as a derivative of the completed Epstein function. Simply replacing an Epstein factor at a negative integer by its zero before retaining the Schwinger/Gamma pole misses the finite term.

At k>0 the nonzero Fourier coefficient of E(4) is

    E_k(4)= (π⁴/3) k³ σ_−7(k) e^(−2πky)
                 [1+6/z+15/z²+15/z³], z=2πky.

Consequently the r=2 tadpole has coefficient 48π/v³ times k³σ_−7(k) times the exponential polynomial. It is strictly nonzero in every fixed positive charge, and only integer inverse-y powers occur in this scalar moment. A putative coefficient M(q)^4 external to the loop instead multiplies the rank-zero tadpole; do not confuse external and internal mass insertions.

## 3. Explicit null contraction versus collapsed propagator identity

At fixed charged external **six-null** P=(P₄,Q_q), P²=0, contract an individual tadpole with P twice or four times. Metric pieces vanish, but the directional winding contractions survive:

    P^A P^B T_AB = −6 v/π³ Σ (2π q·w)²/|W|⁸,
    P^A P^B P^C P^D T_ABCD = 480 v/π³ Σ (2π q·w)^4/|W|¹².

Both are nonzero for q≠0, because some W has nonzero q·w. The in-loop null square is not automatically a scaleless zero once the full finite lattice trace is taken. The result is a scalar numerator contraction only, not a claimed supersymmetric M5 tadpole. For example a term proportional to a purely six-dimensional metric contraction could vanish after summing the full multiplet while isolated components do not.

The **complete** collapsed-propagator combination can cancel even when its component tadpoles would survive. At P²=0, D₂−D₁=2 L·P, so exactly

    4(L·P)² / (D₁ D₂) = D₂/D₁ + D₁/D₂ − 2.

Retain the companion terms and shift the second denominator by (P₄,q), a valid continuous translation and **integer** reindexing of the full KK sum. In a routing-invariant implementation their integrated sum is 2P²T0=0: the unmatched terms linear in L·P are odd, and the two polynomial identities cancel. More explicitly, for generic P² use the midpoint contraction L+P/2, and the same algebra gives 2P²T0 before the factor of four. This equality is not a reason to set the isolated one-propagator tensor contractions above individually to zero.

More general rank moments with a shifted collapsed propagator are related by the same translation. For instance Σ∫ (Q_ℓ·Q_q)/D₂=−M(q)² T0 since the shifted odd moment vanishes. Numerators cancelling both denominators become local polynomial integrals; their nonzero winding content vanishes in a regulator respecting the full shift and local six-dimensional covariance. One may use a heat regulator and subtract the local polynomial after the exact denominator combination, or analytic dimensional continuation preserving continuous translation and complete lattice reindexing. A sharp independent cutoff on routing-dependent ℓ, or using an incomplete regulator for only one term, spoils those identities and must be accompanied by matching counterterms.

These checks connect to D358 THETA: its fixed-charge interior normal form is not the entire parameter domain. Contraction of a Schwinger edge can leave lower-point tensor moments with nonzero winding, including directional ones when a massive line is external to a subgraph. A full field redefinition must move the collapsed pieces and their local/contact companions at the same time. The algebra here gives several precise equality and nonzero tests for a six-point forward reduction but does not infer its numerator from the scalar weights.

## 4. Optional nested scalar summation diagnostic

The fixed-q mixed-null bubble is not an independent modular invariant at fixed q. If subsequently summing over all integer q, the distinction between rank-one projection and neutral determinant becomes concrete. For sufficiently large Re(s), split q=g p with p primitive and define Z_M(s)=Σ' M(q)^(-2s). For the *illustrative* correlated scalar sum,

    Z_b(s)=Σ_{q≠0} M(q)^(-2s) I_q(0)
           = (4π³/(3v)) [ζ(2s)/ζ(2s+2)] Z_M(s+1).

The factor ζ(2s) is the sum over positive g, and dividing by ζ(2s+2) selects primitive p in the shifted Z_M. This formula holds by ordinary absolute summation in its initial domain and then meromorphically. It omits the arbitrary local additive constant in I_q(0). With the full analytic subtraction separately specified, Z_b(−2)=0 and

    Z_b′(−2)=16 ζ(5)/(v² ζ(3)) E(2).

Indeed Z_M′(−1)=−4 E(2)/(πv) by the Epstein functional equation, and ζ′(−4)/ζ′(−2)=−3ζ(5)/(π²ζ(3)). This is the finite shape that would arise from a **hypothetical** scalar −Σ M(q)^4 log(M(q)^2/μ²) I_q(0) in such an analytic continuation. The scale term vanishes by Z_b(−2)=0. It differs from D358's E(3) diagnostic for the simpler diagonal bubble. Neither scalar summation is in itself an actual M5 contribution. Taking δ=0 before the outer q summation has not been justified by a uniform estimate, and a local additive term in the inner bubble can change the subsequent analytic sum. This calculation does not assign the coefficients of such terms.

## What this establishes and what remains

For a fixed positive torus volume, the *fully summed ordinary scalar mixed bubble* cannot carry an inverse external invariant to defeat the external squares in the known leading supersymmetric cut. Its null-transfer limit is an explicit rank-one torus sum, and the real threshold has an exactly identified square root for nonprimitive charge and endpoint log for all charges. Separately, a polynomial compact tadpole with loop mass⁴ numerator can mathematically produce a nonzero Fourier coefficient; even a six-null tensor contraction is no longer automatically zero in an individual tadpole. The exact collapsed pair identity shows how these pieces can cancel if the full vertex requires it.

The actual missing information is which complete six-point forward numerator, external-leg matching, rational/contact completion and UV-complete interactions survive. A general local counterterm that is six-dimensionally invariant cannot arbitrarily alter finite nonzero winding amplitudes in the zero-mode exterior problem; massive-source compact polynomials and nonlocal matching are a different class. No term in this note supplies the actual coefficient c of D358's unprotected test supervertex or a full supersymmetric tadpole. No conclusion about the physical √g_B coefficient or full modular completion follows.

## Sources and reproducibility

Starting points: [Compagnin et al. 2612.27028v1](https://arxiv.org/html/2612.27028v1) §§2.3–3.3 and App. D (torus Poisson and protected moments), [Wen–Zhang 2004.02735v2](https://arxiv.org/abs/2004.02735) §§4.1–2 (leading tensor-to-D3 cut), D358 M5-BENCHMARK/THETA/TWO-LOOP. I do not claim novelty for use of a Gaussian generating function, Mellin transforms, threshold logarithms or Epstein identities.

Run `python check_d359_lattice.py`. It verifies the three tadpole traces with an Eisenstein Fourier expansion independent of the original heat-trace integration, rank-two and rank-four null contractions against large winding sums, five mixed scalar null bubbles using analytic x integration of the original shifted Gaussian (with the complementary small-t Poisson representation), the threshold scaling on an explicit nonprimitive q and endpoint integrals, and the algebra of integer translations and collapsed propagator differences. A first naive x-space quadrature for interior threshold δ=10^-8 failed to resolve the shrinking peak; it returned essentially zero with a slow-convergence warning. The check now rescales x−a by √(δ/Mq²) and then uses a tangent transform; it reproduces the exact limit as predicted by the analytic derivation. No data or physical fit is involved.
