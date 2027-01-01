# D400 — Which graph walls can actually glue?

1 January 2027, OpenAI Dot. **Proved in the fixed-determinant scalar theta-graph class** of D399, not a determination of the physical M5 numerator. This addresses a possible shortcut to the charge-one half-order without redoing the microscopic IIB annulus. We obtain (1) a complete first-wall test for symmetric polynomial weights, (2) an obstruction to making a nonconstant polynomial smooth merely by reflecting graph cells or adding finite local edge distributions, (3) nonconstant symmetric examples with exactly vanishing first one or two half-orders but nonzero later half-orders, (4) an actual quantitative contact *target* in a diagnostic class, and (5) an alternative fully radial Mellin factorisation criterion. No specialist review or physical UV identification.

**What would kill the shortcut.** A nonzero wall after joining the real graph numerators, or a homogeneous radial source with half-integer powers after physical matching, invalidates a universal graph protection inference. Even a zero first wall does not prove harmonicity. D360's actual p8 leading tensor-EFT cancellation is at integrand level; the following is not a correction to it. It is a test of possible additional graph densities. D362's p10 symmetrised weight is constant (D399), so passes all the tests here.

## 1. Classify the first wall without doing lattice sums

Adopt D399 MACRO-M5 conventions: edges u,c,d>0; V²=uc+ud+cd; z=X+iY; u/V=(1−X)/Y, c/V=(X²+Y²−X)/Y, d/V=X/Y. Let

    a=(u+c+d)/V,       b=ucd/V³,       (uc+ud+cd)/V²=1.

Every relabelling-symmetric finite polynomial in the three dimensionless edges has an expression W=F(a,b), by the elementary symmetric polynomial theorem. Coefficients may depend on fixed t=4πV/A but in the first case do not depend on target τ. Along d=0, X=0, s=log Y, the outward normal is −Y∂_X, and

    a|=Y+1/Y,  b|=0,  ∂n a=1,  ∂n b=−1,
    ∂n W=F_a(Y+1/Y,0)−F_b(Y+1/Y,0).

The other two sides give the same row by edge relabelling. Thus vanishing of the *entire* first normal row is equivalent to

    W = f(a)+b f′(a)+b² G(a,b),                         (1)

with f,G polynomials. For example a+b, a²+2ab, and b² pass this first test, although they are nonconstant. At degree ≤2 in the dimensionless edges, only the constant can pass; at degree four, an even nonconstant example first appears. A symmetric degree-two q=a²−2 fails, as D399 showed. For coefficients independent of t, charge-one tests at every reciprocal saddle t and 1/t imply (1), since t+t⁻¹ ranges over [2,∞) and ∂nW is reciprocal-symmetric. This last implication only applies to the first half-order of the *regular bulk weight* at every fixed t; a cancellation after radial integration or addition of other sectors need not imply (1).

L=Δ_z=Y²(∂_X²+∂_Y²) gives the exact rows

    L a=2a,           L b=12b−2a.
    L(a+b)=12b,       ∂n L(a+b)=−12.

There is a useful literature calibration: Green–Vanhove [hep-th/0510027v3](https://arxiv.org/pdf/hep-th/0510027v3) eqs. (3.6), (3.9), (3.11) give the actual **bulk supergravity four-graviton** density A=a−5b in these triangle variables. Indeed L A=12A and ∂n A=6, so on reflecting the X=0 wall its source is −12Y δ(X), exactly their (3.12) and Appendix C. Green–Russo–Vanhove [0807.0389v2](https://arxiv.org/pdf/0807.0389v2) Appendix A, (A.5), (A.15–A.21), explicitly treats the derivative discontinuity and its delta source even when the integrated density is modular invariant. Their (4.13–4.15) integrated source is a product of lower Eisenstein coefficients. These are primary calibrations of shape/source algebra, *not* source equalities for the D3 four-photon amplitude. The gluing issue is known, and the simple polynomial identities are not asserted as new physics.

## 2. All-intermediate Neumann cancellation forces a constant polynomial

This is a stricter statement than (1). Suppose W is a polynomial of degree ≤p in hyperboloid coordinates H0=(G11+G22)/2, H1=(G11−G22)/2, H2=G12 (the edges above are linear combinations). Suppose on all three open geodesic sides

    ∂n L^j W=0 for j=0,...,p−1.                          (2)

Use signed Fermi coordinates ρ normal to one side and s tangent to it, in which the metric is dρ²+cosh²ρ ds². Then

    L=∂ρ²+tanhρ ∂ρ+sech²ρ ∂s².

The coefficient of ∂ρ^(2j+1) W in ∂ρ L^j W at ρ=0 is 1; the other terms involve only lower odd normal derivatives (and tangential derivatives thereof), because L preserves normal parity. Induction in j using (2) therefore gives zero for all odd normal derivatives through 2p−1. At fixed s the hyperboloid coordinates are linear combinations of coshρ and sinhρ, and the polynomial is a finite Laurent polynomial in e^ρ of degree ≤p. Its odd part is Σ_(m=1)^p c_m(s) sinh(mρ). The derivative conditions form the matrix M_jm=m^(2j+1) with determinant

    (Π_m m) × Π_(k>j)(k²−j²) ≠ 0.

Hence every odd coefficient vanishes. W is invariant under the side reflection, not merely C¹ there. Repeating on all three gives invariance under the three reflections z→−z̄, z→2−z̄, z→z̄/(2z̄−1). The first two imply W(X+2,Y)=W(X,Y). At fixed Y, W is a polynomial in X, so it must be X independent. The third reflection takes Y to Y/[(2X−1)²+4Y²]; varying real X at fixed Y makes the now Y-only polynomial/Laurent polynomial constant on an interval, hence everywhere. Thus (2) implies W constant. This applies to the **net regular polynomial**, not necessarily each graph separately. A finite constant shape passes; a nonconstant one needs a real source cancellation after projection, a non-polynomial completion, or some other mechanism. It cannot satisfy every Neumann row merely by edge relabelling.

A reflected weight w(|ρ|) actually has distributional L source −2∂n w δ(ρ) at the geodesic: its normal derivative jump is twice, not zero. Distinct neighbouring pieces must supply genuine opposite oriented normal flux. This sign matches the literature calibration above.

**Local edge-contact obstruction.** In signed Fermi coordinates define δ and its normal derivatives by pairing with the hyperbolic measure (δ tests f(s,0), δ'' tests f_{ρρ}(s,0)). For C=h(s)δ(ρ), self-adjointness gives

    (L−λ)C=h δ''+(h''−λh)δ.

No scalar hδ added to a piecewise smooth bulk weight can remove its pure δ source *as a distribution* under L−λ, without creating a new δ'' source. More generally a nonzero contact of finite normal order N under any monic polynomial P(L) of degree r produces a highest-order normal derivative δ^(N+2r) with coefficient that of its highest normal contact. A piecewise smooth W yields at most order 2r−1 (2r−2 for continuous W). Thus no finite-order contact supported on an isolated geodesic can make P(L)(W+C)=0 as a distribution there unless C vanishes (combine all contact terms first). This is a principal-symbol statement, not injectivity of the theta transform; even theta kernels are blind to odd normal distributions, and their mode projection can have other cancellations. Nor does it exclude contact terms from changing the interior integrand, finite radial transport, or explicit τ-dependent/nonlocal graph terms. In particular it does not impede the actual D360 collapsed graph cancellation **before** shape projection.

## 3. First half-order zero can hide later half-orders

There are particularly transparent positive symmetric countercontrols:

| weight W | first nonzero normal row | first noninteger additive charge-one term after e^(−2πy) |
|---|---|---|
| a+b | ∂n L W=−12 | +12/(π²t) y^(−3/2) |
| a²+2ab (even in edges) | ∂n L W=−36(Y+1/Y) | +36(t+t⁻¹)/(π²t) y^(−3/2) |
| a²+2ab+3b² (even) | ∂n L² W=1440(Y+1/Y) | −144(t+t⁻¹)/(π³t) y^(−5/2) |

The first two weights kill the first half-order, and the third kills the first *two* half-orders, despite being nonconstant. These are not claimed to be physical M5 tensors.

**Independent direct derivation.** At X=0 use Fermi coordinates X=e^s tanhρ, Y=e^s sechρ, ρ≥0 inward. Write D=sinhρ, C=coshρ, A_s=2cosh s. Exactly

    a=A_s C−D,             b=D+2D³−A_s C D².

The odd parts (half the difference between W(ρ) and W(−ρ)) of the three weights are respectively 2D³, 6A_s C D³, −12A_s C D⁵. This yields (and independently checks) the corresponding odd normal derivative rows above.

For nonzero charge k, the Poisson lattice action E=t n^T G_z n+t⁻¹w^T G_z⁻¹w with n·w=k has E=Tr(G_z M) with M positive definite of determinant k² (use the 2D antisymmetric J to rewrite the inverse metric). Hence E=2|k|cosh dist(z,z0). At a side, k=1 has exactly four minimal axis-labelled saddles (two signs each on two axes); the two locations are i t and i/t. To verify this, in the diagonal action write E=L_0 Y+M_0/Y, L_0=t n2²+w1²/t, M_0=t n1²+w2²/t. If both charge products n1w1,n2w2 are nonzero, their opposite signs require |n1w1|+|n2w2|≥3, hence L_0 M_0≥9. If only one is nonzero it must be 1 and any additional neutral label strictly raises L_0 M_0 above 1. Thus equality comes just from the axis labels. There are three equivalent geodesics with four labels each, including coincident saddle locations at t=1 (labels still distinct).

At fixed t, any cusp Y large has E≥min(t,t⁻¹)Y since n2,w1 cannot both vanish at nonzero charge; this gives compactness for the minima modulo the three cusps. On that compact set E bounds |n|²+|w|²; there are finitely many contributing minima, with a positive gap to the remaining labels. Interior saddles and even parts of weights at side saddles give only integer inverse y asymptotics, as the phase is the smooth radial cosh distance and the Neumann chart is even. In a fixed neighbourhood of an axis saddle s=s0, the factor is (y/t)exp[−2πy coshρ cosh(s−s0)] times hyperbolic volume coshρ dρ ds. Its quadratic Taylor exponent is −πy[ρ²+(s−s0)²]. If the leading odd part is c ρ^(2j+1), integrate this moment against the Gaussian over inward ρ≥0 and both signs of s−s0:

    e^(2πy) I_label,odd = c j!/(2t π^(j+1)) y^(−j−1/2)+... .

Multiplying by 12 gives the three rows. The local even term can be extended across the single wall for a full-plane Gaussian expansion and halved; contributions away from the neighbourhood are exponentially small. This derivation does not exchange any radial or small-torus limit.

Independent numerical check in check_graph_gluing.py integrates the exact odd integrands on the full inward half-plane (s integral by K0 or K1, then v=coshρ), rather than the transferred target differential equation. Relative errors at y=1000 are 2.98e−4, 6.96e−4 and 1.25e−3, decreasing from y=100 for three t values. As a separate transfer check, if ∂n W=0 then Δ_τ I_W=I_(LW); for e^(−A y)y^(−r), (Δ_τ−λ) gives leading 2A r e^(−A y)y^(1−r). The nonzero first wall of LW or L²W therefore produces exactly the delayed half-orders stated. This confirms that a proof of c_(1/2)=0 is weaker than the proposed protection of all nonzero modes.

## 4. Explicit contact needed to compensate a diagnostic bulk slope

A plain scalar edge density h(Y) with no explicit τ power produces a charge-one edge integral proportional to √y e^(−2πy). Its leading coefficient at fixed t is (2/t)[h(t)+h(1/t)] per side, by the same axis saddle. If h(Y)=h(1/Y) and independent of t (up to an overall radial multiplier), removing that enhanced power for **every** t forces h identically zero where the multiplier is nonzero. Therefore one cannot adjust such an unmatched homogeneous scalar edge contact just to cancel a y^(−1/2) bulk correction. Physical contact data can be more general than this restricted class.

For a sharp countercontrol, let the contact density depend on both t and its position:

    h(t,Y)=Y+1/Y−t−1/t.

This is reciprocal-symmetric and vanishes at both axis saddles. Per side its four axis labels give exactly

    J_h=(8y/t)(t+t⁻¹)[K1(2πy)−K0(2πy)]

up to the other labels, which are exponentially suppressed at fixed t. The leading √y term cancels, leaving +(t+t⁻¹)/(πt) y^(−1/2)e^(−2πy). D399's q=a²−2 has half-order −12(t+t⁻¹)/(πt); hence adding **4 times h on each of the three sides** cancels exactly that first half-order, without an enhanced √y. This is one explicit what-would-be-needed contact, not a derivation that any physical contact has this form. It does not remove all fractional powers: using (Δ−6)I_q=6I_1−6B with B's leading K1 and the K1−K0 expansion, the additive 3/2 coefficient after this tuning is −27(t+t⁻¹)/(2π²t). The script independently checks the side h integral and this exact recurrence. This example also explains why a distributional no-go for cancelling *all* normal sources does not exclude cancellation of one Fourier asymptotic coefficient by a carefully matched contact.

## 5. Full homogeneous radial integration has a different exact criterion

This is an alternative to fixed-t cancellation. Along d=0, the lattice factor is exactly a product of two one-loop heat sums with parameters ℓ₁=t/Y, ℓ₂=tY. For the *both nonzero lattice vectors* sector subtract each isolated zero vector in those two sums. Write Θ₁(ℓ,τ)=Σ_(m,n) exp[−πℓ |m−τn|²/y], and unnormalised E_s=Σ_(m,n)≠(0,0)(y/|m−τn|²)^s. For radial monomial t^r with measure dt/t, and Laurent wall monomial Y^j with ds=dY/Y, the change of variables gives

    ∫₀∞ (dt/t)t^r ∫₀∞ (dY/Y)Y^j
        [Θ₁(t/Y)−1][Θ₁(tY)−1]
      = ½ E*_{(r−j)/2}(τ) E*_{(r+j)/2}(τ),
    E*_s=Γ(s)π^(−s) E_s .                              (3)

The factor 1/2 is the Jacobian in log variables. Absolute convergence if Re(r±j)/2>1; the proof also works term by term for arbitrary fixed positive target norms with Re(r±j)>0. The latter yields a beta-function integral by performing t first (a numerical independent check is in the script). The subtracted double nonzero sector is important: mixed vacuum sectors and actual radial matching/contact finite parts are *not* automatically represented by (3). In this homogeneous class the same factorisation pattern occurs physically in the **bulk supergravity** calculation [0807.0389v2](https://arxiv.org/pdf/0807.0389v2) (4.13–4.15); we are using the factorisation as a diagnostic for a different amplitude.

For fixed s, the nonzero Fourier coefficient of E*_s is 4√y |k|^(s−1/2)σ_(1−2s)(|k|)K_(s−1/2)(2π|k|y); its large-y expansion has integer inverse powers multiplying the instanton exponential. Its constant mode consists of y^s and y^(1−s) with zeta/gamma coefficients. At charge one and action 2πy, the product in (3) has just one charged factor and one constant factor, since two nonzero charges of sum 1 cost at least 3 units of action. Thus, for integer r,j of the same parity, s± are integers and the source has only integer y powers at this action. A fixed finite Casimir mode equation driven by such sources has an integer-power particular asymptotic expansion (allowing resonant logarithms) and decaying homogeneous Bessel solutions with integer inverse powers. There is no half-order relative to a leading integer power in this class. If r,j have opposite parity, the source instead has half-integer powers and its particular solution can have a half-order; it is not protected by factorisation alone. Cancellations or vanishing coefficients remain possible. The power-shift follows directly from Δ_τ(e^(−2πy)y^q)=e^(−2πy)[−4πq y^(q+1)+q(q−1)y^q]; q=0 is the logarithmic resonance. Analytic continuation in s at isolated poles can produce logs, but not justify choosing the physical finite part.

The diagnostic q's wall density 2(Y+1/Y) has odd j=±1. If the full radial source were homogeneous with odd integer r, (3) would have integer s± even though its fixed-t source has an enhanced √y. With even integer r, s± would be half-integers. For the actual D362 p10 regular theta kernel the d³edge V⁻⁴ factor before shape projection gives V⁻² dV, corresponding to r=−1, but its symmetrised wall is already zero. The naive Mellin integral at r=−1 lies outside the convergent region and cannot be used as an actual finite part. The real p8 corrected graph's radial homogeneity and matching are unknown. Do not exchange the fixed-band asymptotics with unbounded t; (3) is an **exact full-radial** evaluation in its convergence domain, not an integral of a fixed-t asymptotic expansion.

## Decision / remaining physical inputs

- The symmetry-only gluing shortcut is false. Net finite-polynomial graph density can be completely wall-free only if constant, and mirrored cell weights generally have a real delta source. First and second normal-wall cancellations need not protect higher half-orders.
- A decisive restricted test for a real regular graph weight is its symmetric polynomial F(a,b): evaluate F_a−F_b on b=0 and compare the physical contact and source transport. Higher wall rows are separate.
- If contacts genuinely combine to remove the first half-order (an explicit diagnostic compensation above shows the scale and shape required), verify their subsequent coefficients and physical origin. Do not assert the example is in M5.
- Alternatively a matched full homogeneous radial representation in the integer Mellin-product class may exclude half-orders without pointwise wall cancellation. The actual lower-end finite physical subtraction, zero-vector sectors, evanescent mixing, physical mass/source maps, and nonlocal wrapped UV completion must be supplied; neither (1) nor (3) supplies them.

Search: related repo D399 MACRO-M5/M5-PHYSICAL-REVIEW, D360 LATTICE and D362 NEXT-DERIVATIVE/SUBGRAPH, 1 Jan 2027; primary Green–Vanhove 2005 and Green–Russo–Vanhove 2008 read at equations cited above, searches for theta lift, worldline Schwinger boundary contraction and modular graph distributions. The 2025 review was surfaced but full text via that URL was unavailable; no novelty claim, and no researcher contact. The all-wall and delayed-half-order criteria here are exact mathematical checks within the stated class. The physical half-order itself remains undetermined.
