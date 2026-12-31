# A positive kernel even on the moving crossed cut

Here is an independent route from transfer smearing to forward spectral control. It proves the **neutral ultraviolet budget** with only compact-ray infrared assumptions, without a uniform physical forward-strip EFT estimate for that step. It also exhibits where stronger low-energy information enters a charged fourth moment. All statements are conditional on the exact unitary amplitude and analytic hypotheses. No pointwise forward Regge bound is used.

## Hypotheses and the issue at zero transfer

Use the four-dimensional scalar of [ASYMPTOTIC](ASYMPTOTIC.md), the bank conditions and compact window in [AUDIT-ARC](AUDIT-ARC.md), and the dispersion hypothesis there or in [ARC](ARC.md). Extend them to smooth compact radial transfer tests on **0 ≤ r ≤ b**, including tests nonzero at r=0, with h=εr. This extension is real input. The angular integrations by parts still work since the operator's boundary coefficient r(1−δr) vanishes at zero. Knowledge on the open interval alone cannot detect a distribution at exactly forward angle. For instance constant positive absorptive coefficients at every even spin represent endpoint deltas by Legendre completeness. This is a test of the angular step, not a proposed defect S matrix.

Use three nodes z_j=ijε. Require the soft expansion on the smeared nonreal rays through the protected s² term, and compact scaled jumps o(ε²) in distributions, **before** projecting onto charge one. It suffices to impose these hypotheses on the axion average for the budget. No charged or neutral order-four information is needed for this step. The overlap formula then gives for the windowed moment the limit

    A₂ = 1/(2T₃) = 4π³/M_pl⁴.

The subtlety is that even when ψ is positive definite as a function of the chord, multiplying by the crossed denominator can destroy positivity in high spins. One can choose ψ so the real part of the **complete** kernel stays positive there. This removes any need to control the difference of approximate and exact kernels near the moving lower limit.

## Construction and proof

Let q(t) be the characteristic function of the difference of two independent variables with density exp(−x)/(1−exp(−1)) on [0,1]. Write a=exp(−1). Thus

    q(t)=(1+a²−2a cos t)/[(1−a)²(1+t²)] ≥ 1/(1+t²).

Its probability density g(u) is (exp(−|u|)−a² exp(|u|))/(2(1−a)²) on |u|≤1 and zero outside. Hence for m≥1,

    |q^(m)(t)| ≤ L^m q(t)                                             (1)

for one finite L. Indeed integration by parts twice bounds t² times the left side by the total variation of the distributional second derivative of u^m g, at most ||g''||_TV + 2m ||g'||₁ + m(m−1). Also |q^(m)|≤1. For example L=32 works by the displayed g.

Take independent scaled copies of this law at scales 2⁻ⁿ, n≥1, along each of three Cartesian axes. Rotate the resulting vector by a uniform rotation. The law has support |d|≤√3, a nonnegative radial smooth density φ(d) and strictly positive transform Q(k). Before rotation the transform is the product of q(2⁻ⁿ k_i) over n,i. The product is strictly positive by summability of 1−q near the origin. It decays faster than any power by retaining any fixed number of factors in the largest coordinate. This bound is uniform under rotation, so Fourier inversion gives the asserted smoothness. The product rule, (1) and Σ2⁻ⁿ=1 bound each Cartesian derivative of order m by L^m times the unrotated product. One may first use finite products, then take derivatives under the expectation by bounded support. The chain rule after rotation costs at most √3 per derivative. Average the positive products. Consequently

    |Δ^l Q(k)| ≤ D^l Q(k),   D=9L².

Write ψ(r)=φ(d)/Z with r=|d|² and Z chosen so ∫₀^3 ψ(r)dr=1. A smooth radial function is smooth in r up to zero by its even Taylor expansion. The transform of r^l φ is (−Δ)^l Q.

Set δ=ε/v, n=3 or 5, and use both banks at **fixed physical v**. The dimensionless weight is

    H_n(r,δ) = ∏_{j=1}^n(1−ijδ)⁻¹ + ∏_{j=1}^n(1−δr+ijδ)⁻¹ .

The constant term is 2 Re ∏(1−ijδ)⁻¹, within n(n+1)δ of 2 by telescoping. The absolute r^l coefficient, l≥1, is at most binom(n+l−1,l)δ^l by the geometric series. Hence the real Fourier transform of φ(d) Re H_n differs from 2Q by at most

    [n(n+1)δ + (1−Dδ)^(−n) − 1] Q .

Choose the window constant C so this bracket is <1 at δ=1/C, e.g. C=100D. The expansion converges absolutely on the support and the transform is nonnegative. Restrict the translated kernel to two points on a sphere of radius 1/(2√δ). Their squared chord is r=(1−cos θ)/(2δ). Fourier inversion writes the angular quadratic form as an integral of moduli squared against a nonnegative transform. Testing a spherical harmonic of degree J then gives

    W_J(δ) = ∫₀^3 dr ψ(r) Re H_n(r,δ) P_J(1−2δr) ≥ 0.

This holds at every spin, not just below a cutoff. W_J is uniformly bounded and tends to 2 for each fixed J as δ→0.

## Consequences

In the windowed second difference take the real part before any charge projection, or after axion averaging. Its limit is A₂. With dν=32 Σ_{J even} (2J+1) Im f_J(v;x,y) dv dx / v³ (understood as a measure also on J), it equals in the limit the integral of χ(v/ε) W_J(ε/v) against dν. Fatou gives 2∫dν≤A₂. Dominated convergence, now justified, gives equality. In particular the forward absorptive sum is absolutely finite for almost every (v,x). Continuous angular representatives there follow from |P_J|≤1. Complex kernel moments of order two also converge by domination. If the projected compact expansions hold, the corresponding nonzero protected harmonics vanish.

For **any** axion Fourier harmonic and any subset of physical final states with threshold v≥Λ, the absolute fourth forward moment on that tail is at most A₂/Λ². This follows from 2∫v⁻²dν there, where Λ has units of mass squared. It is independent of the spectrum and the chosen C. The budget refers to the exact amplitude on which the hypotheses hold. Applying it at finite area requires their finite-area versions.

At small v the fourth moment is more delicate. Even ρ₀∼v⁴ gives a logarithm. For the charge-one jump ρ₁ in [PHYSICAL](PHYSICAL.md), it suffices that on 0≤h≤3v/C the absolute value |ρ₁(v,−h)| is bounded by a function B_y(v) with ∫₀^{v_*} B_y(v) dv/v⁵ finite. Together with the endpoint version of the charged compact-ray expansion this gives

    2π⁴ M_pl⁻⁸ exp(−2πy) R(y) = (2/π) ∫₀^∞ ρ₁(v,0) dv/v⁵.

Indeed above v_* the budget dominates both complex kernels with five nodes. Below it use the stated integrable bound after forming the harmonic. The compact jump is negligible by the charged expansion. The budget alone gives neither this infrared condition nor the signed moment. A high-energy tail bound normalised to a fixed instanton action also loses exp(2πy), so a cutoff fixed in y is insufficient by this argument.

Run `python -B check_forward_audit.py` for independent finite checks of the probability construction, angular positivity mechanism and tail factors. This proof is an internal check, with no claim of priority or specialist validation.
