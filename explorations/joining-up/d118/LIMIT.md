# D118. How much joint interference survives?

28 December 2026. **PROVED under [D101](../d101/TRADE.md) and the Gaussian theorem below.** With full band, fixed bounded incident density, log m/log a → α in [0,1], the optimal fraction tends to

    C(α) = [2√α/(1+√α)]².

Allow at most m complex radiation modes selected before the run, any measurement on their Fock space and one hard angular comparison mode chosen after the outcome. Charge all trials. For the two fixed open caps of [APERTURE](../d101/APERTURE.md) multiply by the probability w of axes inside. Larger exponents give the value at one. The full-sky threshold exponent for limiting fraction η is η/(2−√η)². Equality of limits need not imply attainment at finite a.

## Resolution

Use the sphere modulo antipodes with normalised area μ and distance d. Since the displacement F is even, the two angular amplitudes over each axis span a single fibre line. Removing that pointwise isometry leaves nonnegative f with ∫f²=1. A rank-one projection compresses to a positive contraction of rank at most one and any test on the reduced space lifts. With accessible projection P the vector at n is

    f(n) |√a PF(n)⟩ |√a (1−P)F(n)⟩.

The score sums leading eigenvalues of subnormalised conditional angle states. Each fixed strategy is an effect so norm error e on unit vectors costs ≤2e. Thus we may approximate f in L² by smooth amplitudes, also cutting out a thin strip at cap edges. Write s=√[2/(a log a)]. For n=exp_z(sx), u=exp_z(sy), uniformly on bounded coordinate balls,

    a ‖F(n)−F(u)‖² → |x−y|².

Indeed the squared difference is twice the binary entropy of sin²(d/2). For projection P_L through even degree L ≍ a^(c/2), 0<c<1, the corresponding limit is c|x−y|². Per degree the squared increment is 2(2ℓ+1)λ_ℓ[1−P_ℓ(cos d)] with Legendre polynomial and λ_ℓ=2/[(ℓ−1)ℓ(ℓ+1)(ℓ+2)]. The quadratic coefficients sum to log L+O(1) over even degrees. The remainder is O(d⁴L²) by D101's polynomial derivative bound. After centring, the low displacement is linear to o(1) in norm with orthogonal slopes of limiting length √c. Its unscaled second derivative along a great circle has norm O(L), by differentiating the addition kernel four times at zero separation and summing O(ℓ⁴(2ℓ+1)λ_ℓ).

## Uniform localisation

Choose α<c<1. Give the receiver all of P_L and the projection S onto the image of its originally selected modes under H=1−P_L. This includes the original choice. For g=SHF, orthogonal gradients and rank S≤m give

    ∫‖g‖² ≤ C m/L⁴,       ∫‖∇g‖² ≤ C m/L²

by the largest tail eigenvalue and largest tail gradient weight. Off a set of area o(1), ‖g‖=o(1/L) and ‖g(n)−g(u)‖≤o(1)d for every retained pair. Indeed take τ=(m/L²)^(1/4). Discard ‖g‖>τ/L and centres of balls with mean squared gradient above τ². The latter area is O(m/(L²τ²)) by selecting disjoint balls whose fivefold enlargements cover the centres. At retained Lebesgue points the difference from the ball average at radius d is O(τd) by telescoping dyadic averages and applying ball Poincaré at each step. Compare the two averages inside the ball of radius 3d about n by the same inequality for small d, using the size bound otherwise. Sum component estimates in squared norm for vector values.

For d≤a^(−(1+c)/4), the squared increment of HF is ≥ k d² log a by summing from L to a small multiple of a^((1+c)/4). For all d it is ≥ k min(d²,L⁻²) by degrees between L and 2L and the uniform Legendre bound of [D101 BLIND](../d101/BLIND.md). Subtracting the squared increment of g preserves these bounds with smaller constants. Thus for R=(H−S)F the residual overlap modulus at d≥Ks is ≤exp(−k'K²)+o(1) on retained pairs for fixed K.

Use windows W_z(n) proportional to exp(−d(z,n)²/(4T²s²)), normalised by ∫W_z(n)² dμ(z)=1. Mixing vectors W_z Ψ over z multiplies angular kernels by J(n,u)=∫W_z(n)W_z(u)dμ(z). We have 0≤J≤1 and 1−J≤C d²/(Ts)² by integrating derivatives along a geodesic (the squared L² derivative is O((Ts)⁻²) by radial integration).

The mixture changes every rank-one score by o(1) as a→∞ then T→∞. Discard exceptional axes at vanishing norm cost. For finite measurements with effects M_i and unit comparisons v_i, the change is bounded by

    sup |(1−J)⟨√a R(u)|√a R(n)⟩| × Σ_i (∫ |v_i| f √q_i dμ)²,

where q_i(n) is outcome probability at n. Positivity bounds off-diagonal accessible matrix elements by √(q_i(n)q_i(u)). The sum is ≤1 by Cauchy–Schwarz. Split at Ks and take K=√T. Simple approximation as in TRADE covers general comparisons. Restore discarded axes by norm continuity. This is two-sided and applies to strategies ignoring extra modes.

## Gaussian upper bound

Give z to the receiver for the mixture. For fixed T the local vector reduces to

    √p_T(x) |√c x⟩ |√(1−c) x⟩,       p_T = N(0,T² I₂),

with two real displacement coordinates on each side and mixture weights f(z)² dμ(z). The approximation is in integrated squared vector norm, uniformly over S.

* In normal coordinates the area Jacobian and window give √p_T times f(z) in L² by rescaling and Gaussian tails. The chart covers all but a null cut locus. Work first on |x|≤B then let B grow.
* Displace the low and both high factors by minus their centre values. Phases cancel since the full Gram is real. The extra accessible high displacement has integrated squared change O(a s² B² m/L²)=o(1) on bounded coordinate balls, by integrating derivatives along geodesics and averaging centres and tangent directions by rotational invariance. Replace it by vacuum. Adjoining a vacuum copy of S on the residual side likewise permits replacing the residual by the full centred high ket at this cost, using coherent vector distance to vacuum ≤ displacement norm. This avoids assuming complex projected overlaps are real.
* The low part is linear as above. The centred full high displacement has real Gram tending uniformly to (1−c)x·y by subtraction and polarisation. Project onto the span of its values at the two coordinate unit vectors and orthonormalise. Its components converge to √(1−c)x and its perpendicular norm vanishes. Real rotations and vacuum padding suffice.

Use [Gao and Adesso, Theorem 1, (3)–(4) and supplement §SV](https://arxiv.org/pdf/2611.33955) at Rényi order infinity. Tracing out the accessible modes gives a finite-energy Gaussian state of angle and residual modes for finite T. The largest ensemble mean leading Schmidt probability is attained by displacements of a pure Gaussian seed with covariance bounded by the mixed covariance. Any measurement gives at most this value by refinement. Additivity there permits calculation for one coordinate and squaring.

Use [x,p]=i and radiation position variance 1/4 in vacuum, so real displacement is position shift. Write b=√(1−c). The remaining position and momentum blocks are

    X = Cov(x,bx+noise),    Y = X⁻¹/4 + diag(c,0),

with independent noise of variance 1/4 and zero cross block. Tracing the accessible ket multiplies the position kernel by exp(−c(x−x')²/2), adding momentum variance c. A pure Gaussian seed with position block Z has momentum block ≥Z⁻¹/4 (a quadratic phase adds a positive term). Hence (4Y)⁻¹ ≤ Z ≤ X. The lower endpoint is X with T² replaced by V=(T⁻²+4c)⁻¹. The difference has rank one along (1,b), so every Z has that form with variance v between V and T². Removing a phase can only increase the maximal product overlap by the triangle inequality. The real seed's reduced kernel equals the geometric mean of the two Gaussian densities of variance v times exp(−b²(x−x')²/2). Its leading eigenvalue is

    2 / [1+√(1+4b²v)].

Substitution of exp(−√(1+4b²v) x²/(4v)) gives that eigenvalue and kernel positivity makes the positive eigenfunction maximal. The best v is V, attained by homodyne of accessible position. Square and let T grow to get C(c). Send c down to α. For α≥1 use one.

For caps split into interior and exterior away from the edge. The interior obeys the full-sky upper bound times its mass. On a compact exterior the accessible displacement is Lipschitz with constant O(√a) even with all cap modes. The compression estimate in [APERTURE](../d101/APERTURE.md) makes the rank-one exterior score vanish. The cross term is bounded by twice the geometric mean by positivity. Restore the strip by norm continuity.

## Attaining the limit without knowing z

Take 0<c<min(α,1). Work on a compact interior of the aperture, or the whole sky. With caps choose comparisons supported inside a slightly larger compact interior, keeping the signal there, discarding edge strips by norm continuity. Write A for the aperture projection or identity. Real modes spanning A applied to the harmonic vectors through L cost O(L²)≤m eventually. From them produce a coherent output with displacement

    Z(n)=√a P_L A F(n).

This map on the chosen span is a contraction and annihilates its orthogonal complement when preceded by A. Complete it to a real isometry with vacuum ports (append the square root of the missing Gram operator). Divide the output with a beam splitter into a pilot of intensity ε and a main part 1−ε, for fixed 0<ε<1. All unused outputs are residual. On the retained region √a P_L(1−A)F changes by O(√a d) by the smooth missing field estimate of APERTURE. Thus the centred pilot and main displacements at scale s have linear limits with squared slopes εc and h=(1−ε)c. Directions of the slopes may be taken from the full P_L derivative.

Homodyne the pilot. A nearest-template estimator t on an s-net of the retained region has d(t,n)/s tight uniformly in n. Indeed at d≤a^(−c/4), summing degrees through a small multiple of a^(c/4) gives a distance ≥k d/s in pilot means even after subtracting the missing term. A nearest net point has bounded mean error. Outside this range the pilot mean separation is ≥k√a d by the small-distance and compact separation estimates for P_L A in APERTURE. Gaussian comparison against one candidate at large mean separation D costs ≤exp(−k'D²). Sum over O((j+1)²) points within (j+1)s, and O(s⁻²) far points. Constants can depend on ε and c.

For each pilot estimate t centre the main readout by its predicted mean there and homodyne the two orthonormal full derivative directions at t. For outcome y use as comparison the normalised plane wavefunction proportional to

    exp(−√h |x−y/√h|²)

in s-scaled normal coordinates at t, transferred with the area Jacobian, cut to the chart and allowed region, then normalised again. Use a dummy test if necessary. This requires no window label.

To verify it, use the two-sided window estimate with any enlargement exponent strictly between c and 1 (the actual modes used have exponent c). Fix T. In a window at z restrict to |x|≤B and d(t,z)≤Ds with arbitrarily small total tail by first taking B large and then D large, by pilot tightness on the diagonal. For fixed B,D, in frames parallel transported from z the recentered main displacement tends uniformly to √h(x−u) where u=exp_z⁻¹(t)/s. The derivative frame change in the harmonic space is O(LsD) by the second derivative estimate and polarisation. The angle coordinate change tends to translation by −u with Jacobian tending to one. Away from a null boundary the comparison therefore tends in L² for bounded shifted outcomes y'=y+√h u to the same plane test centred at y'/√h, independently of t. Large shifted outcomes have uniformly small Gaussian tails on the truncated region.

More explicitly, after the pilot measurement restrict its classical records to these good t. Conditional on each record the main and remaining kets at x are unchanged, with the angular amplitude weighted by the pilot wavefunction. In the main homodyne representation shift the recorded coordinates to y'. The real Gaussian amplitudes converge in L² uniformly on bounded x,u to the amplitudes for mean √h x, and unused main displacements after centring have norm o(1). Thus the error in the joint vector summed in squared norm over pilot records is o(1), since their pointwise probabilities sum to one. One may use the shifted variable in this verification although the device never knows u. The limiting test is independent of the pilot so restore the tails and trace the pilot out. Combined with the other ignored outputs it gives exactly the limiting residual overlap exp(−(1−h)|x−x'|²/2), by subtracting the main squared increment from the full one. All rotations and shifts here are real. Equivalently the centred ignored displacements converge up to isometries by the two-vector Gram argument above.

In this plane experiment y'=√h x+noise with variance 1/4 per coordinate. The optimal comparison in the Gaussian calculation has centre 4√h y'/(T⁻²+4h) and exponent coefficient √(1+4(1−h)V)/(4V), now V=(T⁻²+4h)⁻¹. Its centre differs from y'/√h by O(|y'|/T²), vanishing in probability since y'=O_P(T). Its coefficient tends to √h. So the stated test loses o(1) as T grows, by continuity of translated normalised Gaussians and bounded scores. We recover C(h) times the retained mass. Send ε to zero, c up to min(α,1), and restore the interior mass. At α=0 the upper bound suffices.

The proof grants free phase references, unrestricted settings and measurements spanning the changing frequency band. It does not infer unassisted entanglement, a time rate or a detector efficiency in a laboratory.
