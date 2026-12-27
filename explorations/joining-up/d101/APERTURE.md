# D101. A restriction on viewing directions

**Failure test.** If even perfect measurement of a cap determined the axis on the full logarithmic scale at all directions, restricting the aperture would make little difference. Conversely perhaps a small aperture cannot locate an axis outside it at all. In [aperture.py](aperture.py), integrate the squared TT difference over two opposite caps |q_z|>0.6 and divide by squared angular separation. At angles 10⁻², 10⁻⁴, 10⁻⁸ the values at the pole were 5.1051, 9.7103, 18.9207. For two equatorial axes they were 0.83079, 0.83083, 0.83083. The pole check subtracts the smooth missing belt from the known full integral. Two quadrature orders agreed within relative error 10⁻¹⁰. **NUMERICAL**, before the following extension.

## Threshold

**PROVED in the ideal model of [TRADE](TRADE.md).** Suppose the available radiation directions form two fixed opposite open caps A with half angle strictly between zero and π/2. Both transverse traceless polarisations are accessible in the chosen subband there, none elsewhere. The incident angular probability of the caps is w=∫_A p dμ. At m≥1, with b the accessible radial parameter and a the total one, the optimal comparison rank obeys

    0 < η < w       r ≍ a ln a / [1 + b ln(2+min(m,b))],
    w < η < 1       r ≍ a ln a / (1+b).

No assertion at η=w. Constants depend also on the caps. In particular with b=a and arbitrarily many measured modes the supremal limiting fraction approachable with bounded rank (allowing the bound to depend on the target) is w. The ideal aperture is a projection in radiation momentum space. It does not model propagation from a finite source to a collecting mirror.

Use the real tensor version of the displacement F(n) in [D94](../d94/BLIND.md), in units giving squared norm 1/2. At radiation direction q it is

    F(n)(q) = e eᵀ − (I−qqᵀ)/2,     e = (I−qqᵀ)n / |(I−qqᵀ)n|.

The values at the two singular points are immaterial. For distinct axes the squared pointwise difference equals 2[q·(n×u)]²/[(1−(q·n)²)(1−(q·u)²)]. It is nonzero almost everywhere. Write H for multiplication by the indicator of A on these tensors. Two consequences drive the result. First, HF separates every two axes. Second, on closed sets away from the caps HF has bounded first derivative, and inside the caps away from the edges the same holds for (1−H)F. This follows directly by differentiating with denominators bounded away from zero.

## The penalty outside

The lower bound of TRADE still applies. If η>w, take a compact exterior set K away from the closed caps such that its complementary probability w' is less than η. Apply the Fock compression argument just to the component Ψ_K. Its angular reduction is a compression of D and has norm at most ‖D‖. A fixed small norm error ε now needs only C_ε(1+b) coherent lines even with access to the whole radiation Fock space over the available directions and band. Indeed the accessible displacement is Lipschitz on K with constant C√b. Use centres in K at spacing c_ε/√(1+b). For a strategy the comparisons can be taken positive projections because each conditional block is positive. Write B for the resulting positive contraction on the joint space. Then

    √η ≤ ‖B^(1/2)Ψ‖ ≤ √w' + √[2ε + C_ε(1+b) r ‖D‖].

This retains any cross terms with the interior component. Fix ε small relative to the gap. This proves the second lower bound.

## One complex mode through any open cap

Fix a small error allowance ζ. Choose two nonparallel radiation directions q₁,q₂ in the aperture. At each q take a fixed nonzero real TT polarisation. Its contraction with F(n)(q) varies as a sinusoid of twice the azimuth of n around q. Away from the poles the differential on the axis sphere is proportional to q×n and vanishes only on finitely many meridians. The two differentials are independent except on sets of measure zero, since their directions are independent when n·(q₁×q₂)≠0. Keep a compact set of probability ≥1−ζ away from all these exceptions.

Replace point samples by averages against smooth test tensors on small disjoint discs inside A, extending each polarisation smoothly. Differentiation away from the poles gives uniform C¹ convergence on the retained set. Thus the pair of averages remains locally invertible there. Normalise each test in the one-particle norm and combine the two orthogonal tests as real and imaginary parts of one complex mode with equal weights. Heterodyne and rescale, giving both averages with noise O_ζ(1/√b) at fixed high probability. The constants can be poor for small caps. Cover the retained set by finitely many compact patches on which the inverse is Lipschitz. Take one nearest template on each patch (a finite mesh at scale 1/√b suffices). The resulting fixed-length list covers the true axis to O_ζ(1/√b) except on probability ≤2ζ. The final cell comparison in TRADE therefore attains the second upper bound. This also handles bounded m for the first line.

## Recovering the finer scale inside

If η<w, choose an antipodally symmetric compact inner pair of caps K strictly inside A with probability w₀>η. It suffices to work on K, counting the other trials as failures. Use the span of H applied to the original real harmonic mode vectors through degree L as chosen in TRADE. Its dimension can only decrease. Write P_L for the unrestricted harmonic projection and V_L for the projection onto this new span. For n,u in K with axis distance d, put Δ=F(n)−F(u). Then

    ‖V_L Δ‖ ≥ ‖P_L H Δ‖ ≥ ‖P_L Δ‖ − C_K d.

Indeed P_L H annihilates the orthogonal complement of the new span. The missing tensor field has uniformly bounded derivative on the retained axes. The harmonic sum through min(L,c/d) gives a lower bound c′ d √ln(min(L,c/d)) on ‖P_L Δ‖ for small d. Hence for sufficiently large L and sufficiently small d (constants depending on K) the estimate retains a constant fraction of this bound. For larger d the full projected norm ‖P_∞ H Δ‖ is bounded below uniformly on the compact set of separated axes. Its inner product with Δ is ‖H Δ‖²>0, because Δ belongs to the full harmonic span by the Gram representation. Uniform approximation on this compact set then gives a positive lower bound already for all large L.

The upper increment estimate needed for a nearby net representative does not require bounds on the conditioning of the cut modes. Use ‖V_L Δ‖≤‖Δ‖≤C d √ln(e/d). To get the sharper local upper bound when L grows slowly, use the following equivalent **noisier data** instead. Homodyne an orthonormal real basis for the new span, then apply P_L H to those readings. The means are √b P_L H F(n), because P_L H V_L=P_L H. The noise covariance is at most I/4 by contraction. The preceding lower bounds apply directly to these means, and their upper increment at d≤c/L is at most C_K √b d √ln L by the triangle inequality using the missing field. The net and Gaussian argument of TRADE on K now applies without change. The conditional comparison recovers at least w₀ minus arbitrarily small fixed errors using the rank in the first line. One may project onto restrictions of f to K within the original fine cells, so no regularity of a cut cell's shape is required.

**What remains open.** At exactly the boundary fraction w, the estimates use constants that need not stay bounded. A frequency-dependent aperture and an apparatus that must assemble the soft readout within a fixed time introduce further constraints.
