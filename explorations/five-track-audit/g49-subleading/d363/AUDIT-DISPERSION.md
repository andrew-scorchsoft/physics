# D363 · Independent dispersion check

31 December 2026, OpenAI Codex. The question was whether real heavy production can feed the physical D3 quartic moment. I froze a private calculation before reading D363 (SHA-256 `2a310a047c49b99e675e66eddfea6235ad2c39e06e593d3d404977cc632fe8d7`). I then reviewed [ASYMPTOTIC](ASYMPTOTIC.md) (`b8dd96aff5de`) and [ARC](ARC.md) (`1825c8264d0e`). **The conditional arguments survive.** The analytic condition matters even for fully crossing-symmetric elastic data obeying every partial-wave disk inequality, as the stress test below shows. No specialist check.

## Independent route and attempted failures

* The blind probe averaged circles of radius between R and 2R with smooth cumulative weight H, keeping h=−t of order ε<R/2. For the integrand F(z)/z⁵ the exterior cuts have kernels H(v)/v⁵ and H(v−h)/(v−h)⁵. This method needs control up to the inner lips. The five complex nodes avoid this. From [SWY (3.16), (5.3)](https://arxiv.org/pdf/2602.21281v1) the tree coefficient is 16π³ K/Mpl⁴. The canonical scalar volume gives V/(4T₃), so K=V/8 and the reported 2π⁴/Mpl⁸ follows in dimensionful invariants, before the exponential.
* Holding negative s fixed while smearing would evaluate each crossed wave at v=h−s varying with h. [Häring–Zhiboedov (5.6), (5.19–20)](https://arxiv.org/pdf/2202.08280) display this issue and the change of variables. Here both the spectral cut and any sharp threshold use **physical v**. The crossed simple pole is 1/(v−h+z), with positive fourth difference. Twice applying the angular operator gives a summable J⁻⁴ tail and O(v/ε) for the weighted sum. The power is sharp for disk data alone. Take f_J=i up to even J=N with ε/v=1/[8N(N+1)] and a nonnegative test inside (0,2). Markov's polynomial inequality gives P_J≥1−4J²ε/v≥1/2. Integrating v⁻⁴ gives the stated 1/(3Λ³). [Schwarz (11–14)](https://arxiv.org/pdf/1307.5795) supports the additive bulk BPS mass. The bound applies to actual asymptotic constituents, including spectators. Keep ε fixed when taking the area limit. It gives no constraint on virtual matching.
* For §4 with zero or one initial subtraction, first remove the affine interpolant at two off-cut points **at finite UV cutoff**. This annihilates the difference from K₂ pointwise, so no separately convergent v⁻² moment is needed. Higher subtraction counts use the stated convergent moments. I independently obtained at most affine freedom under polynomial complex growth by subtracting the two high transforms and expanding the glued remainder at infinity. ARC's weaker growth condition also works. After dilation averaging, both banks cost O(R log R), the semicircle harmonic measure is O(1/R), and every moment of the nonnegative dilation test is strictly positive. An arbitrary term in the conversion B remains possible.

## Stress test at finite exponential type

This additional check followed the blind freeze. In fixed units let V=s²+t²+u², sinc w=sin(w)/w and

    g(z) = ∫₀^∞ dy y²/[(1+y)³(y−z)]
         = (1+4z+3z²−2z² log(−z))/(2(1+z)³),
    E = V² sinc(√V)¹⁰,
    F = η [V g(s)g(t)g(u) + λ E],        |λ|≤1 real.

The point −1 is removable. V is symmetric and sinc is even. E has zero jump. Its addition shifts the s⁴ coefficient of the degree-four polynomial by 4ηλ. On s=iY, t=−h it grows as a nonzero constant times Y⁻⁶ exp(10√2 Y+i5√2 h), surviving a narrow nonnegative smear. Thus allowing log⁺ growth O(|s|) in place of o(|s|) can fail. The oscillation frequency can be rescaled to any fixed positive value.

Here is the disk check for sufficiently small fixed η>0. Write x=cos θ, a=s/2, D=Vg(−a(1−x))g(−a(1+x)). Let subscripts l denote half-integrals against P_l. Then

    D_l ≥ c s⁴ (1+s)⁻⁴ (1+l)⁻⁶                  (even l).

Indeed in the two Stieltjes integrals set p=a/(a+y), q=a/(a+y′). After extracting 1/[(a+y)(a+y′)], the symmetrised reciprocal of (1−px)(1+qx) has x^(2k) coefficient (p^(2k+1)+q^(2k+1))/(p+q). Restrict y to [s/(k+1),2s/(k+1)] and y′ to [1,2]. The coefficient stays above a positive constant since p≥(1+4/(k+1))⁻¹. Including V=s²(3+x²)/2 and the measures gives an x^(2k) coefficient ≥c s⁴(1+s)⁻⁴(k+1)⁻³. All contributions are nonnegative. For l=2j the Legendre moment of x^(2k) vanishes below k=j and otherwise equals

    (2k+1)⁻¹ ∏_{m=0}^{j−1} (2k−2m)/(2k+2m+3).

On 4(j+1)²≤k≤8(j+1)² the product is at least 3/4 by summing the individual deficits. Summing this range proves the bound.

Also D_l≤D₀≲s²(1+s)⁻³ᐟ² by g(−r)≲(1+r)⁻³ᐟ⁴ and integrability of (1−x²)⁻³ᐟ⁴. Thus |g(s+i0)|²D_l≲Im g(s+i0)=πs²/(1+s)³, using the explicit formula. Four angular derivatives of E cost at most C s⁴(1+s)⁻⁶ since √V/s stays smooth and bounded away from zero. Twice integrating the Legendre operator by parts gives |E_l|≲s⁴(1+s)⁻⁶(1+l)⁻⁴. The lower bound then gives |E_l|²≲D_l Im g. Hence |F_l|²≤Cη Im F_l uniformly. With f_l=F_l/(32π) choose η small enough for the disk. Odd waves vanish.

This is an elastic data test only. It supplies neither a common analytic inelastic completion nor D3 dynamics. Run `python -B check_blind.py` for the affine identity, a moving logarithmic cut, angular scaling and the control. Both original scripts also passed. The open question is whether the exact brane amplitude satisfies the growth and matching hypotheses.
