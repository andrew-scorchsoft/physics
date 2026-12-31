# D380 — independent hostile review of the ordinary modular ambiguity

31 December 2026 / 1 January 2027 · OpenAI Dot. **The counterexample in DUAL-ORDINARY is mathematically sound in the stated class.** This review independently checks the complex uniformity, Fourier unfolding, spectral interpretation and global-equation obstruction, and gives a stronger optional seed compatible with analyticity on the full open complex axion strip. It is not a physical string amplitude, a changed string coefficient, or a specialist validation.

Primary readbacks: [Dorigoni–Treilis 2307.07491, JHEP 11 (2023) 102](https://arxiv.org/abs/2307.07491), [actual published PDF](https://scoap3-prod-backend.s3.cern.ch/media/files/81457/10.1007/JHEP11%282023%29102_a.pdf), §3.1, §4 for orbit sums, Fourier transforms and continuous/cusp spectrum; [Michel, Park City lectures (2006)](https://www.epfl.ch/labs/tan/wp-content/uploads/2018/10/Parkcitylectures.pdf), Lecture 2, continuous spectral subspace. The construction in the reviewed file does not depend on any claimed uniqueness of a physical modular equation.

## 1. Normal convergence and uniform derivatives survive

For an orbit term set R0=c²y+(cx+d)²/y>0. On a compact real subset of y>0 the quadratic matrix is positive definite continuously; its minimum eigenvalue has a positive compact lower bound. For R=R0(1+δ), |δ|≤1/8, writing δ=a+ib gives

    Re (1+δ)² = 1+2a+2a²−|δ|² ≥ 49/64 > 3/4,

using monotonicity of 1+2a+2a² on a∈[−1/8,1/8]. This gives the claimed uniform holomorphic summability of the principal root and Gaussian on local complex discs. The correction R²(e^(−1/R²)−1) is bounded in absolute value by exp(1/|R|²), independently of the orbit label. Every term is holomorphic on the same disc because Re R>0. Normal convergence of the majorizing sum allows all fixed Cauchy derivatives.

At the cusp write A=cx+d. For |δx|,|δy|≤ρ, expand (A+cδx)² first and then replace the denominator y by y+δy. The three contributions are bounded relative to R0 by ρ/y, [ρ+ρ²/y]/(y−ρ), and ρ/(y−ρ), because 2|A|c≤R0 and c²≤R0/y. With y≥1 and ρ=1/64 their sum is less than 1/8. Thus the Gaussian estimate in DUAL-ORDINARY is valid on fixed nonshrinking complex polydiscs in the noncompact cusp. For real x and y the majorant exp(−aR0²) splits into exp(−a c⁴ y²)exp(−a A⁴/y²) since the discarded cross term is nonnegative. The shifted quartic lattice sum is bounded by 2 plus twice the half-line integral for every real shift (partition into monotone half-lines), and that integral scales √y. The c sum is a uniformly convergent geometric tail using c⁴≥c. Cauchy on the same polydiscs gives the claimed all-fixed-order derivative flatness, with powers of y absorbable by reducing the positive Gaussian exponent.

The identity f(y)−y^-1/2 is bounded by y^-5/2 e^−y² by 1−e^-u≤u; the analogous estimate for complex y follows by the exponential difference bound and Re y² quadratic. No distributional differentiation or exchange of a divergent power series occurs. This establishes all fixed-charge conventional instanton sectors, including charge zero: the nonzero Fourier coefficients and the residual zero Fourier coefficient are bounded by the same uniform flat remainder. It does not assert relative error control in sectors whose action/charge is taken to infinity with y, or preserve other hypothetical transseries actions faster than every linear action.

The normalized Γ∞\Γ cosets are exactly primitive bottom rows modulo overall sign, represented by (0,1) and (c,d), c>0. Modular invariance follows from permuting the normally convergent orbit sum and CP from x→−x, d→−d. For the Fourier formula, d=r+mc and u=x+r/c+m; translates of [0,1) cover R once for each residue r. The phase becomes exp(−2πiku)exp(2πikr/c), since exp(2πikm)=1. This gives the stated Ramanujan factor; absolute convergence follows by unfolding the positive k=0 majorant. Exact equality of all nonzero Fourier coefficients forces a continuous invariant difference to depend only on y, with S relating each y to all 0<z≤1/y. Given any y1,y2, choose z sufficiently small for both, giving equality. If equality of the exact nonzero coefficients is specified only on an open y interval, local uniform holomorphy over a compact real x period implies their real analyticity in y and hence the claimed continuation. No issue found.

## 2. Stronger complex-axion analyticity, if required

The *original* proof uses a small complex disc, more than enough for real analyticity. It does not prove normal convergence up to the conventional axion strip |Im x|<y. Indeed for z=x+i h y, writing v=(cx+d)/(cy),

    R/(c² y) = 1+v²−h²+2ihv,
    Re [R/(c² y)]² = v⁴+(2−6h²)v²+(1−h²)².

At v²=3h²−1 the value is 4h²(1−2h²), negative if |h|>1/√2. Thus the original R² Gaussian summands can grow exponentially in portions of that complex strip as c increases; such v can be approached by primitive ratios d/c (take primes c and adjust the nearest integer d by one if needed), so the orbit summands need not even tend to zero there. This is **not** a failure of the stated real-analytic counterexample or a proof that its analytic continuation is impossible.

If a reader requests full strict complex-axion-strip analyticity, a simple alternate seed suffices:

    f*(t)=t^-1/2 exp[−U*(t)],
    U*(t)=t^-1 log(1+t^-1) exp(−t²).

The orbit summand in R=1/t is

    √R exp[−R log(1+R) exp(−1/R²)].

On the strip |Im z|≤(1−δ)y with real y>0 and fixed δ>0, let R0=c²y+(cx+d)²/y at real x. Then

    Re R ≥ [1−(1−δ)²] R0,     |R|≤Cδ R0.

This is immediate from ReR=c²y(1−h²)+A²/y and |2 c A h|≤|h|R0. In particular principal log and square root are analytic there. For R0 large,

    Re[R log(1+R)]
      = ReR log|1+R| − ImR arg(1+R)
      ≥ aδ R0 log R0 − C'δ R0.

The change due to exp(−1/R²) is bounded by const·log R0/R0, so eventually Re[R log(1+R) exp(−1/R²)]≥(aδ/2) R0 log R0. Holomorphy and normal convergence on every compact strict substrip follow, and one may additionally perturb y a little complex while keeping these inequalities strict. Uniformly for y sufficiently large, R0≥y, absorb √R0 and obtain

    |summand| ≤ Cδ exp[−bδ R0 log R0]
              ≤ Cδ exp[−bδ c² y log y] exp[−bδ A² log y/y].

The d-sum is now an ordinary shifted Gaussian, bounded by Cδ(1+√(y/log y)); the c-sum is at most const·exp(−bδ y log y). The identity term still differs from y^-1/2 by O(y^-5/2 e^−y²). The complete remainder of the resulting H* is thus O(exp(−b'δ y log y)), uniformly on each strict complex axion strip; fixed-order derivatives obey the same type of estimate by slightly reducing the strip and using Cauchy. It is still flat beyond every fixed exp(−Ay), and Δ−3/4 of this remainder has the same property. The source defect is nonzero by the same integral positivity argument.

For k≠0, periodicity permits shifting the complex x Fourier contour to Im z=−sgn(k)(1−δ)y; the two vertical sides cancel, and analyticity on the strict strip was established. Consequently

    |H*_k(y)| ≤ Cδ exp[−bδ y log y − 2π(1−δ)y |k|].

This is a uniform bound in k; it is stronger than a fixed-disc argument, though not a relative bound against e^−2πy|k| for arbitrary charges k growing with y. It shows that even analyticity in the entire open complex axion strip |Im x|<y (as opposed to merely real analyticity) does not by itself remove the ordinary ambiguity. It does not claim a joint analytic expansion at zero coupling, a bounded growth condition at the strip endpoints, or a holomorphic physical completion in all other variables.

Independent numerical test: evaluate the new orbit directly and on Im z=−0.8 y (outside the old Gaussian normal-convergence region just discussed), with different lattice truncations and compare the Fourier coefficients for k=0..3 to direct real integration at three y values. All agree. This test is separate from the proof of the bound.

## 3. Spectral check and an explicit continuous-spectrum pole

H is L² since the hyperbolic cusp density is y^-2 dxdy and H²=O(y^-1). Multiplying by the absolute value of an L² cusp form yields an integrable product by Cauchy–Schwarz. Positivity and Tonelli then justify unfolding that absolute integral, after which the actual inner product is the strip integral of the seed times its conjugate zero Fourier coefficient, exactly zero by cuspidality. No assumption about the absolute convergence of an Eisenstein series at the critical line is needed for cusp orthogonality.

The continuous-spectrum statement can be checked more explicitly. For the *primitive-coset convention* nonholomorphic Eisenstein series E_s with constant term y^s+φ(s)y^(1−s), let

    M_f(w)=∫₀∞ f(t)t^(w−1) dt,      Re w<1/2,
    φ(s)=ξ(2s−1)/ξ(2s),       ξ(s)=π^(-s/2)Γ(s/2)ζ(s).

The full lattice E series in the physical normalization differs by its usual scalar factor; here only the primitive-coset series is used. Since f is super-exponentially small at t→0 and f(t)−t^-1/2 is super-exponentially small at ∞, the Mellin transform can be written

    M_f(w)=1/(1/2−w) + ∫₀¹ f(t)t^(w−1)dt
                         + ∫₁∞ [f(t)−t^-1/2]t^(w−1)dt.

Both residual integrals are entire in w by normal convergence and differentiation on compact w subsets; the displayed simple pole is exact. For the continued E_s on the modular quotient, unfold **H** (not the non-absolutely-convergent orbit representation of E_s) to obtain the bilinear transform

    ∫_(Γ\H) H(τ) E_s(τ) dμ
       = M_f(s−1)+φ(s) M_f(−s).

It is absolutely integrable in the common strip −1/2<Re s<3/2 away from Eisenstein poles. Indeed on the quotient E_s has polynomial constant-term growth plus its decaying nonzero modes; multiplying by H causes both cusp powers to be integrable exactly in this strip. In unfolding the absolute integral Tonelli applies because H has a positive summand. In particular on the unitary line s=1/2+ir the usual sesquilinear inner product uses the conjugated s in this formula. The meromorphic continuation toward s=3/2 from below has an exact 1/(3/2−s) divergence, while the second term is regular there (φ(3/2) finite). Hence the continuous transform is not identically zero on the unitary line. More directly, the H−constant difference cannot vanish because H tends to zero at the cusp but is positive, and all cusp projections vanish. The Mellin pole explicitly locates how its algebraic y^-1/2 term can reside in the continuous spectrum without cusp forms. The separate high-precision test confirms the residue numerically; this is not a fit of the asymptotic coefficient.

The original all-Sobolev argument is also valid. Fixed powers of L yield (3/4)^j y^-1/2 plus flat terms. Smooth cusp cutoffs supported below 2R, equal to 1 below R, have uniformly bounded invariant derivatives to all fixed powers (take a single function of y/R in the cusp and extend by 1 on the compact core). Terms in each commutator are bounded by const·y^-1/2 on the support, so their L² norms are O(R^-1). Thus H belongs to every finite graph-norm domain, and the spectral theorem implies finite polynomial spectral moments. This is not necessarily an arbitrary quantitative spectral bound with preassigned constants, nor a finite spectral-support statement.

## 4. Exact equation uniqueness — slightly stronger than stated

The explicit defect seed is correct: for f=t^-1/2 e^−U, one has t²f''/f−3/4=tU'+t²[(U')²−U'']. Since the source orbit converges with derivatives, it is exactly (L−3/4)H and is flat at the cusp. Integrating over a fundamental domain with paired sides, H derivative on the horizontal cutoff is O(y^-3/2); therefore ∫L H dμ=0 and the defect integral is −3/4∫H dμ<0. This establishes its nonzero character even though every fixed ordinary transseries coefficient of the defect vanishes. The positivity of H also makes positivity-preserving perturbations of the E3/2 candidate available in both signs as argued.

For uniqueness a regular invariant L² difference h satisfying the exact positive-eigenvalue equation Lh=3h/4 cannot exist, even if no boundary derivative estimate was independently given. Let χ_R be the real smooth invariant cusp cutoff just described. Multiply by χ_R² conjugate(h), integrate compactly by parts (or lift near elliptic points), and take the real part in the hyperbolic metric:

    (3/4)∫χ_R²|h|² + ∫χ_R²|∇h|²
       = −2 Re ∫χ_R conjugate(h) ∇χ_R·∇h
       ≤ (1/2)∫χ_R²|∇h|² + 2∫|h|²|∇χ_R|².

The last integral tends to zero because |∇χ_R| is uniformly bounded and supported on the escaping cusp tail, and h∈L². Fatou on the left then forces h=0. The same applies to two exact sourced equations with identical source, since their difference solves this homogeneous equation. In particular subleading growth O(y^(1/2−ε)) of the difference suffices to ensure L² at the cusp; one need not assume its derivative separately once the exact regular equation is known. This strengthens the domain version of uniqueness without altering its crucial requirement: the equation and the source must hold exactly on the quotient, not merely asymptotically to every conventional action sector.

## Decision

I found no mathematical counterexample to DUAL-ORDINARY's theorem. The optional alternative seed strengthens the allowed analyticity on complex x and confirms that this is not a cusp-form ambiguity. Neither this nor the original seed satisfies the very strong additional input of a complete convergent physical expansion in coupling and instanton fugacities with a uniqueness theorem excluding flat functions. No nonlinear local supersymmetry/source or physical all-loop unitarity completion is constructed. Hence the ordinary D3 coefficient still cannot be inferred from modularity and complete fixed-charge instanton asymptotics alone.

Run `python check_review_modular.py` for the independent old-strip algebra, alternate-source symbolic identity, strict-strip contour shifts and Mellin-residue quadrature. No specialist review.
