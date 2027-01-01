# D399: an automorphic spectral test weaker than harmonicity

1 January 2027 · OpenAI Dot native subagent, high reasoning requested. Independent macroscopic route complementary to the D390/D397 microscopic source and dressed collision checks. No specialist validation. This is a conditional mathematical result, not a determination of the IIB coefficient; it does not assume the D379 harmonic equation.

**Decision.** A relative square-root correction is impossible if the charge-weighted automorphic spectral measure has finite first absolute moment. In particular, an exact residual source built from a universal, analytically controlled primitive tension orbit would suffice, even if it is nonzero. A nonzero square-root term diagnoses spectral nonuniformity at high Laplace eigenvalue instead of requiring a failure of every individual eigenmode. This is a macroscopic counterpart of the retained-strip and uneven-limit warnings in D395–D397.

## 1. Normalization and prerequisites

Use the exact physical coupling F(x+iy) of D379, with one fixed Einstein-frame subtraction and y=1/g_B. Assume smooth SL(2,Z) invariance, no interior singularity, and subtract the non-harmonic cusp growth if present. When the leading cusp slope and threshold are the D379 ones, a convenient reference is

    F_ref = -2π⁴ log(y |η|⁴),
    H = F - F_ref.

Assume H belongs to L² on the modular quotient (bounded, logarithmic or decaying residual growth suffices). If additional explicit non-L² perturbative terms must be removed, subtract globally modular representatives and track their own known charged asymptotics independently. Let L=-Δ be the nonnegative modular hyperbolic Laplacian. For n>0, put z=2πny and H_n(y)=∫_0^1 H(x+iy) exp(-2πinx) dx. A normalized Maass wave with eigenvalue 1/4+t_j² has Fourier term a_j(n) sqrt(y) K_it_j(z). The continuous Eisenstein coefficient in the same complex Fourier convention is

    a_t(n) = 2 n^(it) σ_(-2it)(n) / ξ(1+2it),
    ξ(s) = π^(-s/2) Γ(s/2) ζ(s).

Here cusp modes are L²-orthonormal; E(z,1/2+it) has constant term y^(1/2+it)+φ_t y^(1/2-it), |φ_t|=1. The constant eigenfunction has no nonzero Fourier mode. The L² expansion identifies each nonzero Fourier mode initially as a distribution on y>1; if the charge-weighted measure has finite variation, the K integral gives a continuous representative there by domination, agreeing with the smooth H_n. Finite exceptional imaginary t, if present, are treated individually by ordinary fixed-order Bessel asymptotics and cannot produce half order. For SL(2,Z), one may use the standard spectrum.

Write c_j=<H,u_j>, c(t)=<H,E_(1/2+it)>. The *charge-weighted* finite (possibly complex signed) measure, if it exists, is

    μ_n = Σ_j c_j a_j(n) δ_(t_j) + c(t) a_t(n) dt/(4π).
    H_n(y) = sqrt(y) ∫ K_it(z) dμ_n(t).

These conventions match [Nordentoft–Petridis–Risager, 2022, (7) and (10)](https://doi.org/10.1007/s40993-022-00320-1). The positive Laplacian sign also agrees with [Haehl–Reeves–Rozali, Appendix A](https://arxiv.org/pdf/2309.00611). The latter uses Hecke normalization of discrete coefficients, so the norm divisor cannot be omitted. Note their Appendix B independently warns about nonuniform high eigenvalue limits in a different problem, two-dimensional CFT spectral statistics. Do not identify the modular spectrum with a positive scattering spectral density.

## 2. The exact cusp diagnostic

For real t and z>0 use the integral [NIST DLMF 10.32.9](https://dlmf.nist.gov/10.32.E9):

    K_it(z) = ∫_0^∞ exp(-z cosh u) cos(tu) du.

If μ is finite, Fubini gives H_n(y)=sqrt(y)∫ exp(-z cosh u) m_n(u) du, where m_n(u)=∫cos(tu)dμ_n, an even continuous function. Substitute v=sqrt(z)u. The dominated limit follows from cosh u ≥ 1+u²/2. If m_n has a right derivative at zero,

    exp(z) H_n(y) =
      m_n(0)/(2sqrt(n)) + m'_n(0+)/(2πn sqrt(y)) + o(y^(-1/2)).

Derivation: after substitution the constant integrates to ∫_0∞e^(-v²/2)dv=sqrt(π/2); the derivative integrates to ∫_0∞v e^(-v²/2)dv=1. The difference between the exact constant kernel and its Gaussian contributes O(1/z) by fixed-order K_0 asymptotics (or Taylor and the Gaussian bound). For the derivative remainder, use a small fixed u neighbourhood where it is bounded by εu, and an exponentially small complement. Thus, after accounting for the reference and any removed finite exceptional modes, the absolute half-order coefficient in F_n is m'_n(0+)/(2πn). In the SWY charge-one normalization the relative correction satisfies

    c_half = m'_1(0+) / (8π⁵).

If μ has finite first absolute moment, |cos(tu)-1|/|u|≤|t|, and pointwise the quotient tends to zero. Dominated convergence forces m'_n(0+)=0. This condition is sufficient, not necessary. Finite second moment is stronger: differentiating twice gives m_n''(0)=-∫t²dμ_n and the ordinary integer correction

    exp(z) H_n(y)
      = 1/(2sqrt(n)) [M_0 - (4M_2+M_0)/(8z) + o(1/z)],
    M_j=∫t^j dμ_n.

For every fixed order r, finiteness of the 2r-th absolute moment justifies the even Taylor expansion of m_n through u^(2r) and integrated Watson asymptotics; all algebraic fluctuations then through that order are integer powers. All moments finite implies a full integer-power Poincaré expansion, not necessarily its convergence and **not** that the integer corrections vanish. The D379 harmonic equation would additionally force every integer coefficient to vanish. The weaker condition can decide the half-order question without proving harmonicity.

**Sharp failure mechanism.** For a>0 take the signed real measure with density a/[π(t²+a²)] minus one atom δ_0. Its total mass is zero (unchanged leading coefficient); its cosine transform is exp(-a|u|)-1, so m'(0+)=-a, and its half-order coefficient is exactly -a/(2πn). Reversing the sign gives the opposite shift. Individual t modes have only integer inverse powers, but the high-t tail t^(-2) generates a square-root term. This exercise is a single-Fourier-sector spectral representation, not by itself a globally modular function; D361 MODULAR supplies the latter kind of counterexample. The first absolute moment diverges in the Cauchy example.

## 3. Actual normalization costs an exponential

Smoothness, ordinary Sobolev bounds and finite unweighted L² spectrum do not justify finite M_1. The Fourier coefficient can grow like exp(π|t|/2) even for an L²-normalized eigenfunction.

An elementary independent bound for the discrete sector follows by restricting its norm to the embedded strip 1≤y≤2,

    1 ≥ |a_j(n)|² ∫_1² |K_it(2πny)|² dy/y.

At fixed n and large real |t|, uniformly on this interval, K_it(z)=Re[Γ(it)(z/2)^(-it)]+O_n(|Γ(it)|/|t|). This follows from the two convergent I-Bessel series and |(1+it)_r|≥|t|^r. Since ∫_1²cos²(t log y+phase)dy/y=(log 2)/2+O(1/|t|), the integral is bounded below by c_n|Γ(it)|² for sufficiently large |t|. The identity |Γ(it)|²=π/(|t| sinh π|t|) gives |a_j(n)| ≲_n sqrt(1+|t|) exp(π|t|/2). The Eisenstein normalization explicitly has |Γ(1/2+it)|^(-1)=sqrt(cosh πt/π), and the reciprocal zeta on Re(s)=1 costs at most logarithmic power ([Cully-Hugill–Leong](https://arxiv.org/abs/2312.09412) or references there). Neither factor may be silently set to 1.

A sharper **joint** bound is already available: the Kuznetsov asymptotic quoted in [Nordentoft–Petridis–Risager (10)](https://doi.org/10.1007/s40993-022-00320-1) gives, for dyadic T≥1, fixed n and every ε>0,

    Σ_(T<t_j≤2T) |a_j(n)|²/cosh(πt_j)
     + (1/4π) ∫_(T≤|t|≤2T) |a_t(n)|²/cosh(πt) dt
      ≲_(n,ε) T^(2+ε).

Define B_H(T) as the same shell sum/integral of exp(π|t|)|c|² (not the charge-weighted coefficients). Cauchy-Schwarz on the joint discrete and continuous spectrum gives

    ∫shell |t|^r d|μ_n| ≤ C_(n,ε) T^(r+1+ε) sqrt(B_H(T)).

Therefore any p>2r+2 for which Σ_j exp(π|t_j|)(1+|t_j|)^p |c_j|² plus the corresponding continuum norm is finite suffices for moment r. First moment needs p>4; second p>6. For finite spectral cutoff the first moment is trivially finite but the cutoff must be controlled uniformly, not taken before the y→∞ limit.

For the residual background source A=L H the spectral weights acquire λ=1/4+t². Thus, for r=1, **any** positive δ such that

    || (1+L)^(δ/4) exp((π/2)sqrt(L)) A ||_L² < ∞

is sufficient for F_n to have no half-order term. This follows since B_H(T)≤T^(-4)B_A(T) and ε can be chosen below δ/2. It does not require A=0. If the physical amplitude is expressed as a local background derivative only after matching, one must identify A with that physical soft insertion in the common frame; it is not justified by fixed-vacuum sewing alone.

A concrete analytic-vector criterion for the same norm: if A∈Dom(L^r) and for all nonnegative integers r,

    ||L^r A||₂ ≤ C (2r)! / R^(2r),     R>π/2,

then for s<R the norm of cosh(s sqrt(L)) A is finite via its power series and monotone spectral cutoff; between π/2 and R choose s to absorb any polynomial factor. Equivalently, a bounded Hilbert-space complex continuation of the auxiliary modular wave cos(s sqrt(L))A to imaginary times beyond π/2 is sufficient. This is not a claim that ordinary real analyticity implies that strip radius, particularly on a noncompact cusp. [Krötz–Opdam](https://doi.org/10.1007/s00039-008-0684-5) discuss crown-domain analytic extensions of automorphic eigenfunctions, but not this physical source or its critical boundary norm. D361's H_(1/2) is smooth, real analytic, L², and preserves all leading weak-coupling and perturbative data; it has H_1=y^(-1/2)e^(-2πy)(1+o(1)). Thus its source necessarily fails the critical norm above, whether by non-finite measure or loss of first absolute moment. No direct spectral inversion of that global counterexample is claimed.

## 4. A testable physical class: exact radial BPS source, not arbitrary positive pole weights

In the primitive string-charge orbit x_γ=y/|p+qτ|², as used in D361 (and fixed by [Schwarz hep-th/9508143](https://arxiv.org/pdf/hep-th/9508143)), suppose the **residual source**, not merely the leading amplitude, can be derived as

    A(τ)= Σ_(Γ∞ \ SL(2,Z)) h(Im(γτ)).

The single scalar radial seed must be universal and independent of τ except through that argument. Include any required finite subtractions separately. Under absolute convergence and L² bounds, unfolding gives <A,u_j>=0 for all cusp forms because their constant Fourier modes vanish. The Eisenstein projection is

    c_A(t) = ∫_0∞ h(y)( y^(1/2-it) + conjugate(φ_t)y^(1/2+it)) dy/y².

Thus it is two Fourier transforms of a single f(s)=exp(-s/2) h(exp(s)), s=log y, with the scattering coefficient of unit modulus. If f is holomorphic with uniformly integrable contours shifted to Im(s)=±a for some a>π/2, with no closing-edge terms, the transforms decay as exp(-a|t|). This is enough for every finite spectral moment of H. The pole locations alone cannot establish a universal seed: D361 reweights the primitive charges by other global modular functions and deliberately evades this hypothesis.

For a positive-mass resolvent class this can be checked without analytic continuation in the interacting amplitude. Assume

    h(y) = ∫ y^α/(1+M y)^β dσ(M),      α>1, β>α-1/2.

σ is a finite signed or complex measure on M>0. Require ∫ M^(-(α-1/2+ε)) d|σ| finite for some 0<ε<β-α+1/2. This ensures the needed L² and Mellin bounds: h(y)=O(y^α) at small y, h(y)=O(y^(1/2-ε)) at large y. The nonidentity primitive terms at cusp height y≥1 sum to O(y^(1-α)): bound each displaced horizontal row by its maximum plus its line integral, then sum the q-row with q^(1-2α). The L² requirement follows. Mellin and Fubini now give an explicit seed contribution to c_A,

    B(α-1/2-it, β-α+1/2+it) ∫ M^(-(α-1/2-it)) dσ(M).

The second term with conjugate φ_t has the reversed sign of t. Both Gamma factors jointly decay exp(-π|t|) times O((1+|t|)^(β-1)); the M integral is bounded uniformly in t by the stated moments. This satisfies the critical norm with any polynomial weight. This class represents products/sums of simple Euclidean massive resolvents with an absolutely controlled universal mass distribution; no sign positivity of σ is needed.

**Physical decision to make in a dual calculation:** Can a complete common-subtraction mixed D3 source or M5/toroidal representation be reduced to this universal single-orbit class (or sum of finite eigenmodes plus it)? Are there genuine multi-vector, angle-dependent primitive charge products or threshold/contact terms not included? Does the mass distribution meet the uniform moment estimate? If yes, the physical half-order vanishes by this route even without a direct proof that the source is zero. If only the leading BPS spectrum or individual massive propagator is known, the hypothesis is not yet justified. LSWY's protected coefficients are examples where a Laplace equation already determines the modular form, but that protection cannot be transferred simply by comparing modular weights: see [LSWY §§3.1–3.3](https://arxiv.org/pdf/1503.02077). The D379 and D390 microscopic tests still matter.

## 5. Optional global sign diagnostic

With F modular, no interior poles, F_0=Ay+B log y+O(1) and controlled differentiated remainder, Stokes on the truncated fundamental domain gives ∫ΔF dμ=A (paired modular edges cancel, upper boundary flux F_0'(Y)→A). The domain area is π/3. Hence if A=2π⁵/3, the mean of ΔF is 2π⁴, exactly the proposed anomaly coefficient. If the **subtracted residual** ΔF−2π⁴ could be proved sign-definite pointwise by a protected norm, it must vanish globally, and under moderate growth the full harmonic protection follows. A sign on ΔF itself does not suffice. Ordinary optical-theorem positivity does not establish a sign on the residual six-point source; D361 makes that distinction physically. This constraint is a global normalization/consistency test on a proposed signed source rather than a replacement for calculation.

## Reproduction and scope

Run python check_macro_bootstrap.py. It checks the Fourier/Bessel cusp coefficients in finite and Cauchy spectral examples, the normalization constants in the Mellin Beta transform, and a discrete strip norm lower bound where the real-order oscillations matter. Primary mathematical ingredients are standard; their application as a falsifiable D3 half-order criterion is the point. No claim of a new general automorphic theorem, physical spectral positivity, determination of the actual D3 coupling, or specialist review.

## 6. Link to the independent fixed-determinant M5 shape calculation

The parallel [M5 task](MACRO-M5.md) supplies a particularly concrete test of the radial source hypothesis. In its conventions t>0 is fixed at fixed determinant, the two unimodular matrices are G_z and G_τ, and the shape cell T is an ideal triangle of area π, three modular fundamental domains. Its Gaussian theta sum is

    Θ(t,z,τ)=Σ_(Q∈Mat₂(Z)) exp(-πt tr(G_z Q G_τ Qᵀ)).

This is the shape-integrated torus lattice calculation, not yet the complete physical regulated M5/IIB source. For constant shape weight, independent unfolding gives the rank-one result from primitive vectors plus their integer multiples. Writing Q=a bᵀ with a primitive modulo sign removes the rank-one redundancy, then unfolding a to the cusp gives 3/(πt)∑_(b≠0)(bᵀG_τb)^(-1) (zero-mode divergence regularized). Its nonzero Fourier modes are those of the regularized E₁ and are 6 σ_(-1)(|n|) e^(-2π|n|y)/t, as in the parallel calculation.

Rank two really is modulus independent at constant weight **on the entire shape domain**. For full-rank Q with |det Q|=N, A=Q G_τ Qᵀ/N is positive unimodular. Congruence identifies its associated point in H. The trace tr(G_z A)=2 cosh d(z,w), with w the corresponding center (using inverse matrix convention if needed). Left SL(2,Z) acts freely on full-rank Q, but ±Q share a Gaussian, so unfold each left orbit to twice the hyperbolic plane integral. This integral in geodesic polar coordinates is

    2π ∫_0∞ exp(-2πtN cosh r) sinh r dr = exp(-2πtN)/(tN).

Row HNF labels left orbits by index-N sublattices of Z², σ₁(N) of them per orientation. Both determinant signs and the shape domain factor of three give total

    I_rank2 = (12/t) Σ_(N≥1) σ₁(N) exp(-2πtN)/N.

This is exactly τ-independent at fixed positive t. Regulator or shape weight breaking full congruence invariance would invalidate this argument. In particular a nonconstant shape weight q, extended from T by triangle permutation symmetry to a piecewise modular weight, appears **inside** the unfolded integral. It is then a radial convolution of q with center w, not a uniform number; at t→∞ the N=1 kernel localizes on w and recovers the nonconstant q value, modulo the relevant modular/reflection identification. Thus constancy of the Gaussian rank-two result cannot eliminate weighted rank-two physical terms.

More sharply, the rank-one boundary analysis identifies a candidate macroscopic *surface term* that subsumes the individual microscopic corrections. Write z=u+iv, and on u=0 factor the Gaussian into Θ₁(t/v,τ)Θ₁(tv,τ). Poisson resummation gives

    Θ(t,iv,τ) = (y/t) Σ_(a,b,c,d∈Z)
        exp(-πy(Pv+Q/v)) exp(2πix(ab+cd)),
    P=a²/t+t d², Q=c²/t+t b².

For charge ab+cd=1, Cauchy gives PQ≥1. Equality forces (a/√t, d√t) and (b√t,c/√t) positively proportional. Their component products ab,cd are nonnegative integers summing to 1; the zero product forces both paired components to vanish. This leaves precisely four solutions (ab=1 with c=d=0 or cd=1 with a=b=0, both signs) for **every** t, including special rational t². The saddles are v=t or 1/t. Above the equality value, at fixed t there is a positive gap (a bound on PQ bounds each vector's integral components because both norms have a positive minimum); the infinite sum is exponentially controlled by its Gaussian factor.

For a controlled hyperbolic outward normal derivative f(v) of the weight at this side, continuous at those saddles and of at most polynomial growth/decay, the charge-one edge flux has leading behaviour

    ∫_0∞ f(v) Θ_1(t,iv) dv/v
      ~ (2/t)( f(t)+f(1/t) ) sqrt(y) exp(-2πy).

Indeed each saddle integral with f fixed is 2f(v*) K₀(2πy), asymptotic f(v*) exp(-2πy)/sqrt(y); multiply y/t and the two signs for each saddle. This includes f(v)=A v+B/v exactly via K₁.

Suppose the complete weight w is permutation symmetric, its shape equation has the form (Δ_z−λ)w = source with no enhanced sqrt(y)exp(-2πy) term **after full matched shape integration**, and Θ satisfies Δ_τ Θ=Δ_z Θ. Integration by parts on T then gives minus three identical edge fluxes (normal derivative of Θ vanishes at the reflection edge), with charged cusp end-caps vanishing under the stated fixed-t polynomial bound. The potentially nonzero half-order coefficient in ∫_T w Θ is

    -3 [ f(t)+f(1/t) ] / (πt),

since Δ_τ on y^(-1/2) exp(2πiτ) contributes 2πsqrt(y)exp(2πiτ). This coefficient is in the shape integral's own units, not the normalized physical c_half. For q=(l₁²+l₂²+l₃²)/V², l₁=V(1-u)/v, l₂=V(u²+v²-u)/v, l₃=Vu/v; independent differentiation gives (Δ_z−6)q=6 and f(v)=2(v+1/v). The preceding general edge rule yields exactly −12(1+t^(-2))/π. This sharpens the physical macro target: derive the **total** shape weight/contacts/counterterms and its oriented edge flux at the two reciprocal saddles. A compensating term could cancel the edge flux without zeroing every diagram. Do not use this formula when extra enhanced interior source or nonuniform small-torus UV regions have not been controlled. The constant rank-two proof is an exact fixed-determinant result, whereas the weighted-edge obstruction shows why primitive spectrum alone does not decide the interacting physical answer.
