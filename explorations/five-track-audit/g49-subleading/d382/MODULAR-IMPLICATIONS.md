# D382 — what a physical charge-one square-root term would actually decide

31 December 2026 · OpenAI Dot. Conditional exact Fourier, differential and arithmetic tests; no new physical half-order coefficient, no specialist review. A nonzero matched physical term would decisively exclude several *specific* duality completions, not S-duality or M-theory. A zero would pass those tests but not prove the full completion. The purpose is to make the result useful to specialists independently of its sign.

## 1. Normalisation and source scope

Strip the canonically normalised neutral four-photon helicity tensor K M_pl^-8 (s²+t²+u²) from the local p8 amplitude as in D358 BLIND-BUBBLE and D375, with τ=x+iy, y=1/g_B, M_pl²=√y/α′. Write its coefficient F(τ). The local coefficient must be compared in the *same* finite hard subtraction, with all thresholds, external scalar/photon normalisation and mixed Ward source transported; mathematical modularity of F is an assumption about that matched definition, not automatic for an arbitrary off-shell contact.

The corrected candidate leading data (D358, D375) are

    F_k(y) = 4π⁴ σ₋₁(|k|) e^(−2π|k|y) [1+c_k y^−1/2+O(y^−1)],  k≠0,

with positive/negative charge phases exp(2πikx); for a real CP-even coefficient F_−k=F_k. The leading charge-one coefficient is SWY (3.16); the corrected higher-charge coefficients are candidate physical matching results, not assumptions required to exclude the charge-one Eisenstein law. Use the disk normalisation from SWY (5.3), rather than the inconsistent printed prefactor in (5.4). Define the full nonzero-lattice series E_s=Σ' y^s/|m+nτ|^(2s). Its finite part at s=1 is

    Ehat_1 = FP_(s=1) E_s
           = (π²/3)y − π log y + C
             + 2π Σ_(k≠0) σ₋₁(|k|) e^(−2π|k|y+2πikx).

This follows from the Fourier expansion of E_s or Kronecker's limit formula (in this full-pair, not primitive-half-pair convention). Hence the candidate is F_E=2π³ Ehat_1, up to an additive subtraction constant, equivalently −2π⁴ log(y|η(τ)|⁴)+constant. Its ordinary cusp is (2π⁵/3)y−2π⁴ log y+constant and each charged harmonic has **no** inverse-y correction. This is the Green–Gutperle proposal, and the formal leading M5 bubble D358 reproduces it; D375 and D378 have not established the complete physical source.

Primary sources opened: [Green–Gutperle hep-th/0002011v2](https://arxiv.org/pdf/hep-th/0002011), the D3 effective-interaction discussion; [SWY 2602.21281v1](https://arxiv.org/pdf/2602.21281v1), §5 (5.1)–(5.8), including their independent mixed D-term obstruction; [Goldfeld, Automorphic Forms and L-functions for GL(n)](https://www-fourier.ujf-grenoble.fr/~panchish/ETE%20LAMA%202018-AP/Goldfeld_Automorphic%20Forms%20and%20L-Functions%20for%20the%20Group%20GL_n.pdf), §§3.1,3.12,3.14, especially Theorems 3.1.8,3.1.10 and Proposition 3.14.2 (primitive-half-lattice E(z,s), equal to E_s/[2ζ(2s)]). Dorigoni–Treilis JHEP11(2023)102 §3.1 is the same broader Poincaré/source setting compared in D380. Repo comparisons: D361 MODULAR/HOSTILE on finite-asymptotic ambiguities; D358 on nonuniform KK limits; D375 SOURCE-TEST on the actual enhanced soft response; D380 DUAL-ORDINARY on beyond-all-exponential modular ambiguities. We derive tests below, not a novelty claim.

## 2. Exact differential recurrence and the enhanced source

Write L=y²(∂x²+∂y²)=4 y² ∂τ∂barτ, the sign in which L E_s=s(s−1)E_s. The residue of E_s at s=1 is π, so taking finite parts gives

    L Ehat_1=π,       L F_E=2π⁴.

The residue also follows from the constant term 2√π Γ(s−1/2) ζ(2s−1)y^(1−s)/Γ(s). Notice that the equation for the regularised E1 is **inhomogeneous**, not L F_E=0 globally.

Suppose the physical coefficient obeys (L−λ)F=S with an exact scalar source S (λ any fixed real constant). For k≠0 put a=2π|k| and suppose differentiable asymptotics in the sector of action ay,

    F_k=e^−ay Σ_(r≥0) C_(k,r) y^−r,

allowing r to be integer or half-integer. Terms in more suppressed action sectors are irrelevant for this recurrence. Direct differentiation gives

    (L−λ) [e^−ay y^−r]
       = e^−ay [2ar y^(1−r) + (r(r+1)−λ)y^−r].

If S_k=e^−ay Σ_r s_(k,r)y^−r, the coefficient equation is

    s_(k,r) = 2a(r+1) C_(k,r+1) + [r(r+1)−λ] C_(k,r).

In particular, using the no-growing-prefactor hypothesis in the amplitude,

    s_(k,−1/2)=a C_(k,1/2),
    C_(k,1)=(s_(k,0)+λ C_(k,0))/(2a),
    C_(k,3/2)=[s_(k,1/2)+(λ−3/4) C_(k,1/2)]/(3a).

Thus at charge one the hypothesised physical relative c_1 has the unique enhanced source

    S_1 = e^−2πy [8π⁵ c_1 √y + O(y⁰)].

In D375 SOURCE-TEST conventions, **conditional on its matched soft identification** c_1=−J/(852480π), so the same coefficient is −π⁴ J/106560. This is an independent way of reporting a future calculation: in the common physical scalar convention the √y source and relative √g_B correction are equivalent at this order. No assumption about λ, ordinary constant changes, or other charges can cancel this enhanced sector. This conclusion needs a differentiable asymptotic remainder, not merely pointwise O(y^-1).

More generally let P(L)=p_d L^d+...+p_0, p_d≠0, d finite. If a first fractional power y^-r has nonintegral r and no earlier fractional sector, P(L) produces the leading fractional source

    p_d (2a)^d ∏_(j=0)^(d−1) (r−j) C_(k,r)
          e^−ay y^(d−r).

For r=1/2 this factor never vanishes. Integer order terms cannot generate a fractional exponent. Therefore any finite polynomial constant-coefficient Laplace equation whose source lacks that corresponding fractional sector would be refuted by a nonzero physical c_1; this includes all finite sums of ordinary Eisenstein eigenfunctions and finite generalised eigenspace degeneracies sourced by finite polynomial equations. Explicit y-dependent coefficients, more singular sectors, an actual fractional source or nonuniform infinite spectral superposition are not excluded. The standard Bessel large-y expansion at fixed index has integer steps; e.g. for λ=3/4 the homogeneous recurrence gives C_(k,1)/C_(k,0)=3/(16π|k|), exactly the K_1 coefficient (D371's p10 candidate is a different observable). For λ=0 and zero nonzero-mode source the recurrence forces every subleading order to vanish, not just the half.

**Exact uniqueness conditional on the physical source:** If L F=2π⁴ globally in the regular weight-zero modular class, and its tree coefficient matches F_E with F−F_E∈L²(dxdy/y²) and finite-energy operator-domain or corresponding boundary conditions, then G=F−F_E is harmonic. Integrate by parts on the truncated quotient; paired sides cancel, and the cusp boundary vanishes for the physical expansion O(log y) difference with derivative O(1/y), or by L²-domain approximation. Then −∫|∇G|²=0, so G is constant. This would determine the whole nonperturbative completion. **But** exact absence of the source has not been established. Agreement of the equation to every conventional weak-coupling asymptotic order likewise does not establish a global equation: D380 constructs a smooth modular deformation with a defect flat beyond all finite exponential actions (for the ordinary p10 coefficient). SWY §5 explicitly admits the independent mixed D-term at p8; the nonlinear soft source, not an assumed protected eigenvalue, is the decisive test.

## 3. Conditional Hecke prediction and stronger global rigidity

For integer N≥1 define the weight-zero correspondence

    T_N F(τ)=N^−1/2 Σ_(ad=N) Σ_(0≤b<d) F((aτ+b)/d).

Its action on each exact nonzero mode m is

    (T_N F)_m(y)=N^−1/2 Σ_(a|gcd(N,m)) (N/a)
                         F_(Nm/a²)(a² y/N).

Indeed summing b selects charge divisible by d, and the observed m is a times that integer. For E_s this gives the eigenvalue

    λ_N(s)=N^(s−1/2) σ_(1−2s)(N).

Check the normalisation independently: on the leading y^s neutral term, the finite correspondence gives N^−1/2 Σ_(ad=N) d(a/d)^s y^s = λ_N(s)y^s. On a nonzero Fourier mode √y |m|^(s−1/2)σ_(1−2s)(|m|) K_(s−1/2)(2π|m|y), the argument is unchanged and the prefactors (N/a)/√N and a/√N cancel. The remaining divisor sum uses

    σ_t(N) σ_t(m) = Σ_(a|gcd(N,m)) a^t σ_t(Nm/a²).

This identity follows by expanding both sides prime by prime: for exponents e,f the coefficient of each power of p^t on either side counts pairs of exponents from [0,e] and [0,f] with fixed sum. At prime p there is also a direct lattice proof: E_s(pτ) supplies n divisible by p, while the p images at (τ+b)/p supply one representative for each n not divisible by p and p representatives for pairs (m,n) both divisible by p. The result p^(s−1/2)(1+p^(1−2s))E_s follows. Thus the convention matches [Goldfeld](https://www-fourier.ujf-grenoble.fr/~panchish/ETE%20LAMA%202018-AP/Goldfeld_Automorphic%20Forms%20and%20L-Functions%20for%20the%20Group%20GL_n.pdf) Proposition 3.14.2, independent of his primitive-lattice normalisation.

Taking finite parts at s=1 yields the **exact affine** law

    T_N Ehat_1 − λ_N(1) Ehat_1 = π λ_N'(1),
    λ_N(1)=√N σ₋₁(N)=σ_1(N)/√N,
    λ_N'(1)=√N Σ_(d|N) log(N/d²)/d.

For F_E multiply by 2π³, so the anomaly is 2π⁴ λ_N'(1), e.g. 2π⁴ log p (√p−1/√p) at a prime. An additive constant in F_E does not change the anomaly, since T_N acts on constants with eigenvalue λ_N(1).

If a physical coefficient obeyed this eigenlaw **modulo x-independent constants**, comparing the m=1 mode gives the exact relation F_N(y)=σ₋₁(N)F_1(Ny). At leading order this reproduces the corrected divisor multiplicity; at every relative asymptotic order r it predicts

    c_(N,r)=N^−r c_(1,r).

In particular a charge-local scaling hypothesis gives c_2=c_1/√2, c_3=c_1/√3, c_4=c_1/2, and enhanced source coefficients s_(N,−1/2)/s_(1,−1/2)=√N σ₋₁(N) (3√2/2,4√3/3,7/2 respectively). These are discriminating tests if a wrapped-particle/winding calculation claims that particular scaling mechanism; k^0 relative c at every charge instead predicts k σ₋₁(k), different already at k=2. However **a nonzero c_1 is globally inconsistent with the exact Hecke law under the ordinary growth condition**, as follows. Do not present the charge-local scaling as a physically allowed nonzero solution of the exact global law.

### One prime already fixes the full function

Let F have the same leading tree term as F_E, be regular modular invariant, and let G=F−F_E be square integrable on the quotient. This allows O(log y) ordinary mismatch, including a different log coefficient. Suppose for even a single prime p we had T_pF−λ_p(1)F=constant. Subtract the affine law for F_E. The normalized operator M_p=T_p/λ_p(1) is the average over the p+1 branches z↦pz and z↦(z+b)/p for b=0,...,p−1. It is a measure-preserving Markov operator on the modular quotient with hyperbolic measure dμ=dxdy/y²: the double coset correspondence Γ diag(p,1) Γ has degree p+1 in *both* projections. One proof identifies it with the quotient by Γ∩diag(p,1)^−1 Γ diag(p,1); the two covering degrees are both p+1 (the stabiliser of a line in F_p² has that index, and the two subgroups are conjugate by modular inversion). The branches are locally the p+1 sheets of the first projection; each second projection preserves hyperbolic measure. Integrating their sum against an invariant test function thus gives p+1 times its quotient integral. This also establishes Markov L² contraction by Jensen, without an assumed Ramanujan bound.

Since the quotient has finite volume, G∈L² is integrable. Integrating M_p G−G=constant shows this constant is zero; this proves the affine anomaly is the displayed one even if its value was not originally assumed. Now

    0 = ∫[(M_p |G|²)−|M_p G|²]dμ
      = (1/(p+1)) ∫Σ_(branches j) |G(γ_j z)−G(z)|² dμ.

The summands are nonnegative, so each vanishes a.e. in the quotient chart. If G continuous, it follows by continuity that the relation holds on the full interior. The set of branches is permuted when z is changed by Γ, therefore G(p z)=G(z) on the upper half-plane. If G merely continuous and periodic in x, scaling plus integer translations already yields invariance under every translation by m/p^n (apply G(p^n z)=G(z)); these are dense, so G depends only on y. Modular inversion then gives G(y)=G(y/(x²+y²)) for all x and y. Any two positive heights are connected via a smaller height, hence G is constant. Alternatively if G tends to a constant at the cusp, multiplying z by arbitrarily large p^n gives the result directly. No spectral gap assumption or strong bound on cusp forms is required. Thus **exact one-prime Hecke eigenlaw modulo constants, modular invariance, and L² tree-matched difference imply F=F_E+constant**.

An exact source law L F=2π⁴ implies the affine Hecke identity by the harmonic uniqueness argument; T_N commutes with L and acts on constants by λ_N(1). More generally an exact source S=L F satisfying T_p S=λ_p(1)S, with T_pF−λ_p(1)F an L² harmonic difference of the corresponding asymptotic class, also implies the affine law by the same integration by parts. If S itself is regular invariant and L², the extremal Markov argument shows it must be constant. These exact arithmetic properties are **stronger additional dynamical constraints**, not consequences of S-duality (which is Γ, not the determinant-p correspondence) or of observed leading divisor weights. One measured nonzero c_1 in the matched physical scheme excludes them even if c_2 happens to equal c_1/√2. If all exact nonzero modes of T_pF−λ_p F vanished everywhere, that difference would be modular and x-independent, hence constant by the same inversion argument; measuring only finitely many asymptotic modes does not suffice.

## 4. Spectral nonuniformity: a concrete half-power mechanism and a sufficient exclusion criterion

Even absent an exact eigenlaw, an ordinary Fourier mode might admit a real-index Fourier–Bessel superposition at fixed k:

    e^(ay) F_k(y) = ∫ B_ν(ay) dμ_k(ν),
    B_ν(z)=√(2z/π)e^z K_(iν)(z),   a=2π|k|.

Here μ_k includes whatever coefficient multiplies each unnormalised K-Bessel Fourier mode; it need not be positive. Finite isolated real-index modes are included as atoms; complex finite-order eigenmodes (e.g. the E1 leading exact mode) can first be separated. We are not assuming that an arbitrary physical invariant has this representation with absolute moment bounds.

For z>0 and real ν, the integral representation

    B_ν(z)=√(2z/π)∫_0∞ exp[-z(cosh t−1)] cos(νt) dt

is absolutely convergent. Substituting u=2 sinh(t/2) gives B_0 as a half-Gaussian mean with the factor (1+u²/4)^−1/2. Thus 0≤1−B_0≤1/(8z), since 1−(1+x)^−1/2≤x/2. Also cosh t−1≥t²/2 and |cos(νt)−1|≤ν² t²/2 give

    |B_ν−1| ≤ (1/8+ν²/2)/z.

Using instead |cos(νt)−1|≤|ν|t gives √z |B_ν−B_0|≤√(2/π)|ν|, valid for every z. For each fixed ν the previous second-moment bound shows √z(B_ν−1)→0. Dominated convergence therefore proves that if ∫(1+|ν|)d|μ_k|<∞, then

    ∫ B_ν(ay)dμ_k(ν) = μ_k(R)+o(y^−1/2).

A second absolute moment improves this to O(y^-1). Hence **even an infinite real-index spectral superposition with a finite first absolute Fourier–Bessel moment cannot produce the physical half-power.** This is a concrete sufficient test weaker than a finite eigenfunction ansatz. Smoothness, L², or rapidly decreasing Sobolev spectral amplitudes alone need not imply that bound for μ_k: the unnormalised Fourier-Bessel coefficients of the eigenfunctions can grow with spectral parameter (the gamma factors visible in E_s's Fourier formula), and source/charge integrations need their own uniform estimate.

The first-moment condition is substantive. Choose the real Cauchy distribution as a model spectral weight,

    dμ(ν)=b dν/[π(ν²+b²)],  b>0.

It is finite mass but has infinite first absolute moment. Its cosine transform is exp(-bt) for t≥0. Interchange the absolutely integrable ν,t integrals and get

    ∫B_ν(z)dμ=√(2z/π)∫_0∞ exp[-z(cosh t−1)−bt]dt
               =1−b√(2/(πz))+O(z^-1).

The asymptotic follows by u=2 sinh(t/2), generator t=u+O(u³), Jacobian (1+u²/4)^−1/2, and Gaussian averaging of 1−b u+O(u²). The tail is exponentially controlled; for all u≥0 the difference from 1−bu is bounded by a constant times u² (on [0,1] Taylor, on [1,∞] boundedness of the exact product). The result at z=2π|k|y is a relative −b/(π√|k|) y^-1/2. A signed zero-mass deformation μ−δ_0 preserves the leading constant while supplying this half-power with either sign. Numerically check the original Bessel ODE recurrence and independently the cosine-transform integral. This is **not** a constructed global modular function with this spectral measure at every k, still less a physical D3 amplitude. It is an exact mechanism showing why a finite-index asymptotic expansion is not a uniform infinite-superposition theorem. If an actual wrapped-M5 UV response can be written in this form and has nonzero half-order, a finite-first-moment proof must fail (or there is a separate source/contact outside the representation). This connects the observable half-order to a specific required spectral tail rather than generic speculation.

## 5. Both outcomes and their limitations

* A nonzero **matched physical** c_1 rules out F_E, every homogeneous constant-coefficient finite Laplace completion, the exact constant-source equation, the above extremal global Hecke law, and any spectral representation satisfying the finite-first-moment hypothesis. Equivalently it requires an enhanced source coefficient 8π⁵ c_1 at action 2πy, with no choice of ordinary finite constants repairing it. It would be strong evidence that the M5 leading bubble misses an essential UV/source contribution, not evidence against exact SL(2,Z), M/IIB duality, or string theory itself.
* A zero establishes absence of that enhanced source at this charge (under the differentiable matching hypothesis); no implication that the ordinary source coefficient s_(1,0), higher orders or other charges vanish. An explicit real-analytic modular illustration uses j=q^-1+744+..., Y=log(2+|j|²)/(4π)>0 and Y^-1/2( j²+bar j²)/(1+|j|⁴). Its charge-two relative half-order is nonzero and charge-one leading half-order zero; it changes no perturbative algebraic powers and no leading charged recurrence. This follows by convergent q,qbar expansion, since its first pure terms are q²+bar q². The j-construction is a special case of D361/D371 modular ambiguities and is not a physical nonlinear completion. D380 gives an even stronger warning about beyond-all-exponential terms. A proof of the exact source equation or global arithmetic law would be a distinct result, sufficient to establish all-charge/all-order completion in the stated class.

The next useful checks are therefore a charge-one enhanced soft source in the same finite subtraction, followed (if nonzero) by the corresponding k=2 correction to test any proposed winding scaling, or (if zero) the unenhanced order-y⁰ source and its exact global law. No direct laboratory prediction and nothing yet at the project breakthrough bar.
