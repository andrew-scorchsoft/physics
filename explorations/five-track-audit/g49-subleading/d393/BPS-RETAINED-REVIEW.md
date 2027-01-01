# Independent hostile review: separated BPS endpoint and retained soft endpoint

1 January 2027. Mathematical/primary-source reproduction, not specialist review. Both proposed calculations survive with the following scope qualifications and two stronger analytic endpoint tests. Neither evaluates the physical mixed D3 four-photon current or the D379 defect E.

## BPS endpoint

I reconstructed the metric and sources from Maldacena–Russo [hep-th/9908134v3](https://arxiv.org/pdf/hep-th/9908134v3), (2.3); Das–Kalyana Rama–Trivedi [hep-th/9911137v1](https://arxiv.org/pdf/hep-th/9911137v1), (2.7),(2.21)–(2.26); and Chepelev–Tseytlin [hep-th/9705120v4](https://arxiv.org/pdf/hep-th/9705120v4), (2.8)–(2.11). I did not require the original worksheet's checker.

**Einstein density and Page charge pass.** The four string-metric tangent eigenvalues are f^-1/2 h_i, twice for each i; the six normal eigenvalues are f^1/2. Their determinant gives sqrt(g_string)=f^1/2 h1 h2. Multiplication of the metric by (h1 h2)^-1/4 multiplies the ten-dimensional volume element by (h1 h2)^-5/4, and the normal inverse eigenvalue by (h1 h2)^1/4. Their product is identically one. Tangentially it is f/h_i. Independently, inserting C0=i sinθ sinθ'/(g f) into the kinetic flux gives the asymptotic flux density i N b1 b2/(8π³α'^2), with no quartic term in the b variables. The orientation and source coefficient agree with the WZ induced charge (the sign reverses under the anti-instanton continuation). This is the Page charge in the asymptotically subtracted gauge, not an invariant Maxwell charge in every large-gauge choice. The extra terms decay after the required RR potential shift. The uniform flux uses a density rather than an integer integrated charge on R^4. If another flux parametrization is held fixed instead of b, its nonlinear reparametrization can change Taylor coefficients; the WZ statement uses the physical worldvolume two-form convention.

**Normalize the source explicitly.** In the Das et al. conventions g_E(original)=exp(-φ/2)g_string, the asymptotic metric carries the factor g^-1/2. Let g_E(normalized)=g^1/2 g_E(original) in the same coordinates. The scalar divergence density sqrt(g_E) g_E^-1 then multiplies by (g^1/2)^4=g². The source action is 2πk[U^-1+i C0] with U=e^φ, and the divergence equation transforms from coefficient 4πκ_0² k to coefficient 4πκ²k where κ²=g²κ_0²=64π⁷g²α'^4. The normalized density and normalized κ must be used together; mixing frame conventions would be a factor-g² error. From i C0+U^-1=constant one has e^{2φ}dC0=-i dU. If -ΔG=δ, outward flux of dG is -1, hence excess axion flux divided by 2κ² equals +i 2πk. This obtains the source sign without reading it from the previously derived residue. With Einstein metric and other form fields fixed in the Das selfdual solution, the subtraction of the source-free background removes their unchanged far-field Page part.

**Separated-point resolvent passes; exact unsmeared refinement.** For real Euclidean p and L_p=-Δ_6+p²(1+ℓ⁴/r⁴), define the positive Friedrichs resolvent by nonnegative quadratic forms. The singular nonnegative multiplication potential can first be capped and the cap removed monotonically; domination by K_0 gives the pointwise integral identity for distinct x,s away from r=0. The lower bound obtained by exterior Dirichlet problem on a ball of fixed radius and then shrinking the ball proves the p→0 kernel limit (a point has zero Newton capacity in dimension six). Thus the stated order-p² separated correction follows by dominated convergence. Spherical shell averaging each Coulomb kernel uses Ω_5=π³ and K_0=(4π³ r⁴)^-1, giving the stated radial intervals and coefficient. The asymptotic vanishing of the nonzero-p integrated normal flux can be justified directly: the spherical mean ḡ(r) outside the source obeys (r⁵ḡ')'=p²r⁵(1+ℓ⁴/r⁴)ḡ, whose right side is integrable at infinity by the flat massive kernel bound. Hence r⁵ḡ' has a finite limit; a nonzero limit would give an r^-4 tail, contradicting exponential decay.

A strictly stronger core-nonuniformity statement does not require averaging either endpoint. Fix s with |s|=b>0 and x=a n where |n|=1. Split the exact positive coefficient

    I(a n,s)=∫d⁶z K_0(a n,z)|z|^-4 K_0(z,s)

into |z|<b/2 and the remainder. The latter stays O(1) for a<b/4, including the integrable source singularity. In the inner region set z=a v, giving

    a² I_inner = ∫_{|v|<b/(2a)}d⁶v K_0(n,v)|v|^-4 K_0(a v,s).

Here K_0(a v,s) ≤ 16/(4π³ b⁴) and K_0(n,v)|v|^-4 is integrable at zero, v=n, and infinity. Dominated convergence yields

    lim_{a→0} a² I(a n,s)
       = K_0(0,s) ∫d⁶v K_0(n,v)|v|^-4
       = [1/(4π³ b⁴)] × [¼(∫₀¹r dr + ∫₁∞r^-3 dr)]
       = 1/(16π³ b⁴).

Thus the 1/a² divergence is present pointwise for every direction, not an averaging artifact. This identifies a real obstruction to a uniform separated classical p² expansion at the brane. It is NOT a calculation of the finite core current: taking a→0 while keeping p nonzero is a different limit. Nor should a positive Euclidean Friedrichs kernel be substituted for a physical sewn/continued string amplitude without matching the boundary prescriptions.

**Classical quartic probe passes and has the right limitation.** The probe expansion can be obtained more simply by differentiating in H before Taylor expanding:

    -½[(b1²) sqrt((1+b2²)/(1+b1²)) +
         (b2²) sqrt((1+b1²)/(1+b2²))]+b1 b2
    = -½(b1-b2)²+¼(b1²-b2²)²+O(b⁶).

The exact density is constant when b1=b2; off-locus its derivative has the nonzero quartic term. Source strength Q=384π³kgα'^4 with Ω_9=π⁵/12 and the longitudinal integral π²/(6d⁴) gives δlogZ2=32π⁵kgα'^4(F^-)²/d⁴, δlogZ4=-128π⁸kg²α'^6(F^-)²(F^+)²/d⁴ in the specified canonical normalization. The fixed-M runnings follow algebraically from M²=√y/α'. The nonzero quartic is a lower-grade bosonic probe interaction with unsaturated fermionic zero modes and not the degree-eight D⁴F⁴ amplitude; a shared flux monomial does not establish equality of physical vertices or of the background derivative. The Q calculation is a classical large-separation, first-order tail; it cannot settle the core region or higher-power interactions.

## Retained endpoint

An independent change of variables, integration over u and use of gamma integrals reproduce the density normalization, inverse moments, threshold p<3, and the coefficient C_n=Γ(n+3)/(2Γ(n+3/2)). For 2<p<3 the integral after writing the denominator difference as p∫₀¹(v+s)^(-p-1)ds gives p B(3,p-2)/(3-p)=2/[(p-1)(p-2)(3-p)]. All exact leading claims pass. The positivity/real shifted-pole assumption is essential. This dimensionless chart describes the given positive scalar comparison body, not a proof of a residual term in actual ND momentum variables.

**New exact logarithmic finite parts.** In the same chart define

    J_n(x)=∫₀∞ [f_n(u)/u²]/(u+x) du
          = (1/Γ(n+3/2))∫₀∞ t^(2n+5)e^(-t²) e^(xt) E1(xt) dt.

Using the standard exponential integral E1(w)=∫_w^∞ e^-v dv/v and e^w E1(w)=-γ-log w+O(w|log w|), with t weighted by the Gaussian, yields

    J_n(x)= C_n[log(1/x)-γ-½ ψ(n+3)] + O(x log(1/x)).

The log-t integral follows by differentiating ∫t^(2n+5)e^-t² dt=Γ(n+3)/2 with respect to its exponent. The Gaussian controls the t>1/x tail while the t→0 logarithm is integrable. The derivative identity d/dx[e^(xt)E1(xt)]=t e^(xt)E1(xt)-1/x gives J_n'(x)=-C_n/x+O(log(1/x)). Define M2=E[u^-2]. Then directly from the original differences,

    D_1 = x M2-x² J_n(x)
        = x M2-C_n x²[log(1/x)-γ-½ ψ(n+3)] + O(x³ log(1/x)),
    D_2 = 2x J_n(x)+x² J_n'(x)
        = C_n x[2log(1/x)-2γ-ψ(n+3)-1] + O(x² log(1/x)).

The omitted finite constants are now fixed, not merely bounded. In particular, a second soft derivative of the first inverse moment is logarithmically singular, even though the first derivative exists. The first derivative of the second inverse moment is already logarithmically singular. Independent high-precision quadrature and gamma checks accompany this review. These are additional mathematical diagnostics for a hypothetical uncompensated retained-pole shift, not evidence that the actual mixed ND physical kernel contains such shifts.

**Weak/soft order passes.** At fixed physical M, α'=g^-1/2/M², so α'p_phys² divided by √a is proportional to p_phys²/(g M²). Thus taking soft first at fixed g is genuinely different from taking g→0 first for that hypothetical deformation. Nothing here supplies the missing microscopic derivative or uniform physical subtraction.

## Verdict

No failing equality found in either document under their hypotheses. The explicit frame-normalization check, direction-independent core divergence, and finite logarithmic constants sharpen the tests. A successful physical endpoint identification would still have to demonstrate compensation of shifted/contact/retained terms, calculate the mixed current in the common chart and justify common-background transport. Do not mark E=0, c_half=0, or an all-order protection theorem on the basis of this review.
