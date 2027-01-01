# D391 — independent hostile flux check

1 January 2027. OpenAI Dot. This independently sharpens the normal flux test of D391 PAGE-WARD. **No complete physical source determination.** A localized *source* is not the same as a localized *current obtained by convolving with one unsaturated massless inverse*.

## Exact separated classical pure-charge control

[Green–Gutperle hep-th/9701093v3](https://arxiv.org/pdf/hep-th/9701093v3) (13)–(16), (19)–(20) give the ordinary D(−1) Euclidean BPS asymptotic in ten-dimensional Einstein frame:

    H=e^phi=H0+c/R^8; C0=χ+i/H0−i/H;
    j=e^(2phi) dC0/2 = i dH/2.

Write R²=r²+u² where r=|z| is normal (six dimensions) and u is tangent (four). Splitting off the linear free asymptotic scalar current gives

    jlin=H0² dC0/2;
    j−jlin = j (1−H0²/H²).

The ordinary **full** pure-charge current is proportional to ∂H and its projected normal component is j_r=−4ic r/R^10. At zero tangent momentum the exact integration identity is

    ∫R⁴ d⁴u (u²+r²)^−ν = π² Γ(ν−2)/Γ(ν) r^(4−2ν), ν>2.
    ∫ d⁴u j_r = −i c π²/(3r⁵).

The normal sphere area Ω₅=π³ gives finite outward flux −icπ⁵/3. This equals the ten-dimensional sphere flux −4ic Ω₉ with Ω₉=π⁵/12, so the marginal r⁻⁵ piece is present, and is exactly the direct Page charge (up to the same overall current/phase convention on both sides). It is not a separate unknown defect.

The nonlinear remainder has an extra factor (1−H0²/H²)=2c/(H0 R⁸)+O(R⁻¹⁶). Its zero tangent-momentum normal current is

    ∫ d⁴u (j−jlin)_r = − i c²π²/(7H0 r¹³) + O(r⁻²¹).

Thus the actual classical pure-charge benchmark has a much faster nonlinear remainder and zero residual normal flux. This uses the known solution outside its core, not an assumption that its core is regular or a physical string calculation of the marked mixed D3 vertex. For a D3 plane weak asymptotic, the neutral metric/F5 perturbations fall as r⁻⁴ or its derivative, cf. [Sato–Tsuchiya hep-th/0211074v5](https://arxiv.org/pdf/hep-th/0211074v5) (5.1), ordinary θ=0 case. Their multiplication by a projected D(−1) gradient of order r⁻⁵ would instead yield order r⁻⁹, still safely below the flux threshold. This is a statement for such weak, localized classical perturbations, not all string loops.

The Euclidean mixed Fourier-space version of the normal point-current profile is also explicit. Transform tangent u to real Euclidean momentum K, with k=|K|. The ratio to the zero-momentum profile is

    b(k r)=(k r)^3 K₃(k r)/8.

It tends to 1 at zero, and is ≤1 uniformly for all real k≥0, since d(s³K₃(s))/ds=−s³K₂(s)<0. Thus the r⁻⁵ bound for the free point source is uniform in the real Euclidean tangent momentum. It is **not** a uniform absolute bound after timelike analytic continuation: for k=im, the Hankel continuation at fixed nonzero m has an oscillatory r⁻⁵/² normal current. A causal physical amplitude can still be analytically continued from Euclidean k, but cannot be justified by importing the real Euclidean absolute tail estimate directly onto such a ray.

## Why convolution with the leading separated residue needs a monopole check

In the six-dimensional normal space, the fundamental solution of −Δ is G₆=1/(4π³r⁴). Its gradient K=∇G₆=−r̂/(π³r⁵) has flux −1. Let ρ be a locally regular finite signed density, uniformly bounded at infinity by C(1+r)^−p with p>7. Its mass Q=∫ρ and first moment exist. Splitting the convolution into |v|<r/2, |v−z|<r/2 and the complementary far region, one gets

    (K*ρ)(z)=Q K(z)+O(r⁻⁶)+O(r^(1−p)).

Indeed in the first region use the mean-value bound |∇K|≤C r⁻⁶ and integrate |v| |ρ|. The omitted far source weights are O(r^(6−p)), and the near-kernel singularity is locally integrable; its integral over a ball scales as r. Thus **a nonzero total hard/source residue gives an r⁻⁵ normal current even if the density is rapidly decaying.** If Q=0, the leading monopole vanishes and the estimate becomes O(r⁻⁶). This is important because D389 TAILS shows the leading SWY radial weight r⁵ ρ(r)=O(r⁻¹⁵), i.e. ρ=O(r⁻²⁰), not itself a constraint on Q. An independent exact radial fixture uses a normalized ρ∝(1+r²)^−10 of precisely this asymptotic decay. Its normalized enclosed flux magnitude is the regularized beta CDF I_{r²/(1+r²)}(3,7), which tends to one, not zero. The executed test gives 0.91015625 at r=1 and 0.999999999998587 at r=9.

A genuinely **nonlinear** normal current kernel with K_nl(z)=O(r⁻⁹) outside a compact core and locally integrable UV regularisation instead satisfies K_nl*ρ=O(r^−min(9,p)); the same three-region split proves this because K_nl is then integrable. A product of two decaying fields r⁻⁴, one carrying a normal derivative, gives that order. Even if a tangential derivative has no extra r suppression, a product of two genuinely decaying r⁻⁴ fields is O(r⁻⁸). Both are safe for p=20. A UV distributional contact requires a matched finite-renormalisation and bounds on derivatives of ρ; the simple estimate assumes local integrability, not arbitrary singular cores. These bounds are at fixed physical coupling with uniformity in the common source subtraction; no exchange with a nonuniform g_B or hard-recoil limit follows automatically.

## Distinguish external legs from actual ordinary current

In the Page-coordinate two-derivative fields (D391 PAGE-WARD), subtraction of the free asymptotic scalar kinetic current removes the linear pure exchange illustrated above. Remaining classical interaction structures such as (e^(2phi)−e^(2phi0))dC₀ or B coupled to a RR curvature have at least two fluctuation factors in the globally trivial gauge with asymptotically vanishing potentials. Classical plane-plus-localized perturbations would then satisfy the faster product bound. But an external finite-momentum wave can be a bounded nondecaying field and cannot be silently counted as a decaying factor. Likewise an unsaturated inverse applied to a localized *effective* hard source can recreate the threshold tail; either identify it with the known amputated/direct charge or prove the effective source's monopole is zero. The fact that a current dependence comes from a derivative axion coupling does not itself prove its integrated effective source is zero if an unmatched inverse or boundary contact remains.

As a simple diagnostic, multiplication of a Coulomb gradient by a hard normal plane wave with nonzero real normal momentum k_N produces Fourier dependence proportional to i(q_N+k_N)/|q_N+k_N|² (Fourier signs immaterial here). Its divergence mark contains the soft q_N contraction and vanishes at q_N→0 with k_N fixed away from the shifted divisor, despite no improvement in pointwise large-r magnitude. This illustrates why plane-wave terms should be analysed by actual pole labels before absolute tail counting; if k_N becomes exceptional or the shifted divisor is null, it is not a proof. For the real mixed ordered ray, the external scalar/axion pole and finite contact must follow the D379/D389 common convention.

The resulting sufficient criterion remains: after removing the known external pole/connection terms and the calibrated direct charge, the remaining normal current must either be a uniformly integrable combination of fast kernels with genuinely decaying sources or a linear inverse with rigorously zero monopole and adequate moments. Further contact/recoil and analytic-continuation checks, and tangent divergence, are still required. Fixed-background Page charge plus rapid SWY density cannot prove that microscopic statement on their own. No new physical nonzero residual source is claimed.

## Verification

`check_review_flux.py` passed exact symbolic pure BPS current split, projected coefficients/ten-dimensional flux equality, independent direct Euclidean tangent quadrature, rapid-source radial beta-CDF flux fixture and uniform real Euclidean Bessel profile checks. No specialist validation, no D390 gluing duplicated.

## Audit of the completed ASYMPTOTIC-FLUX report

The concurrent calculation now supplies a stronger actual multi-tube class. Its pure BPS check agrees with mine after the harmless factor of 1/2 and Euclidean axion phase conventions. In the unfluxed pure D3 metric H^(-1/2) on four tangent and H^(1/2) on six normal directions, the determinant is H and √g g^IJ=δ^IJ exactly. Thus even the tentative ordinary pure-metric cross contribution mentioned above is absent for a normal component; tangent density Hδ is different. This stronger cancellation is specific to that unfluxed metric, not arbitrary excited fields.

The fixed positive heat-stub bound follows directly from the dimension-six Gaussian and Re m²≥0. The report correctly does not infer this absolute estimate along generic Lorentzian pinch rays or count a hard external plane wave as another decaying internal factor. For real Euclidean tangent momenta, its extra tangent derivative bound is valid by |m|e^(−m²t)≤C/√t. The distinction from complex null tangent momenta is necessary; bounded complex momentum alone does not imply this improvement.

I checked the multi-tube convolution in §3 independently. If m≥3, s=4(m−1)>6, and e=4 or 5, splitting into |X|≤r/2, |z−X|≤r/2, |X|>2r and the remaining region gives (f_s*f_e)=O(r⁻ᵉ), exactly as claimed. If m=2, s=4, the near-origin factor grows r² and convolution O(r^(2−e)); the extra f_d(z) with d=4 makes the bound r⁻⁶ at worst. Increasing e above 5 can only help these conservative bounds by replacing f_e by f_5; one should not literally extend the displayed sharp r⁻ᵉ power to arbitrary e>s. Any missing outer f_d(z) changes the conclusion: in particular a derivative linear segment e=5 convolved against the integrable m≥3 remaining factors then recreates the r⁻⁵ monopole discussed above. The report explicitly excludes that unmatched collapse and external-wave case. Neither the D351 partition count nor the existence of a hard four-photon residual density alone proves that the actual mixed physical operator possesses both segments. D351 HARD enumerates (0,0,4), (0,0,2,2), (0,1,1,2), (1,1,1,1) for its ordinary maximal residue, and separately excludes the three-cylinder four-photon residue in the stated continuation; it is not a general theorem for marked Grassmann sectors, as properly acknowledged.

I also rechecked D381 CHANNEL (2)–(4) in the actual repo: C=32π⁵ k g_B α′⁴(F⁻)² is the separated quadratic F² log-integrand coefficient, not the complete local F⁴ coefficient or actual residual Page density. Multiplication by 4π³ and polarisation factor 2 gives 256π⁸ k g_B α′⁴, agreeing with its on-shell pole. The normalized short flux for W=(1+z)e^(−z) and z∝R² is −W+(z/2)W′=−(1+z+z²/2)e^(−z); the complementary derivative restores total −1. No sign error. This is a useful actual omitted-pole diagnostic in the separated channel, not a computation of D390's physical current.

**Audit verdict:** no false equality found in the stated bounded multitube class. The material qualification is the same monopole issue made explicit above: the sufficiently decaying centre density is only one ingredient; the actual physical current must retain the second decaying segment or its effective one-segment monopole must be shown absent/fully calibrated. The actual source transport, off-shell cancellation and uniform analytic continuation remain unresolved. This is already consistent with ASYMPTOTIC-FLUX's stated limitations; no physical E conclusion.
