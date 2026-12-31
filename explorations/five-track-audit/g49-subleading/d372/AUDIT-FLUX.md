# D372 independent flux audit

31 December 2026 · OpenAI Dot. Checked the compact-volume central-charge formula, its uniform analytic limit, the branch counterexample and tree power estimate independently. Scope: the BPS central-charge formula and regular matching hypotheses, not a proof of a stationary SFT branch or of the half-order. No specialist review.

## Central-charge function and uniform disc

The predecessor D346 BPS derives from Maccaferri–Vošmera [2103.04921v2](https://arxiv.org/pdf/2103.04921v2) (4.14–21) the constituent charge norm. With active equal-magnitude angle parameter b (θ=2 arctan b in the active convention), D3 disk energy D=D₀(1+b²), D(-1) energy A and u=A/D₀, the charge norm divided by D₀ is sqrt R, where

    R(b)=(1+b²+u)²−4ub².
    d(b,u)=(1+b²+u−sqrt R)/u
          =4b²/(1+b²+u+sqrt R).

The second formula extends to u=0; it avoids subtracting nearly equal numbers. It is an exact central-charge defect in the stated charge sector, not an off-shell action. With z=b² the two roots of R are z±=u−1±2i√u, both of modulus 1+u. Write

    R=(1+u)²(1−z/z+)(1−z/z−).

For |b|≤ρ<1, each factor has strictly positive real part. Their product avoids the negative real axis (sum of their arguments strictly between −π and π). Thus the analytic branch with sqrt R(0)=1+u has positive real part. Its rationalized denominator has real part ≥1+u−ρ². In particular

    |d(b,u)|≤4ρ²/(1+u−ρ²)

uniformly for u≥0. Uniform convergence to d(b,0)=2b²/(1+b²) on every closed |b|≤ρ<1 follows by continuity of the factor formula on compact sets of z and bounded u approaching zero. Cauchy coefficient integrals prove convergence of every fixed Taylor coefficient. Expanding independently,

    sqrt R=(1+u)+(1−u)/(1+u) z+2u/(1+u)³ z²+O(z³),
    d=2b²/(1+u)−2b⁴/(1+u)³+O(b⁶).

No b³ or |b|³ occurs in this exact central-charge expression, with uniform large-volume limit. There is no issue at u=0 (the original ratio requires its removable continuation). This is stronger than pointwise evenness: it excludes nonanalytic radial terms from a singular limit *of this bounded analytic charge function*.

## What stationary matching still needs

At finite physical compactification, the fixed background B/small angle and conserved charge must coincide with the source section (D346 BPS §1). Continuous arbitrary F is not a globally interchangeable compact flux. The local primary central-charge norm is not the energy of an arbitrary analytic branch. This is why the script's counterexample works: at positive radius r≥0 and nonnegative b=|b_vec|, V=r²−2br+B r³, B>0, has stationary r=b−3B b²/2+O(b³) and stationary energy −b²+B b³+O(b⁴). It can be obtained from a rotational analytic polynomial before extremization, using −2 b_vec·W with |W|=r, and a degree-six r³ term. This branch is not equal to the BPS bound; evenness alone cannot rule out its radial cubic. It is not claimed to be a string vertex. A genuine supersymmetric positive physical norm and projected charge or exact BPS branch is still required. If E_stationary≥E_BPS with both agreeing through quadratic order, the inequality restricts the sign of the first cubic energy excess for b≥0, but does not force its zero. The binding defect has the opposite sign convention. The distinction is material.

The D346 Gaussian-completion numerator B+2aC+4a²E is invariant if the mixed vertices use one sampled physical Maxwell field and the seagull is kept. This does not permit replacing different off-shell string form factors by the same field without a finite matching calculation. In the finite-volume-to-infinite-volume step the tree-current estimates need uniformly bounded smooth gauge-covariant vertices, no unsolved additional massless zero modes, the same classical projector/angle and the source transport. A central-charge analyticity theorem cannot supply those hypotheses.

## Independent tree infrared bound

With lattice spacing Δ in four ordinary D3 momentum directions, exclude the background zero Fourier mode (it is fixed by the source, not integrated as a relaxation mode). For 0<Δ≤δ, use dyadic shells δ/2^(j+1)<|p|≤δ/2^j with lower edge ≥Δ/2. The number of points in each shell is bounded by C(δ/(2^jΔ))⁴ by the enclosing cube. Therefore for a<4,

    Δ⁴ Σ_(0<|p|≤δ)|p|^(−a) ≤ C δ^(4−a) Σ_(j≥0) 2^(−j(4−a)).

The last shell (radius comparable to Δ) obeys the same bound and the lower shells contain no nonzero point. Thus the near-origin contribution vanishes uniformly as δ→0 for a=1,2, in particular for the proposed bounded smooth vertices times p⁻², or vertices with one current derivative times p⁻¹. Gaussian stubs suppress the large-p end; ordinary Riemann sums on the compact intermediate region converge. For two independent tree momenta with an absolutely bounded connected seagull, the product of the one-line estimates provides domination and the complementary thin-shell split gives convergence. If the momenta are constrained to be opposite those are *not* two independent integrations: the estimate for the combined numerator must be repeated (two raw p⁻² factors on a single momentum are borderline p⁻⁴). In the finite regular SWY leading photon sector a field-strength insertion supplies a momentum at each end; with the prescribed common matching this eliminates the single-line photon pole. The estimates are sufficient for those regular trees, not proof of regularity of every projected OSFT vertex, long tube or hard-source contact. Exact zero-momentum channels must stay in the retained complex or be fixed by the physical source.

## Mixed-log side check

MIXED-LOG §3's paired scaling is an algebraic scaling in complexified coordinates, not an integration contour change. With real starting χ, h_t=t|φ|²+t²h_perp and r_t=t²r; indeed t²h≤h_t≤th and neither K log h nor K log r generates an inverse because K kills the first bosonic pair members. On the positive domain the homotopy is valid with a logarithmic majorant. At χ=0 and w=0 the first weak derivatives of log h and log r are locally integrable (codimension six and four), without a standalone point delta. Borderline η=0 primitive may still have divergent source-independent log ε; the robust statement is about *subtracted source differences*, not individual absolute integrability. On |w|=ε, exp(F·W)−1=O(ε²) at bounded F, so this difference improves the borderline bound to O(ε² log ε). The common FI Gaussian prefactor must be transported, otherwise this is not a source-independent subtraction in physical amplitude normalization. This supports the stated restricted log class, not arbitrary rational ratio functions or distributions.

## Verdict

The finite-volume analytic charge norm and simple regular tree estimates withstand this independent derivation. An actual string stationary/BPS matching and matched finite source remain necessary; the analytic radial branch counterexample demonstrates the exact missing inference. There is no physical c_half decision.

## Full FLUX.md readback: relative lifts and overlapping infrared planes

Read FLUX.md after it appeared; the displayed central-charge and lattice estimates agree with the independent derivations above. The three-profile convolution in §3 is sound: the two remaining f₁ factors are ℓ², including lattice translations, and if one is f₂ the exponents 3/2,3 give the same uniform Hölder convolution bound. The |k+q| plane follows by the invertible integer lattice change of variables. The source derivative bound requires only one f₂ edge, as written. None of those claims uses two independent estimates for a coincident p⁻⁴ pole.

For §2 the fractional trace seminorm follows directly from the harmonic extension of Fourier boundary modes, with energy proportional to Σ |n| |f_n|². Two uniformly positive-length DD arcs at distinct lifted constants give the required lower bound independently of the free Neumann arcs. The fixed compact cell assumption is essential. There is a cleaner way to avoid a hidden cutoff-dependent determinant ratio in the complex-flux Gaussian estimate: at a finite mode cutoff keep the discretized relative lift variables m and integrate the ordinary fluctuation coordinates x with the same complex symmetric quadratic matrix Q in every relative-lift sector. Write Q in blocks (A,B;Bᵀ,D), with Re Q≥c Q₀ as a Hermitian quadratic bound for real flux sufficiently complex-continued near zero. The conditioned sector action is given by the Schur complement C_eff=D−BᵀA⁻¹B. For a real lift vector m let v=(-A⁻¹Bm,m). Since Qv=(0,C_eff m),

    Re(m† C_eff m)=Re(v†Qv)≥c v†Q₀v
                 ≥c mᵀ Schur(Q₀) m.

The final inequality is the minimum positive zero-flux quadratic form with fixed m, also allowing complex x. This exactly bounds the complex stationary Gaussian action by the original harmonic trace-energy minimum, not just an absolute integral times an unspecified UV determinant. The fluctuation determinant is identical in all lift sectors because boundary differences are affine offsets of the same linear problem; it cancels in their normalized Gaussian ratio. Polynomial insertions have shifted means and the same covariance, so fixed finite regulated insertions add at most polynomial lift factors. A continuum normal-ordered BCFT definition and a common regular analytic oscillator/PCO normalization are still required for the absolute cell amplitude; the relative-lift Gaussian part itself does not need an infinite determinant-ratio estimate. This supports FLUX's conditional fixed-cell result and is not uniform as an arc collapses. No missed mathematical obstruction found in the scope claimed.
