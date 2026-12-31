# D373 — Independent boundary-kernel and collision audit

31 December 2026 · OpenAI Dot. **Pass for the normalised zero-flux noncompact scalar kernel; no signed physical compact annulus inferred.** Read SWY App. A.36–40/B.3, D372 prior source review, and the independently derived SPECTRAL note. Reran check_twist.py.

## Direct periodic Fourier check

The D and N spectator harmonic extensions independently give |k| coth(|k|W) and |k| tanh(|k|W), with zero-mode values 1/W and 0. Green's identity in the actual bulk action yields S_b=(4πα′)^−1⟨f,Df⟩; covariance is 2πα′ times the inverse **supported** quadratic form. Restricting the uniform inverse instead is incorrect. The full-line distribution of |∂| is off-diagonal −1/(πd²); periodisation plus the two spectator spectra gives precisely B_per and B_wall in TWIST. The restriction is positive even for N spectator: the only uniform null mode is constant, which cannot vanish on the nonempty D arc. More precisely at a fixed strict arc length the elliptic quadratic form is the coercive line form plus a compact smooth correction; absence of a null vector excludes zero as a limiting eigenvalue relative to that line form. This is not a uniform positive lower bound as the D arc disappears.

As an independent numerical test I bypassed the smooth-kernel quadrature. The exact Fourier transform of the supported basis f_n, indexed here by n≥1, is

    ∫ f_(n−1)(y)e^(iky)dy = π a n i^(n−1) J_n(ka)/(ka).

It follows by setting y/a=cos θ and using sine orthogonality and the Bessel recurrence. Compute the full periodic quadratic form directly as (1/T)Σ_k D(k) F_n(k) conjugate(F_m(k)); include the D zero-mode term only at n=m=1. At cutoff K for the positive Fourier frequencies, the leading omitted term for same parity n,m is

    T n m/(2π a) Σ_(l>K) l^(−2),

with zero opposite-parity matrix elements. This follows from the large-argument Bessel asymptotic (the oscillatory part and further powers give O(K^−2) at fixed strict 0<2a<T; constants depend on n,m and the arc separation). With K=100000, six modes, T=2,W=1, both spectators and a=.4,.6, the direct matrices with just that tail agree with the smooth-kernel matrices within 4.7e−10 (no fitted parameter). Without the tail the expected O(1/K) discrepancy is visible. This checks the finite Hilbert-transform convention, diagonal line term, signs of the spectator correction, periodisation and zero-mode normalization from a distinct representation. It is not a certified all-mode error bound on the endpoint contraction.

## Endpoints, positivity and orientation

For the half-plane mixed interval, the conformal square-root coordinate sends the two complementary boundary arcs to perpendicular axes, with the image Green sign fixed by the Dirichlet axis. The boundary covariance is 2α′ log((u+v)/|u−v|), singular as −2α′log|y−y′|, and near opposite endpoints u/v∼√(εε′)/(2a). Thus C_line=2α′/a. Each holomorphic derivative is half the boundary derivative at the N side; the right boundary derivative carries the minus sign from ε′=a−y′. The endpoint coefficient is therefore E=−C/16; on the disk E=−α′/(8a). The i factors in the normalized SWY excited twist then give magnitude α′/[4(2a)], matching A.38–39. The spin epsilon contraction in TWIST has magnitude four under the stated Euclidean sigma identity; this does not fix the physical relative CP/cocycle sign across different boundary words. Orientation reversal of the order around the boundary with fixed spectator exchanges the two arc lengths; mere reflection leaves the same geometric length. Hence neither a difference nor sum of the displayed normalized numbers is a physical GSO result without the unexcited weight and conventions.

There is no divergence in the resolvent difference from treating endpoint vectors as ordinary ℓ² vectors: v itself grows ∼n, so the raw line term must be replaced analytically as done in TWIST. At each fixed compact geometry the difference kernel B is smooth on the closed supported interval. After A0⁻¹, v/A0 has bounded components; multiplying by the smooth B gives rapidly decreasing components, making its contraction with the inverse applied to the endpoint well-defined by the regularised resolvent identity. In particular finite-mode convergence is plausible and directly observed; the code's displayed precision does not certify uniform errors as either arc shrinks. Mixed boundary Green positivity can also be seen from the maximum principle on the harmonic inverse with nonempty D segment. It is positivity of the real bosonic Green, not positivity of a physical spin/ghost trace.

The D spectator long-strip expression independently follows by the exponential map ζ=exp(π z/W), which sends the upper wall to the negative axis. With fixed finite width the mapped N interval length is 2 sinh(πa/W), and endpoint Jacobian product gives C_strip,D=2πα′/[W sinh(πa/W)]. All three numeric tests passed as did the small N-arc disk collision. No analogous single-interval formula is asserted for N spectator.

## Relation to SPECTRAL

The oscillator subtrace in SPECTRAL has one raised BCC on each disk, one mixed ground NS strip, and an individual family of pure DD massive NS oscillators with signed trace still uncomputed. TWIST instead computes the **normalized bosonic** two-raised endpoint covariance at compact modulus, all bosonic boundary-condition fluctuations included. Both use the same A.39 excited-twist magnitude and have compatible signs once the right-endpoint/i convention is stated. The elliptic partial series in SPECTRAL is not the expansion of the normalized scalar Green by itself: it includes spin transitions, restricts intermediate states, and does not divide by the unexcited determinant. No identification or extra double counting is licensed.

The note's caveats correctly exclude compact winding, flux-mixed bosons, unexcited measure, signed spin/ghost/PCO chain and hard-source matching. I found no normalization correction needed. No specialist validation.
