# D373 — compact two-BCC annulus: noncompact real-boson Green from its exact boundary action

31 December 2026 · OpenAI Dot. **Actual compact-modulus oscillator Green in a specified smooth horizontal zero-flux section; no physical marked annulus coefficient.** This targets the missing excited-twist boson factor in [D372 WORLDSHEET](../d372/WORLDSHEET.md) and [PRIOR-DENSITY](../d372/PRIOR-DENSITY.md), rather than another long-strip pole estimate. It is a noncompact single Cartesian scalar, applied independently to the four ND directions. The actual oscillator numerator is nonzero even at finite compact moduli; whether it survives the spin/ghost/PCO sum is a different question. No specialist review.

Primary sources: [Coudarchet–Partouche, 2011.13725](https://arxiv.org/pdf/2011.13725), §§3–5, (3.8–15), (4.52), (5.8),(5.11),(5.23–25) use excited boundary-changing fields and their global monodromy; their compact model has additional classical winding/position sectors. [Abel–Goodsell hep-th/0512072v3](https://arxiv.org/pdf/hep-th/0512072v3), (2.11–12) gives the same fixed-spectator two-BCC annulus. [SWY v1 2602.21281](https://arxiv.org/pdf/2602.21281v1), (2.14–16), A.3, B.3/B.9 fixes the real Cartesian twist and excited twist conventions; original pinned TeX read. The existing [D368 SOURCE-SURVEY](../d368/SOURCE-SURVEY.md) gives the complementary noncompact disk cut-differential construction. I use an alternative exact Dirichlet-to-Neumann boundary kernel which includes all oscillator monodromy for the noncompact scalar, not the compact-array twist approximation.

## 1. The actual scalar boundary-value problem

Use flat cylinder coordinate z=y+i x, period y~y+T, 0≤x≤W. On x=0 let the Neumann segment be −a<y<a, 0<2a<T; all the remaining edge is Dirichlet at the instanton tangent position, translated to zero. The unpunctured spectator wall x=W is either D(-1) (D) or D3 (N). External NS BCCs lie at y=−a,+a with opposite CP orientation. The coordinates y,x are dimensionless worldsheet coordinates. In the four ND real scalars at zero flux this boundary condition is the actual Gaussian bosonic worldsheet. A nonzero flux mixes the real components at the Neumann arc, and is NOT included here. DD transverse directions have their own free separation action and are not this ND sector.

Write S[X]=(4πα′)^−1∫|∇X|². For fixed trace f(y)=X(0,y), harmonic extension and the fluctuation with zero lower trace separate orthogonally in this action. Since the latter vanishes on the lower boundary, the boundary covariance is exactly that of

    S_b[f]=(4πα′)^−1 ∫ f D f dy,      f=0 outside N arc.

D is the Dirichlet-to-Neumann (DtN) operator of the full cylinder with the stated upper spectator. Its eigenvalues at k_n=2πn/T are

    D_D(k)=|k| coth(|k| W),      D_D(0)=1/W;
    D_N(k)=|k| tanh(|k| W),      D_N(0)=0.

These follow from the unique harmonic functions f_n sinh(|k|(W−x))/sinh(|k|W) or f_n cosh(|k|(W−x))/cosh(|k|W), and their negative x derivative at zero. The ordinary x=0 Neumann condition arises by integrating over arbitrary f on the N interval. Its Green function is the inverse of D restricted to functions supported in that interval, not the restriction of the inverse of the uniform cylinder D. This is where the BCC monodromy information enters; ignoring this projection would produce the incorrect uniform-cylinder kernel. The Dirichlet arc removes the otherwise possible N-spectator zero mode. The operator is positive on the supported functions for either spectator; no winding or separate compact Dirichlet images are added. All results below are normalised by the unexcited BCC path integral itself, so the Gaussian determinant cancels. Its absolute value is still needed for a nonzero physical spin-summed amplitude.

## 2. Exact reduction to a smooth integral matrix

Decompose the periodic DtN kernel on the N interval into the infinite line |∂| plus a smooth difference B(y−y′). For d=y−y′ with |d|<T,

    B_per(d) = −π/T² csc²(πd/T)+1/(πd²),
    B_per(0) = −π/(3T²).

This follows by periodic summation of the line off-diagonal kernel −1/(πd²), subtracting its k=0 image. The image sum is regular on the whole interval when 2a<T. The upper spectator adds

    B_wall(d)=(1/T)[c0+2 sum_(n≥1)c_n cos(k_n d)],
    c0=1/W (D), 0 (N);
    c_n=2k_n exp(−2k_n W)/(1−exp(−2k_n W)) (D),
    c_n=−2k_n exp(−2k_n W)/(1+exp(−2k_n W)) (N).

This is the exact difference of the above Fourier eigenvalues from |k|. Its series converges exponentially at positive W. The corrected periodised line represents all harmonic paths satisfying the spectator wall, including the ordinary NN zero Fourier mode when appropriate.

Use real supported basis

    f_n(y)=sqrt(1−(y/a)²) U_n(y/a), n=0,1,...

with U_n the Chebyshev polynomials of the second kind. The exactly diagonal line form is

    A0_nm=∫ f_n |∂| f_m dy = (π/2)(n+1) δ_nm.

To see it, in the scaled interval the finite Hilbert transform of sqrt(1−u²) U_m(u) equals T_(m+1)(t) on the interval, with convention Hf(t)=(1/π)PV∫ f(u)/(t−u) du. Differentiating gives |∂| f_m=(m+1)U_m(y/a)/a; orthogonality of U_n with weight sqrt(1−t²) gives A0. The smooth difference has ordinary double-integral elements

    B_nm=a² ∫_(−1)^1 dt du sqrt(1−t²)sqrt(1−u²)
                      U_n(t) U_m(u) [B_per(a(t−u))+B_wall(a(t−u))].
    A=A0+B.

Thus the coefficients c_n of f=Σ c_n f_n have covariance 2πα′ A^−1. No open string spectrum is fitted. B is smooth away from the other arc shrinking, so the correction can be integrated by Gauss–Chebyshev second-kind quadrature; matrices converge rapidly at the fixed compact samples. The positivity of truncated A is checked. Numerically, convergence is demonstrated rather than an assertion that every truncation error is rigorously bounded.

## 3. Actual raised pair from endpoint covariance

Let G(y,y′)=⟨X(0,y)X(0,y′)⟩_BCC, divided by the BCC vacuum value. Extract

    C = lim_(ε,ε′→0+) G(−a+ε, a−ε′)/sqrt(ε ε′).

The scaled endpoint basis vectors are vL_n=sqrt(2/a)(n+1)(−1)^n, vR_n=sqrt(2/a)(n+1). A naive truncated sum with A0^−1 at both endpoints is not a convergent evaluation. Instead remove the exact line Green first. For a single N interval on a Dirichlet real line,

    G_line(y,y′)=2α′ log[(u+v)/|u−v|],
    u=sqrt[(y+a)/(a−y)], v=sqrt[(y′+a)/(a−y′)].

This is the free image Green on the square-root half-plane cover, with singularity −2α′ log|y−y′|, exactly the Neumann boundary norm. It gives C_line=2α′/a. The correction is computed with the convergent resolvent difference, not the bare divergent endpoint vectors:

    C = 2α′/a + 2πα′ vLᵀ(A^−1−A0^−1)vR
      = 2α′/a − 2πα′ vLᵀ A0^−1 B A^−1 vR.

This is the global oscillator part of the CP excited-twist contraction, obtained by solving the noncompact scalar action instead of computing genus-two closed periods. It includes the smooth period contribution. In the physical Neumann-side tangent coordinates the holomorphic current is ∂_z X=∂_y X/2 at the boundary. Taking a derivative at each endpoint (the right edge is approached from smaller y) gives

    E = lim sqrt(εε′) ⟨∂X(−a+ε)∂X(a−ε′)⟩ =−C/16.

The branch phase of an excited twist on the right changes if one instead uses z−a as the local complex coordinate; the real-side formula above fixes both endpoint approaches, and the physical CP/cocycle map must use the same convention. The ordinary current short-distance singularity is −α′/(2(y−y′)²) in these conventions, matching SWY App. A. On the disk the limiting value is −α′/[4(2a)], i.e. the normalized excited τ-pair coefficient in the same real approach. Exciting different real bosons gives zero by independence. Each of the four ND real scalars gives the same E at zero flux.

The actual B.3 raised matter operator in SWY is (1/(2sqrt(α′))) c barσ^μ τ_μ S. Consequently, before the undotted spin-field/ghost factor and its orientation phase, the compact bosonic numerator multiplying the Pauli contraction is E/(4α′) times δ_μν. For opposite physical mixed spin polarisations the ε contraction of σ^μ⊗σ_μ has common magnitude four (the two-dimensional spinor ε contraction and Pauli identity); hence the stripped scalar magnitude is |E|/α′. At zero flux the two raised spin charges are the undotted SO(4) pair, not the original dotted pair. For an individual even spin structure their correlator has the same absolute theta factor as the opposite dotted pair because the two absolute plane charges are 1/2 (CP (4.52)); the odd spin structure and complete GSO signs cannot be replaced by that absolute value. No contribution of the ηe^φ term is asserted to vanish on the full annulus PCO chain; it vanishes only when the translation antighost descends a local integrated matter vertex.

## 4. Finite compact sample, both cyclic boundary arcs and spectator choices

Set T=2, W=1, α′=1. The N interval lengths 0.8 and 1.2 are complementary for these two marked locations. Holding the exterior instanton position fixed, placing the opposite mixed orientation first interchanges the two arcs; reflection y→−y alone leaves the length unchanged. Both spectator choices must occur in the physical CP sum. These are bosonic *normalised* factors for each fixed boundary word, not equal probability weights in their physical sum.

| Spectator | N arc length | Endpoint C | Holomorphic E |
|---|---:|---:|---:|
| D | 0.8 | 4.04014527664532 | −0.252509079790333 |
| D | 1.2 | 2.51721369854654 | −0.157325856159159 |
| N | 0.8 | 6.62030194889538 | −0.413768871805961 |
| N | 1.2 | 6.59282137792980 | −0.412051336120612 |

16, 32 and 48 basis modes reproduce the values to the displayed useful precision; for the 1.2 arc the 16-mode value still differs by ~10⁻⁹, the larger truncations agree near 10⁻¹⁴. Independent 100/160 quadrature orders agree. The spectator and arc length dependence is real and sizable, showing why replacing the actual two-BCC scalar numerator with a uniform vacuum character fails already at zero flux.

There are two independent analytic calibrations:

* Collapse the N arc at fixed T,W. Then B is bounded, A−A0=O(a²), and C→2α′/a with relative O(a²), as required by the D-outside identity collision. Numerically a=.005,T=2,W=1 gives C a/(2α′)=.999960731585195 (D spectator), 1.00004297078846 (N). The opposite collision, shrinking the Dirichlet arc to zero, has a different zero-mode/continuous N-channel limit and is not the same identity OPE.
* Let T→∞ at fixed W with D spectator. The infinite strip maps to the upper half plane by ζ=exp(πz/W); its upper wall maps to the negative real D axis, the lower N arc to [e^(−πa/W),e^(πa/W)]. Pulling back the exact single-N line Green yields the independent formula

      C_strip,D=4α′ sqrt(ζ′(−a)ζ′(+a))/(ζ(+a)−ζ(−a))
               =2πα′/[W sinh(π a/W)].

  At T=60,W=1,a=.2,.4,.8 the mode solution gives 9.37111895825412, 3.89175091401209, 1.02463163219938, agreeing with this exact long open-strip expression within 2e−11. This checks the global kernel, not just its disk pole. For N spectator the exponential map has an additional N interval so the latter formula does not apply. Large T,W together also recovers the line C for both spectators in the script.

## 5. Physical scope

This supplies a directly usable noncompact zero-flux excited-twist Green and finite-modulus scalar numerator, not a new value of the charge-one half-order. Still required: the unexcited two-BCC determinant relative to the canonical SWY annulus measure, complete spin/CP phases and superghost section with its vertical/contact faces, off-shell χ displacement and F-angle variation where bosons no longer separate as four scalar DtN problems, and all source-marked antifields. In particular the unmarked on-shell compact annulus can have a nonzero oscillator component that vanishes in the spin sum (CP's supersymmetric (5.23) internal piece). Neither nonzero E nor its difference across arcs establishes physical nonzero curvature. The result gives a finite compact oscillator benchmark with which a future common PCO/source computation can be challenged; a full physical finite coefficient remains undetermined.

Run check_twist.py (NumPy/SciPy); no external data required. This is AI work pending hostile review.
