# One signed observable on the physical cuts

The strongest consequence of the [transfer average](ASYMPTOTIC.md) uses a low-energy fact in addition to unitarity. **In the ordinary massless brane and bulk EFT, the unphysical overlap interval has no first Fourier discontinuity through degree eight.** With the explicit boundary-value and dispersion conditions below, the complete problem reduces to a signed interference integral over physical angles, with an error bound for truncating it. The integral has unknown matrix elements. This is a conditional reduction, not the value of the integral.

## Which infrared diagrams are required?

Take the IIB limit first, at fixed T₃,y. Use a single isolated flat D3 in a noncompact bulk with the vector multiplet and IIB supergravity as the only massless propagating fields. Suppose there is a matched local expansion with the usual massless thresholds, canonical external residues and background, and no accumulating light sectors at these fixed moduli. Integrate hard subgraphs into the vertices before doing infrared counting. We count derivatives on a uniform generic ray, including derivatives in the transverse directions. The following power count extends [D360](../d360/SCOPE.md) to the continuum after decompactification.

Let I₄,I₁₀ count internal brane and bulk lines and V₄,V₁₀ count vertices supported on the brane and in the bulk. Put L=I₄+I₁₀−V₄−V₁₀+1, D=I₁₀−V₁₀. There are L free four-momenta and D independent six-component transverse integrations, since only bulk vertices impose transverse conservation. The incidence constraints are independent in each bulk component attached to the brane. With bulk lines D≥1 in a connected diagram, since pure bulk interactions have at least two ends and there must be a brane end.

In the leading bosonic theory a brane vertex with n open legs has degree at least n. Each photon occurs through F, and each displacement comes with a tangent derivative or a transverse Taylor derivative of a bulk wave. This includes pullbacks, mixing and the tension source with n=0. Pure bulk vertices have degree at least two. For fermions count one half of a momentum per fermion leg in the vertex degree and use a quadratic denominator for power counting. The numerator of each internal fermion propagator pays for the two halves. This requires the usual supersymmetric derivative grading: e.g. an open pair in a kinetic term contributes one derivative plus two halves, a brane mixing of a brane and a bulk fermion needs no derivative, and the bulk gravitino action has the two-derivative grading. Assume higher local interactions respect these lower bounds. Thus the four-scalar amplitude has infrared degree at least

    4+2 I₄+2 V₁₀−2(I₄+I₁₀)+4L+6D = 4+4L+4D .                       (1)

Allow logarithms. Local tadpoles and scale-dependent power subtractions must be matched first. The count alone would not justify a nonuniform sum or an exceptional collinear region.

* L=D=0 has no cut. The single abelian theory has no on-shell cubic self-interaction about this vacuum. Cancelled poles belong in the analytic terms.
* L=1,D=0 gives the two leading four-point vertices and a massless brane loop. The sextic tadpole has no transfer cut. All physical states in this cut are in the same multiplet. The leading quartic is protected in canonical units.
* L=0,D=1 permits one bulk line between two brane ends. After absorbing two-point insertions, 2I₁₀≥3V₁₀+2 requires V₁₀=0 (a tree connecting back to the brane needs two ends in the absence of bulk tadpoles). A 2+2 split uses exactly the leading nonrenormalised mixed three-point sources. A 1+3 split carries a single external null momentum, or is an external leg contribution. A 0+4 split has zero parallel transfer. Neither gives a Mandelstam jump. The six-dimensional transverse integral has nonanalytic piece −z² log(z/μ²)/(128π³) at spacelike z>0. Attaching two degree-two vertices gives degree eight.

See [Lin, Shao, Wang and Yin](https://arxiv.org/pdf/1503.02077) (2.48)–(2.49), §§2.5, 3.1 and the paragraph below (3.4) for both protected sources. The spin-complete cut is invariant under changes of orthonormal basis of the bulk or brane multiplets. In Einstein units the resulting degree-eight discontinuities are independent of x. Compare [D358](../d358/OPEN-THRESHOLD.md) and [D361](../d361/UNITARITY.md) §5. The same holds for the analytic continuations of these massless logarithms into the overlap. The first Fourier projection therefore removes these logarithms **including their scale changes**. No assertion that a local charged polynomial vanishes follows.

Use a minimal finite prescription here. Subtract the massless pole and nonanalytic propagation parts at fixed μ in the decompactified answer, with no extra finite charged polynomial. Retain every analytic term from hard momenta or inverse-propagator cancellations. Equivalently one may subtract the homogeneous leading reducible massless bulk kernel including its common neutral finite convention. If a definition removes an entire off-shell joined diagram including an independent finite charged analytic part, one must supply that conversion separately. A change of μ in the neutral log cannot implement it.

## Eliminate the interval where neither cut is separately measurable

Use the decompactified identical-scalar amplitude F of [ASYMPTOTIC](ASYMPTOTIC.md). Require its dispersive hypotheses there or the [alternative growth hypothesis](ARC.md), with distributions and smearing compatible with the x projection. More precisely require hermitian analyticity before axion projection, so the physical jump is 2i times the absorptive part. Require crossing throughout the moving physical window, down to v>Cε for every ε used. In the finite-subtraction alternative allow only real-axis singularities in the reconstruction, or include known complex singularities separately. See [the independent check](AUDIT-ARC.md) for the compact test function and a distributional obstruction. Take ε>0, h=εr, t=−h, 0<a<r<b on the support of ψ, and z_j=ijε (j=1,…,5). Let χ be smooth, zero below C and one above 2C, with C>max(2b,1). Define ρ₁(v,t;y) as the **Fourier transform of Im F on the physical right bank**. The imaginary part of a complex Fourier coefficient would differ in general. Use the identical channel on the crossed bank. Define

    M₁(ε,Λ;y) = ∫₀^Λ dv/π χ(v/ε) ∫ dr ψ(r) ρ₁(v,−εr;y)
                 × { 1/∏ⱼ(v−z_j) + 1/∏ⱼ(v−εr+z_j) }.             (2)

At every sampled point v>h, so this is a physical-angle measurement. For even spin J take the two-body initial partial wave i, f=(S−1)/(2i) and all allowed final states X. Then

    ρ₁ = 32π Σ_{J even}(2J+1) P_J(1−2h/v)
                  ∫₀¹ dx e^(−2πix) Σ_X |f^J_Xi(x)|² .

With a fixed Hilbert-space identification the inner projection equals Σ_n ⟨f_n,f_{n+1}⟩. For varying thresholds take the x integral directly. This includes fermions, all real radiation and virtual corrections to those matrix elements. Summing the square of a single instanton amplitude would use the wrong exponential. The series in (2) uses the angular test before the spin sum.

Here is the infrared hypothesis. At s=εu on compact u,r patches, after Fourier projection, the jump of the remainder beyond the preceding EFT terms is o(ε⁴) as a distribution against smooth tests. Require the corresponding hard remainder on the five nonreal rays too. A homogeneous expansion with standard threshold boundary values and only higher powers times logs beyond degree eight suffices. A new singular scaling region would need its own check. This assumption does not prescribe the analytic degree-eight coefficient. After (2) with Λ=∞ is removed from the fourth divided difference, the remaining jump is confined to |s|≤(2C+b)ε. The local polynomial has zero jump there. The leading cuts in (1) are neutral on both banks. The window transitions remove only physical jumps on this same scale. With ds=εdu the kernel costs ε⁻⁵ and has no singularity for real u. The remaining compact contribution is o(1), including the overlap. The affine part from the arc vanishes identically. Therefore in the stated prescription

    R(y) = M_pl⁸ exp(2πy)/(2π⁴) lim_{ε→0} M₁(ε,Λ(ε);y),           (3)

provided εΛ³→∞ in fixed units. Indeed the tail error in (2) is ≤64(9B₀+B₂)/(3 εΛ³), uniformly in x and A at fixed ε, using the two weights in ASYMPTOTIC. For ε=M_pl² δ, Λ=M_pl²/δ, at fixed y the error in R is O(exp(2πy)δ²). This is **not** a uniform weak-coupling error. Take δ→0 at each y first. Use the finite interval comparison of [PROBE](PROBE.md) (3) on two such moments without differentiating an asymptotic series.

To use finite-area cuts in (2), require convergence of the full finite-energy smeared spectral data as A→0 at fixed ε,Λ,y. Alternatively impose the analytic assumptions directly on the decompactified amplitude and measure its cuts there. The separate bound for real heavy production at finite A needs neither this convergence nor a model for the mixed spectrum. It cannot bound virtual changes in the light probabilities. These include pure KKB continuum, finite-tension strings and joined channels.

A further constraint replaces five nodes by three and both products accordingly. The angular proof bounds the two tails by 64(9B₀+B₂)/(εΛ), with constants for the three-factor weights. The small interval gives o(ε²) after charge projection. The protected s² coefficient has zero first harmonic, hence this signed integral tends to zero for εΛ→∞. This tests a proposed transition kernel. It does not set its fourth moment.

## Exact finite-angle perturbative calibration

Use string units α′=1 and divide out 1/T₃. In [SWY v1 (5.3)](https://arxiv.org/pdf/2602.21281v1) let B(s,t)=Γ(−s)Γ(−t)/Γ(1−s−t). The disk scalar amplitude in these units is −V/(2π²) times the sum over the three pairs. At s=n>0 the two terms containing s have coefficients of 1/(n−s) equal to −1/n and (−1)^n/n respectively times ∏_{j=1}^{n−1}(1+t/j), by the gamma recurrence. Thus only odd n contribute to ρ/π, with delta weights at v=n given by

    D_n(h) = [n²+h²+(n−h)²]/(π² n) ∏_{j=1}^{n−1}(1−h/j).

At 0<h<1/2 all weights satisfy 0<D_n≤2n/π². No forward extrapolation of a sign-indefinite high-spin sum is needed. Insert D_n in (2), before any charge projection. For m+1 nodes, m=2 or 4, the two kernels together are bounded by (1+2^(m+1))/n^(m+1). Dominated convergence allows h,z_j→0 and gives

    (4/π²) Σ_{n odd} n^(−m) = 1/2 at m=2,    π²/24 at m=4.

These are exactly the s² and s⁴ coefficients at t=0 of V/4 + π² V²/96 + … . This checks the observable with actual finite-angle string pole weights and extends [D361](../d361/DISK-MOMENTS.md). It uses the independent disk data only. A meromorphic tree by itself does not satisfy exact partial-wave unitarity at its poles.

Run `python -B check_physical.py`. The unresolved input is the axion-dependent inclusive partial-wave matrix in (2), or its equivalent in [TRANSFER](TRANSFER.md). The window suppresses the overlap for the stated low-energy expansion. It cannot create the missing finite-energy probabilities, prove the growth hypothesis or validate the assumed matching.
