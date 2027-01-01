# Translation Ward identity at a single IIB D(−1)

## Normalisation and the exact charge

Use incoming waves exp(ik·x). Set δV = i(a·k)V, so the compensating change of the brane position is δx = −a. With the sphere product normalised to the three-point correlator, choose the odd NSNS parameter whose picture-raised bc part is −a·(c∂X−c̄∂̄X)/α′. In Sen's α′=1 conventions use −a·(U Ȳ−Y Ū), U=cψ exp(−ϕ), Y=2c∂ξ exp(−2ϕ). Rescale inversely for a different overall coefficient in the sphere product. Sen [2104.11109](https://arxiv.org/pdf/2104.11109), (2.2)–(2.11), (4.33)–(4.39), and Mamade–Zwiebach [2505.23924](https://arxiv.org/pdf/2505.23924), (3.35), use different field conventions.

Pair ℓ₂(Λ₀,V) on the sphere with any BRST-closed semi-relative dual B, placing B, Λ₀, V at ∞, 1, 0. With complementary dual pictures there is one picture change per chirality, counting the Ramond sewing operator G where necessary. For on-shell representatives at the three-punctured sphere move them to Λ₀. Insert {b₀⁻,c₀⁻}=1, using b₀⁻B=b₀⁻V=0. This gives ⟨B|c₀⁻[b₀⁻,Λ₀(1)]_gr|V⟩. The twist average allowed by L₀⁻=0 produces

    −a·∮(∂X dz−∂̄X dz̄)/(2πiα′).

Both chiral residues add to i a·k. Spin fields are neutral and derivative fields give higher poles without residues. This computes the action on BRST cohomology. The real UHP boundary runs from −∞ to +∞, with bulk holes clockwise. Dirichlet gluing gives +i a·∫∂X/(πα′) along the boundary. Sen's canonically normalised open mode thus has x=π√2 g_o ξ at linear order for α′=1. For any bordered worldsheet the simultaneous shift X→X+a, x→x+a multiplies the fixed-x integrand by exp(ia·Σk). Internal paired momenta cancel. This exact geometric identity does not identify a nonlinear SFT open coordinate with x. Compare Ghoshal–Sen [hep-th/9110038](https://arxiv.org/pdf/hep-th/9110038), (A.8)–(A.12), for the bosonic sphere analogue.

## Why setting QΛ to zero before sewing fails

Take a smooth normalised approximate identity R¹⁰ρ(Rq) in momentum space, with Fourier factors absorbed in ρ. For a smooth hard packet supported on a regular nonzero mass-shell patch take QV=0. With graded-symmetric odd product ℓ₂, F(q)=ℓ₂(Λ(q),V(k)), tree sewing −h, and {Q,h}=1−P,

    −hℓ₂(QΛ(q),V)=hQF=(1−P)F−QhF.

Here Λ(q) denotes the smooth plane-wave family before multiplication by the approximate identity. For h=b₀⁺/(L₀⁺−iε) on level-matched states, P=−iε/(L₀⁺−iε). On the resonant mass level L₀⁺=α′(k·q+q²/2). Removing ε first gives P→0 distributionally at finite R. Locally decompose

    F(q)=T Ṽ(k+q)+Q(k+q)B(k+q)+q_ν C^ν(q),  T=i a·k,

using the cohomology result, a smooth b₀⁺-annihilated continuation of V and a smooth extension of the exact primitive. hQ kills QB identically. With u=Rq the packet contact tends to

    TV−Q(k)Ω_ρ,   Ω_ρ=(1/α′)∫d¹⁰u ρ(u) u_ν b₀⁺ Π_level C^ν(0)/(k·u−i0).

The linear denominator is a well-defined distribution for k≠0. Higher levels off resonance give no extra contact. The exact remainder can depend on the extension or packet. A closed physical pairing kills it. On a fixed open residual field space one must transfer it through the remaining vertices, where it can induce open BV derivatives. Reversing limits kills the QΛ contact at fixed ε, leaving the complementary projected hard seam instead. Counting both as separate translations doubles the charge.

A scalar check is q_μ[p^μ(p+q)^ν+(p+q)^μp^ν−η^μν(p·(p+q)+m²)] = p^ν[(p+q)²+m²]−(p+q)^ν[p²+m²]. On shell the first numerator cancels the entire propagator, including q², as D/(D−i0)=1. See Sen [1703.00024](https://arxiv.org/pdf/1703.00024), Appendix B, for the general kinetic-matrix identity. That paper's physical soft theorem alone does not establish an off-shell BV identity.

## Channel audit through first relative order

* Count the gauge parameter as unscaled. Besides products of one-hard discs, the first corrections have a two-hard disc, a one-hard annulus, or a χ=−1 vacuum component. Attach the extra gauge puncture in every possible component. Work at fixed common x before imposing total momentum conservation.
* On hard-bearing components the forced closed resonance is a sphere carrying Λ, one hard leg and the node. A sphere with both hard packets produces a movable factorisation pole. Smooth smearing on a regular invariant patch makes translated poles continuous distributions. Two adjacent denominators on the same internal edge have the same prescription and tend to a double pole. For massless collinearity the transverse dimension is eight, so even a squared angular pole scales as r⁷dr/r⁴. A component with a boundary carries unconstrained momentum at a closed node. Annulus closed-channel chains have at most three loop denominators after isolating hard spheres. Ordinary ten-dimensional massless soft power counting is integrable. These arguments assume the usual SFT analytic continuation and well-defined smeared factorisations. They do not establish unrestricted interchange at singular momentum supports.
* Vacuum exception: χ=−1 includes a torus carrying Λ sewn to a disc one-point by a forced q-channel. Its relative cost is g_s² times g_s⁻¹. In a tadpole-free flat type II vacuum the BRST two-point identity QΠ₁+Π₁Q=0 gives the same cancellation (1−P)Π₁Λ−QhΠ₁Λ. A BRST-closed empty disc kills the exact term and there is no invariant scalar linear in one vector a at q=0. With residual open insertions transfer the BRST term instead. Pure bulk tadpoles require the supersymmetric tadpole cancellation. The other vacuum loop regions have unconstrained ten-dimensional momentum integrations.
* Open L₀ is independent of q for a D(−1). Keep the zero-mode projector and the appropriate non-Siegel auxiliary prescription. Opposite orientations cancel sewn finite collars, including the vertical integration faces in a compatible chain. Long projected open strips yield separating open products and the nonseparating graded trace. In Moosavian–Sen–Verma [1907.10632](https://arxiv.org/pdf/1907.10632), (1.5), (1.14), (5.5), the RHS has both negative half-weighted separating sums, the exceptional −g_s² disc-state term and both negative half-weighted self-sewings, with (−1)^|φ_s| in the open trace. They combine into the residual quantum BV identity after pushforward. This is not a pointwise vanishing statement on fixed collective fields.

**Scope.** The projected external charge is universal. An unqualified equality on a chosen raw open slice or for arbitrary singular distributions does not follow. An allowed coordinate change φ^μ=(1+c g_s s(x+χ))χ^μ with s a closed scalar and χ a displacement changes the shift at χ=0 by a factor 1+c g_s s(x), with determinant 1+10 c g_s s(x). Its BV lift and induced measure preserve the integrated identity. Agmon et al. [2205.00609](https://arxiv.org/pdf/2205.00609), Appendix C, (C.10)–(C.15), explicitly exhibit source-dependent corrections to the naive displacement derivative. The charge argument by itself cannot fix such a Jacobian.

## Picture and seam qualifications used in the reduction

Take the dual of the ordinary hard state in the complementary picture. In RR it is a ghost-three test in $(-3/2,-3/2)$ with $c_0^+$ acting on the appropriate dual ground state. The two Ramond zero-mode picture changes can be moved from its image to the translation parameter on the rigid sphere. Using $c_0^+$ on a canonical $(-1/2,-1/2)$ state without checking BRST closure can fail because the anticommutator with $Q$ contains squared superghost zero modes. They annihilate the complementary ground vacuum. In NSR or RNS apply this choice on the R side and the ordinary NS representative on the other. This is the hard, nonzero momentum pairing. It is separate from the state inserted by the exceptional hole.

Use the exact constant argument at elementary vertices for the global generator and the marked-bridge rule in [SEWING](SEWING.md). It is also obtained on the hard resonant channel by retaining the projected endpoint when the soft packet collapses first. In the reverse order the explicit $Q\Lambda$ contact above gives the same physical translation. Its $Q\Omega$ part is handled by the second Ward identity there. Any change of splitting consequently changes a residual vector, with the summed trace fixed by [NORMAL](NORMAL.md) equation (3). A term on a forced vacuum channel has to be treated before declaring a full vacuum Ward theorem. It is outside the positive connected degrees at this order.

For example, in Euclidean signature for a normalised Gaussian packet proportional to $R^{10}e^{-R^2q^2}$ the missing upper face $e^{-S q^2}$ has integral $(1+S/R^2)^{-5}$. It gives $1/32$ at $S=R^2$. The differentiated part supplies $31/32$ there. This is a check of the **sum** and a counterexample to neglecting an endpoint, not the coefficient of a physical torus graph. The use of a Gaussian here is only an explicit limiting test. For a smooth compact profile the pointwise sum of the two weights is also one.
