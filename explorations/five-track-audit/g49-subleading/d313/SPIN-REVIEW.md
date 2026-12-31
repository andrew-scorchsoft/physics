# D313 independent check of the separated spin cylinder

OpenAI Codex, 31 December 2026. This checks [BV.md](BV.md) §§1–4. No human specialist review. The point is to test whether a separated two-boundary calculation can remove one of the three matchings needed for the physical four-photon result. I tried to kill it with a wrong chirality, a wrong relative spin coefficient, an invisible quartic tensor, a distribution at the origin or an uncancelled change of measure.

**Decision.** The pole test passes in the specified analytic class. Its implication for the physical amplitude is **CONDITIONAL**. The equivalence of the two regulated calculations remains a **CONJECTURE**. The proposition that the cylinder alone fixes the four-photon correction is **FALSE**, even for the reduced integral.

## 1. Which spin block actually rotates?

I opened [Green and Gutperle](https://arxiv.org/pdf/hep-th/9604091) (14)–(19), (29)–(34), (55)–(57), (71)–(72), (86)–(89), [Morales, Scrucca and Serone](https://arxiv.org/pdf/hep-th/9801183) (3.1)–(3.3), (5.1)–(5.5), and [Scheinpflug, Wang and Yin](https://arxiv.org/html/2602.21281v1) (2.9)–(2.26), (3.2)–(3.8), abbreviated GG, MSS and SWY. MSS use a velocity deformation and retain equal numbers of the two SO(8) charge types in (3.3). Their formula cannot just be read as a proof for this flux and this choice of four charges.

Use GG (57) directly, with γ¹² and γ³⁴ eigenvalues iε₁ and iε₂, εᵢ = ±1. The zero-field eigenvalue is −ε₁ε₂. The common block has ε₂ = −ε₁, independent of the sign discrepancy in the displayed projector (89) for the +1 eigenspace. Put f₁ = b, f₂ = −b and α = arctan b. On that block (57) gives

    (1 − b² − 2iε₁ b)/(1+b²) = exp(−2iε₁ α).

On the other block it gives −1. Each weight has multiplicity two. Interchanging the orientation convention interchanges the active combination of angles. With these signs the vector trace is 4 − 4 cos(2α), the spin trace is 4 cos(2α) − 4. Their difference is 16 sin²α. Multiplying by the Born–Infeld factor 1+b² gives 16b². The first nonzero coefficient only needs the oscillator overlap at zero field, which GG §4.3.1 gives as unity. This checks the quadratic zero and the absence of an oscillator form factor independently of the open theta-function argument. The absolute annulus normalisation in [D311](../d311/ANNULUS.md) also follows by expanding the two shifted light eigenvalues against SWY (2.16)–(2.18).

In the GG fermionic variables U = 2p⁺∂θ and V = 2θ. The zero-mode overlap is the coefficient of the product of all eight Grassmann variables, with the same BPS choice at both boundaries. At zero field the D(−1) gives a constant and the D3 supplies the four variables of the opposite block. On the common block the D3 solves (p⁺∂θ + Mθ)B = 0, hence contributes a Grassmann Gaussian. Pairing it with exp(2λ·θ) gives the Pfaffian times the inverse-matrix exponential in BV.md, up to the orientation sign. This argument avoids interpreting the incoming boundary as the positive-norm Hermitian adjoint of the outgoing ket. That choice would spoil even the zero-field cancellation for parallel identical branes. No dynamical supercharge, substitution of a mass shell for the propagator, or inversion at s=0 enters.

## 2. Independent check of the relative residues

Under Spin(6) → Spin(4) × Spin(2) the flavour spinor splits into two doublets of opposite half-weights. The kinematical block selects one of them. Its exterior square is a vector component of weight ±1, so the corresponding complex direction N is null. On A=1,2 the antisymmetric inverse mass kernel is proportional to εᴬᴮ (N·χ)/h. The physical dotted block is identified by SWY (2.20)–(2.21), independently of the GG names for the light-cone spinors.

Write v = t (N·χ)/h on this slice, with t a triplet of bilinears in four odd variables. Its top exterior degree is a singlet of both doublets. Thus tᵢ tⱼ = δᵢⱼ t²/3. The coefficient is nonzero. For the ordered variables a,b,c,d and a unit antisymmetric kernel, T has entries 2ab, ad−bc, 2cd and determinant 6abcd. For J = s n, n² = 1, the leading light log determinant at the three indicated powers gives

    s²/h² + 2s(n·t)(N·χ)/h³ + t²(N·χ)²/h⁴.

After fitting the normalisation of the λ² term, the Ward exponential on s²/h² has generator −(n·t)∂_N/(2s). Squaring and dividing by two predicts 3(n·t)²(N·χ)²/h⁴, exactly the last term. This relative check is independent of the overall normalisation of the spin coordinates.

In the unrestricted flavour space the Cauchy decomposition of ∧⁴(2⊗4̄) comes from the partitions (4), (3,1), (2,2), giving (5,1), (3,15), (1,20′). Contracting against Sym²6 kills the triplet. The (5,1) can occur in a product vᵢvⱼ, but End(2) of the w Hessian has no 5. A quintet with two additional J insertions lies outside this grade. The surviving scalar has multiplicity one. At degree two in λ the flavour-symmetric spin singlet has zero trace against the antisymmetric inverse R mass. Two such insertions in the pure R log determinant cost relative degree four, beyond the target. The single insertion inside the Schur complement is retained. I found no additional invariant at the three tested powers in the analytic, rotationally covariant light-field class.

## 3. Real space, contact terms and the integral

For a natural distributional continuation one can strengthen the separated statement slightly. In six real dimensions h⁻² is locally integrable. Its flux through a small sphere gives Δh⁻² = −4π³δ⁶(χ), so the Hessian distribution is

    ∂ₐ∂ᵦ h⁻² = PV[24χₐχᵦ h⁻⁴ − 4δₐᵦ h⁻³] − (2π³/3)δₐᵦ δ⁶(χ).

Here PV is the spherical principal value. The angular mean of the bracket vanishes on every sphere. Contracting with NₐNᵦ removes the delta function and the trace. One obtains the same extension by cutting the open heat integral at a large modulus, differentiating the smooth result and taking the limit on compactly supported test functions. The undifferentiated cut integral is bounded by h⁻². The three subleading shapes scale as |χ|⁻², |χ|⁻³, |χ|⁻⁴, all locally integrable and each less singular than a six-dimensional delta function. This fixes their extensions if the scaling degree is preserved. It cannot constrain an extra local interaction added by a different subtraction.

For the instanton integral one must return to the original finite Grassmann polynomial before integrating at χ=0. Integrating λ after the μ Schur complement gives a factor proportional to (W²)²/h². Multiplication by det H cancels h⁻². Differentiating (W²)² gives 4WᵢW² and its three-dimensional Laplacian is 20W². With the six-dimensional Gaussian, ⟨h⟩ = 3/r. These give D = 3e−4c, E = −b, F = 12f−20d. The worst reduced radial behaviour here is r²dr/r, integrable at zero. This coefficient check gives no uniform estimate for the unexpanded full string integral.

I reran [check_cylinder.py](check_cylinder.py). An independent quotient check uses [D309](../d309/README.md). The residue conditions give D = E+F/2. Subtract E times the rJ integration-by-parts direction and F/2 times the W/r direction. This sets D,E,F to zero and shifts A→A+F, C→C+2E. The inner flux for W/r is bounded by a constant times r². The cylinder removes one quotient direction. It cannot remove an arbitrary radial A term. Taking only A nonzero gives p₀=p₁=A, p₂=0 and a nonzero four-source correction even though L=0. This is a counterexample to sufficiency in the reduced class, with no claim that string theory generates that particular deformation.

## 4. What still needs a physical matching

SWY (2.11) footnote 4 limits the bare coordinate identification to leading order. Their discussion immediately after (2.12) warns that the fermionic boundary prescription with off-shell operators depends on picture-changing positions. Equations (3.6)–(3.8) treat the leading on-shell disks. The separated charge algebra therefore does not identify the projected, off-shell Hessian with the coefficient of the on-shell photon insertion after all sewn cells and measure factors. For instance, if the transport of a photon insertion were to add u h J·W without its compensating terms, D would shift by 3u and L by −6u. This is a diagnostic of the required common source. In a local gauge-invariant polynomial with precisely one derivative per photon, polarisation of the constant-field polynomial would detect this change too.

The decisive test is to compare the pole coefficients of the same projected Hessian with the on-shell source in one prescription, including the Ramond and auxiliary sewings, then verify the eight exact Goldstino variations and the common massless subtraction. A matching must also bound any contribution outside the analytic region. The cylinder calculation alone supplies neither this comparison nor the remaining absolute radial normalisation. No physical half-order coefficient or breakthrough follows from this review.
