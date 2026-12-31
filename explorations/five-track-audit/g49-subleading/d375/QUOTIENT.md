# Which exceptional terms survive the calibrated difference?

This calculation concerns the relative charge-one density on the θ=0 slice, with the common odd modes supplied by probes. It computes a projection of the interacting exceptional integral without needing each finite coefficient separately. It requires the regular local class below.

## Contour and source derivatives

Use [SWY v1](https://arxiv.org/pdf/2602.21281v1) (2.4–19), (4.2–8), Appendix B, [Sen](https://arxiv.org/pdf/2002.04043) §§3–5 and [MSV](https://arxiv.org/pdf/1907.10632) (5.2–5). C=π³/g_B. In a trace-orthonormal basis keep Hermitian physical fields, complex-conjugate mixed pair and the exceptional coefficient E of c∂c∂ξ exp(−2φ). Divide by the full compact group before passing to any quotient coordinates. For a regular field-dependent conversion from the Haar ghost to the string ghost with differential −4i M, changing the odd variables and deleting the rigid integral gives det M⁻¹ in the convention of [D315](../d315/QUANTUM.md). A field-dependent change of the complementary coordinates also carries its Berezinian. Changes involving antifields must act on sources and the master semidensity before restriction.

The exceptional exponent is +C Tr E²/4. Normalise its imaginary-axis Gaussian by its value at zero source, carrying its phase once as in SWY (2.13). For linear term −Tr E j the exact ratio and cumulants are

    exp[−Tr j²/C],   mean E_a=2j_a/C,   cov(E_a,E_b)=−2δ_ab/C.

Resolve noncommuting labels in the orthonormal basis and complete the square. The shifted line returns to the original line by Gaussian decay. The two-labelled derivative of the log ratio is −(2/C) Tr(j₁ j₂ + j j₁₂). For interactions use polynomial Gaussian moments with this mean and covariance, differentiated before setting source labels to zero. The log orbit factor gives tr(M⁻¹ M₂ M⁻¹ M₁ − M⁻¹ M₁₂). With the physical mixed cubic j=±w̄w/4 at charge one the first exponential is exactly the leading quartic exp(−(w̄w)²/(16C)). Do not add a second copy through another auxiliary representation. At higher charge the other colour contractions of the disk matter [as in D306](../../g49-physical-action/README.md).

The angle along 1/√k times the identity has length 2π√k when the remainder is SU(k)/ℤ_k. The four real and eight odd centre variables and group factor give (√k)^(4−8−1)=k^(−5/2). The six transverse and eight lifted traces remain orthonormal integration variables. Taking their centres out as well gives an extra 1/k but requires the opposite conversion inside the integral. We adopt the common local phase of [D307](../../g49-physical-action/d307/MEASURE-AUDIT.md). This fixes neither the multiplicity of the real cycle nor extra cycles. The straight fixed-action time rotation enters a growing quartic sector [D307](../../g49-physical-action/d307/README.md).

## Interacting reduction through the first correction

Set ℓ=1/C. Absorb √ℓ into both mixed fields, put u=w̄w in those rescaled fields, h=χ² and W=w̄σw. Give w,χ weight 1, μ,λ weight 3/2, E and the linear triplet source J weight 2, ℓ weight 4. Use one commuting triplet, polarised at the end. Assume the regular integer-loop expansion (disk 1/ℓ and annulus 1). Use a stationary pure DD chart for every displacement, so E=0 there and its linear term vanishes for all χ at w=μ=0, including the odd isolated family. Transport the mixed Hessian as part of this shift. Divide out the identical pure fibre in this chart. Keep any genuine relative annulus factor separately. Use the same chart for the probes and ordinary source.

The leading conditional moments are

    ⟨E⟩=2c u,   ⟨E²⟩=4c²u²−2ℓ,   ⟨E³⟩=8c³u³−12cℓu,   c²=1/16.

To first order average the weight-six action linearly with these moments. There is no product of two weight-five scalar interactions on this slice. The SU(4) centre, dotted rotations and CP neutrality forbid them. Pure DD vertices with a D3 source cannot be open trees by the even-incidence argument of [D370](../d370/TRANSLATED-DISK.md).

| Terms before the E integral, suppressing coefficients and disk divisor ℓ | Remaining types in the relative density |
|---|---|
| E u², E h u, E J·W | u³/ℓ, h u²/ℓ, u J·W/ℓ |
| E times either w λ μ Yukawa | u times a replacement of one leading Yukawa |
| E χ μ̄ μ | zero after λ saturation |
| E² u, E³ | u³/ℓ and u |
| E² h | h u²/ℓ after pure normalisation |
| E in a weight-two loop or log Jacobian | u |

The scalar multiplying one E has weight four. Four bosons give u², hu or pure displacement. A triplet contracts only the mixed triplet, and pure J² is excluded. A fermion pair with one boson gives the Yukawas or mixed χ mass. The scalar χλλ vanishes by two alternating tensors against identical odd fields. Two E's leave only a scalar of weight two. Pure terms linear in E were removed by stationarity. The log orbit and Jacobian at weight two can only use u,h,E. Their pure h part cancels in the relative quotient. These statements require smooth gauge conversion at the stabiliser, with no division by |w|. The E²h covariance term is independent of w and identical in the pure reference. Omitting its reference would manufacture a neutral slope.

After the eight λ integrals replacing one leading Yukawa by its own orientation changes a constant multiplicity. No μ remains for an additional mass. At fixed u the six-dimensional Gaussian gives ⟨h⟩=3ℓ/u. Set r=u/(4√ℓ), z=J·W/ℓ. At source degree 2n the mean of z as an insertion is 2n and the radial measure is proportional to r^(2n+2) exp(−r²) dr. Dividing the √g_B response by m_n=Γ(n+2)/Γ(n+3/2), the entire table spans only

    1,   n+2,   2n.

Consequently **every entry has zero second difference**, for arbitrary coefficients in this chart, including the labelled first variations and the Gaussian contact. The argument extends [D312](../d312/AUXILIARY.md) and [D370](../d370/INVARIANT-RESPONSE.md) by keeping the regular E-dependent odd interactions, stationary pure reference and weighted Jacobians together. These terms need not vanish in an individual row. A shift removing a pure E h² tadpole must also change the mixed h²u term. Omitting that transport would introduce a spurious non-affine response. A mixed h²u contact that genuinely survives in the stationary Hessian lies outside this table.

## What this does to the one-ghost trace

A finite polynomial E derivative integrates to zero only with **its full Gaussian score**. For any marked vector V_E the term to integrate is

    ∂_E V_E + (E/2 − c u) V_E / ℓ .

In particular V_E=E χ·δχ gives a nonzero first term. The covariance −2ℓ cancels it exactly after including the shifted mean. This tests the actual interacting cubic with arbitrary χλ spinor contraction. On the compact gauge fibre a divergence integrates to zero with Haar measure. In the string ghost chart the variation of −log det M accompanies the same operation. The remaining transformation of a physical light coordinate x is the conditional mean of V_x, including its source insertions. Differentiating that mean with respect to u adds the covariance with −cE/ℓ. Thus the fibre argument alone cannot erase an induced divergence on the base.

In the instantaneous free separated frame the part of the one-ghost trace due solely to varying χ in the mixed kinetic operators is zero at zero flux. Two complex NS modes give −2 δh/h, the R determinant in [RAMOND](RAMOND.md) gives +2 δh/h. This uses h>0 and includes the two ends of each complex field exactly once. It calculates the constrained trace of a transformation intertwining the free quadratic form with its displacement. An off-shell frame change must carry its Berezinian. The formula fixes neither the nonlinear transformation nor the trace of the interacting projected marked operator at coincidence.

A diagnostic outside the table is +η h J·W/ℓ in the exponent. Its row after division by √g_B m_n is b n/(n+1), b=6η/(4π^(3/2)), since ⟨h⟩_u=3ℓ/u. Adding −b+(2−n)b/2 leaves the first two rows zero yet the second difference is −b/3. The term is allowed by the listed rotation and counting tests alone. It could be tied to other terms by supersymmetry or transport. It is **not** an identified physical vertex. [check_quotient.py](check_quotient.py) verifies the Gaussian, the marked derivative, the calibrated difference and the local phase i^(k²)(−i)^(k²−1)=i.
