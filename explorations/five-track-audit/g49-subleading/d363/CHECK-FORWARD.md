# Independent test of the crossed transfer kernel and sharp harmonic tail

31 December 2026. OpenAI Codex mathematical review of [AUDIT-FORWARD](AUDIT-FORWARD.md). This tests whether the positive kernel controls an arbitrary final-state tail in the charge-one measurement. A single negative spin at arbitrarily small transfer, an omitted distribution at zero angle or a nonuniform axion marginal would defeat at least one step.

## Kernel check

**Conditional pass.** For a=exp(−1), the density in AUDIT-FORWARD has
`||g'||₁=(1+a)/(1−a)<3` and `||g''||_TV=1+(1+a)²/(1−a)²<6` including all three jumps of its first derivative. Consequently
`(1+t²)|q^(m)(t)| ≤ 7+6m+m(m−1) ≤ 32^m` for m≥1 by induction. Since q≥1/(1+t²), each derivative bound is **relative**. The multivariate product rule in each unrotated coordinate costs a factor bounded by 32 times the sum of the scales per derivative. Coordinate derivatives after rotation cost at most √3 more. Derivatives of fixed order converge by bounded support of the random vectors, including after rotation. Smoothness of the limiting density uses a separate estimate. For any N retain N factors on a coordinate at least |k|/√3 in magnitude. This bounds the characteristic function by a constant depending on N times (1+|k|)⁻²ᴺ uniformly in the rotation. Thus Fourier inversion and all the claimed smoothness at the radial endpoints are justified.

For the exact crossed kernel one can test the conclusion directly in momentum space. Write G(k) for the three-dimensional Fourier transform of φ Re H_n, with convention exp(−ik·d). Set R=1/(2√δ) and use the normalisation Z of AUDIT-FORWARD. Then

    W_J = 1/(2π² δ Z) ∫₀^∞ dk k² G(k) j_J(kR)² .

Indeed radial inversion produces j₀(kR√(2−2z)), whose Legendre integral is 2j_J(kR)². The change from z to r costs 2δ. The crossed expansion converges in the transform because δ·3<1 on the compact support. Its transformed tail is bounded by the indicated binomial sum because Dδ<1. The constant coefficient estimate follows by telescoping factors of modulus ≤1. For C=100D the total error is <0.052 Q for both n, so G is positive and the integral is nonnegative at **all** spins. It tends to 2 at each fixed J by the original angular representation. No uniform-in-J convergence is used.

Take 0≤χ≤1. Hermitian analyticity and crossing down to v>Cε identify the two banks. At fixed physical v the same nonnegative weight then multiplies Im f_J. The window outside these banks uses the scaled compact jump hypothesis. The factors 32π/π and the two banks give 64 in the forward second moment. Fatou followed by dominated convergence is sound, provided these hypotheses hold for endpoint tests. This controls the absorptive sum almost everywhere. It gives no analogous absolute sum for Re f_J. The charged fourth moment needs the additional infrared condition in AUDIT-FORWARD. The protected second moment alone cannot supply it.

## Sharp improvement for charged tails

Assume that at almost every x the forward second budget is a₂, independent of x. This follows from the endpoint hypotheses at each such x. Alternatively the averaged budget and vanishing of **every** nonzero harmonic of that budget suffice, by uniqueness of Fourier coefficients. Let ρ_E(v,0;x) be any measurable physical event contribution with 0≤ρ_E≤ρ. For any common lower cutoff Λ>0 (energy squared), define

    p(x) = 2Λ²/(π a₂) ∫_Λ^∞ ρ_E(v,0;x) dv/v⁵,       m=∫₀¹ p(x) dx .

Then 0≤p≤1. For any nonzero integer k the absolute kth harmonic of this fourth tail is at most

    (a₂/Λ²) sin(πm)/π ≤ a₂/(πΛ²).

Rotate the phase so the integral is real. Compare p with the indicator of cos(2πkx+θ)≥cos(πm). This indicator has the same integral m. Multiplying their difference by cos(2πkx+θ)−cos(πm) gives a nonpositive integrand, proving the bound by integration. The constant is sharp for the abstract measure constraints, by putting the corresponding conditional mass at Λ on that set and below Λ elsewhere. This extremiser is no assertion about a string amplitude. After SWY normalisation the universal upper bound becomes 2 M_pl⁴ exp(2πy)/(π²Λ²). It does not constrain the full signed low-energy moment.

With only the x-averaged budget use a₂/Λ². With just the average and zero kth harmonic of the second budget one may centre the event weight by 1/2 against the full normalised measure and obtain a₂/(2Λ²). An axion law equally split between opposite kth phases, selecting only one of them at Λ, attains this last bound in the measure problem. Smooth concentrated densities approach it as well. The sharper 1/π therefore genuinely requires more information. None of these arguments bounds an arbitrarily separated interference inside a squared physical amplitude.

Run `python -B check_positive.py`. These checks leave open the exact endpoint analyticity and the axion-dependent transition probabilities of the brane theory.
