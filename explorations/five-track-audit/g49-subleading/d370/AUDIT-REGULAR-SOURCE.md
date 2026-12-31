# Independent check of the D370 regular scalar / constant-flux source

31 December 2026. Cold read of [REGULAR-SOURCE](REGULAR-SOURCE.md), [D345 UNIFORM §§1–2](../d345/UNIFORM.md) and the source normalisations. **Pass for the stated relative leading spectator sector and DBI soft kinetic/current tests.** Neither this check nor the original note determines the full physical half-order. No specialist validation.

## 1. Scalar pair, seagull and actual auxiliary distribution

Averaging the six relative scalar directions of the SWY/GG leading mass r|χ−dΦ|² with free point covariance C_L gives exactly (D345)

    (1+2d² C_L r)^(-3) exp[−hr/(1+2d² C_L r)].

Its first variation is d² C_L(2hr²−6r) exp(−hr). At fixed r>0 this is −d² C_L ∇χ·(χ r exp(−hr)), with no surviving full-space integral. With the retained quartic and ordinary source derivatives the absolute integral is finite: the conditional mean of hr is 3, and the radial first absolute-moment majorant is 12 d² C_L r times the leading weight r^(2+2n) exp(−a r²). Thus a full real-cycle Fubini argument is also valid in this specified class; the singular separated trace is not the right dominating measure.

Independently differentiate the leading SWY saturated transform

    T₀=∂_h⁴(1/(h²+σ²))/16.

Since ∂_h exp(−hr)=−r exp(−hr), multiplying by the pair plus seagull gives δT=d² C_L(6∂_h+2h∂_h²)T₀. At σ=0 this yields δT/T₀=48d² C_L/h, sign and coefficient both checked. Multiplying by h² is an exact total derivative 2d² C_L ∂_h(h³∂_h T₀); hence integrating from H to infinity gives

    B_H=−2d² C_L H³∂_H T₀
       =30d² C_L H⁴(σ²−3H²)(3σ²−H²)/(H²+σ²)^6.

Putting σ=Hz shows H^-4 times an integrable rational profile in three real s dimensions; its absolute mass is a strictly positive constant times H^-1. The signed mass vanishes: the elementary radial integrals give

    ∫₀∞ z²(3z⁴−10z²+3)/(1+z²)^6 dz=0.

This is neither an ordinary dominated convergence argument nor an inference from pointwise h/s limits.

The actual Fourier representation at H>0 is the decisive check. Pair B_H with an arbitrary Schwartz test ψ(s), use the original W measure (r=|W|), and obtain

    ⟨B_H,ψ⟩ = 2d² C_L H³/(64π)
                         ∫d³W r⁴ exp(−Hr) ψ̂(W).

The r⁴ polynomial is harmless after a Schwartz transform. The absolute bound is a constant depending on ψ,d²,C_L times H³. Therefore the limiting distribution is exactly zero, not a residual δ or any derivative of δ. This argument does not interchange h→0 with a non-Schwartz moving source; that distinction matters.

## 2. Marked Gaussian edge

For G_a(s)=(4πa)^(-3/2) exp(−s²/(4a)), its Fourier transform is exp(−a r²). An imaginary translation of this Gaussian differentiated in the real source J at zero gives W₃^(2n) in its Fourier transform, with the sign chosen by the leading exp(JW₃) insertion. Odd angular terms vanish and the even coefficient 1/(2n+1) is common to numerator and denominator. The leading trace has h integral ∫₀∞ h² exp(−hr)dh=2/r³, canceling the r³ in T₀. Thus the *same* normalisation cancels, giving the marked surface ratio

    Δ_n(H)=d² C_L H³
         ∫₀∞ r^(6+2n)e^(−a r²−Hr)dr / ∫₀∞ r^(2+2n)e^(−a r²)dr.

The ratio of integrals has scale a^-2, so H=√a u yields d² C_L/√a times u³ and the dimensionless ratio in REGULAR-SOURCE. The weak-coupling statement assumes a fixed positive worldsheet stub (L/α′ fixed and nonzero), so d² C_L is O(g). At u→0 the ratio approaches a finite positive gamma quotient, giving O(√g u³). At u→∞ put z=uR in its numerator: the leading constant is Γ(7+2n) u^(-7-2n), so the surface is O(√g u^(-4-2n)). At fixed finite positive u it is genuinely O(√g), with nonzero coefficient, but the inner 0≤h≤H integral has its exact opposite. All signs agree with the outer-vs-inner CDF convention in D345. No absolute convergence in unscaled s as H→0 has been asserted.

This conclusion concerns the actual scalar pair *and* companion seagull in the fixed unmarked relative action, with the leading marks transported in the same Gaussian transform. It does not remove a marked hard term with independent χ or λ dependence, nor apply the translation to the unknown projected off-shell source. The gaugino shift cancellation is equally conditional on transporting its hard marks.

## 3. Actual regular DBI kinetic Hessian and mixed-source parity

For the active self-dual or anti-self-dual Euclidean background B, B²=−b²I. Then (I+B)^−1=(I−B)/(1+b²); the determinant and symmetric inverse give sqrt(det) (I+B)^−1_sym=I exactly. The transverse scalar kinetic coefficient is unaltered. No small-angle scalar momentum mass denominator appears from this block.

Independently differentiate the DBI root sqrt(1+2(x+y)+(x−y)²) at y=0. Its restriction to y=0 is 1+x and its derivative in y is (1−x)/(1+x). At x=b² this gives the active quadratic coefficient 1 and opposite one (1−b²)/(1+b²). Their half-sum is the Maxwell coefficient 1/(1+b²), half-difference the Pontryagin coefficient b²/(1+b²) (sign of the latter depends on which chirality is active). For constant background and decaying local fluctuations this topological term is a boundary term. Thus the covariance of the physical local Maxwell pole gets the regular even factor 1+b², no new mass. This assumes the leading abelian DBI kinetic theory of neutral single-brane fields, not a proof about all higher derivative or BV terms.

The leading mixed photon current j_μ=i c ηbar^a_(μν)p_ν W^a has j(p)·j(−p)=c² p² W²; antisymmetric terms in the 't Hooft-symbol identity disappear against p_ν p_ρ. Its stubbed free exchange therefore gives the stated local positive coefficient c²W²/[2(4πL)²], already order one relative to the correctly matched leading quartic. Multiplication by 1+b² changes it by relative O(b²)=O(g) on b~√g. The mixed soft derivative M of the actual angle function atan(|b|) b_a/|b| has eigenvalues (1+b²)^−1 and atan(|b|)/|b|. Combining with the Maxwell covariance gives respectively

    1/(1+b²)=1−b²+O(b⁴),
    (1+b²)(atan(|b|)/|b|)²=1+b²/3+O(b⁴).

Thus both eigenvalues are even and analytic about b=0. This is an exact soft *mass-derivative* check and excludes a propagator-origin half-order in this matched leading block. It is not a calculation of all finite numerator contacts or the actual off-shell photon source; a linear-in-b higher-order marked residue has not been excluded by this Hessian calculation. The note correctly retains this restriction. A comparison with a subtracted zero-field quartic must include that quartic exactly once.

## 4. Independent algebra checks and verdict

I recomputed the rational derivatives, signed profile moment, radial scaling and DBI series directly in SymPy; all pass. The common Schwartz limit is particularly useful because the absolute H^-1 mass divergence is explicit. No significant error found, with the fixed-string-unit stub and matched-source qualifications above. This is a controlled leading scalar/soft-pole sector, not a test of the full quantum BV correction, full marked auxiliary trace or regularity of every D367/D369 physical vertex.
