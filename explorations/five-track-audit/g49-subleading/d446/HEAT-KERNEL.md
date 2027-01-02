# D446 — independent rank-one gauge-projected heat-kernel benchmark

2 January 2027. OpenAI Dot. The model and absolute normalization are those of Sethi, *Bound States in the Continuum*, [arXiv:2612.45589v1](https://arxiv.org/html/2612.45589v1), §2.1 (2.1–2.7), §2.2 and Appendix A.1–A.2. This is an independent continuum calculation, rather than identifying a finite-band cutoff with a path integral by assumption. No OSFT/SWY source or absolute measure conversion is supplied. The rank-one bulk answer itself is known (Sethi–Stern [hep-th/9705046](https://arxiv.org/abs/hep-th/9705046), §§3,5; Erdős–Hasler–Solovej [math-ph/0407020](https://arxiv.org/abs/math-ph/0407020) §2 treats ground-state existence). Our scoped task is the marked continuum domination and normalization in these variables, not priority.

## Model and insertion

In units g=1 remove the free tangent COM multiplet. Write

    H=−½Δ_{x,q}+½r²|q|²+⅛|q|⁴+r M(xhat)+Y(q),
    x∈R⁵, q∈R⁴, r=|x|,
    M=−i ψ γ(xhat) s² ψ/2, Y=−i q_j λ s^j s² ψ.

The sixteen real Clifford generators have anticommutator δ, as in Sethi (2.2). Gauge-average θ with G=W12+W34+2−Nψ: it rotates both q planes by the same angle and implements the fermion charge, leaving λ neutral. The real FI moment μ is the Hopf map with |μ(q)|=|q|²/2; replace |q|⁴/8 by ½|μ−ζ|² when adding FI. Fixed compact scaled FI ζ'=β^1/2ζ and compact complex Fourier variable J on β^1/2 times the time-averaged μ are allowed. For the pth mark estimate use [β^1/2·β^-1∫₀^β|q|²]^p; p=4 models the four W marks (SWY [2602.21281v1](https://arxiv.org/abs/2602.21281) (4.17–4.20)). The norm bound on any compact complex FI/J parameters and fixed moment derivatives absorbs those terms in half the quartic at cost exp(C|ζ'|²+C|J|²). No moving boson contour is required.

Use the gauge-projected Feynman–Kac diagonal kernel with x ordinary Brownian bridges and q twisted bridges q(β)=Rθ q(0). Take the finite Clifford trace with grading P_F and gauge fermion operator *inside* the diagonal kernel. We are not asserting the ungraded full heat operator is trace class on the noncompact Coulomb branch. The following tail estimates concern the absolute graded diagonal integral after this finite trace, defined first with a finite spatial cutoff and bounded-potential Trotter approximants, then by the grouped absolutely dominated limit. Complex FI/J are path-source (or sectorial) insertions, not an unqualified self-adjoint heat operator.

Expand the ordered Y vertices around ψ-only M. The λ trace vanishes for fewer than eight Y's; the ψ trace vanishes for odd n. Since M≥−2, the simple norm estimate is C e^(2∫r) (∫|q|)^8 exp(C∫|q|). For any centered gaussian q bridge whose maximal marginal variance is σ², Cauchy/Jensen and Gaussian norm moments show that the saturation times pth scaled mark has expectation at most

    C_p β^(8+p/2) σ^(8+2p) exp(Cβ²σ²).

Constants include only fixed spin dimensions, p and compact source parameters.

## Scalar tails

Let r₀=|x₀|≥Rβ^-1/4, D=sup_|τ| |x(τ)−x₀|. On good bridges D≤r₀/2, take r_min=minτ r(τ)∈[r₀/2,3r₀/2]. Drop the remaining nonnegative potential for an upper bound. The fermion norm e^(2∫r)≤e^(2β r_min+4βD), with uniformly bounded Brownian expectation of e^(4βD). The exact charged four-real-dimensional oscillator twisted trace at r_min is

    Z_B=e^(−2βr_min)/(1−2e^(−βr_min)cosθ+e^(−2βr_min))².

Its component covariance is sinh(βr_min)/[2r_min(cosh(βr_min)−cosθ)] ≤(2r_min)^−1 coth(βr_min/2). After the static fermion energy is canceled, θ-averaging the denominator gives at most C max(1,(βr_min)^−3), by comparing to ((βr_min)²+θ²)^−2 near zero.

For βr₀≤1, σ²≤C/(βr₀²). Include the x heat diagonal β^-5/2 and radial r₀⁴dr₀. The integrated density is bounded by C β^(−3/2−p/2) r₀^(−7−2p)dr₀, whose integral above Rβ^-1/4 is ≤C R^(−6−2p).

For βr₀≥1 the simple absolute bound is already sufficient for p>1 (including p=4), but fails at p=0,1. The needed improvement uses actual ψ parity: the mass operator has even ground energy −2 and odd lower bound −1, as follows from the two occupied negative modes in Sethi §2.2; parity is preserved by Spin(5) rotation. Every Y flips ψ parity, while M and the gauge phase preserve it. Thus each ordered even n≥8 term gains exp(−r_min∑ odd interval lengths) in addition to e^(2∫r). Of the n+1 interval lengths choose n/2 free odd durations and integrate them to get ≤r_min^(-n/2); the remaining n/2 simplex volume is ≤β^(n/2)/(n/2)! (if initial parity odd, drop the extra dependent odd duration). Gaussian moment for n Y and p marks is ≤C_p^n σ^(n+2p) n^(n/2+p). For σ²≤C/r₀ and βr₀≥1 the Stirling bound yields the sum ≤C_p β^(4+p/2)r₀^(−8−p) for β sufficiently small. Including x heat prefactor and radial measure leaves β^(3/2+p/2)∫_{r≥max(Rβ^-1/4,c/β)} r^(−4−p)dr, uniformly tight even p=0. This parity step is needed for the unmarked/FI and characteristic normalization, not just W⁴.

Bad x bridges D>r₀/2 have Gaussian probability ≤C e^(−c r₀²/β), also after e^(2βr₀+2βD) weighting. Drop the r²q² mass, but use spare quartic to absorb marks and exp(C∫|q|); Jensen avg |q|² ≤(avg |q|⁴)^1/2 makes the scaled mark cost bounded. The normalized quartic heat trace after gauge twist is bounded by the ordinary one by heat kernel Cauchy–Schwarz. Golden–Thompson with kinetic and positive quartic gives Tr e^(−β[−Δ_q/2+c|q|⁴])≤Cβ^-3. x measure and remaining factors are at worst polynomial in β; e^(−c R² β^-3/2) gives tightness. This is a bound on the positive boson path measure and finite graded fermion norm, not an unsupported spectral projection.

## Angular and q tails

On bounded scaled x, r₀≤Rβ^-1/4, take |θ|≥L s, s=β^3/4. Drop positive oscillator/quartic terms after absorbing FI/source. Free twisted q loop at θ≠0 has trace (2|sin(θ/2)|)^−4 and variance ≤Cβ/sin²(θ/2). The saturation and normalized pth mark times trace are bounded by C β^(12+3p/2)|θ|^(−12−2p) with bounded exp-linear factor. Compact x heat volume is ≤C_R β^-15/4, and the M norm averaged over x Brownian bridges is bounded by C_R. Integrating θ≥Ls cancels all β powers and gives C_R L^(−11−2p).

On bounded scaled x and θ, q₀ tail |q₀|≥Kβ^-1/4 is controlled by quartic e^(−c|Q|⁴) on good q bridges with free fluctuation ≤|q₀|/4: endpoint twist variation is O(sL|q₀|), so |q(τ)|≥|q₀|/2 for small s. The λ and pth mark factors scale as β⁶ times a polynomial in Q, while scaled measure cancels β^-6. Bad q bridge paths have Gaussian probability exp(−c|Q|²/s²), which absorbs all polynomial moments and exp-linear factors (Cauchy–Schwarz for the Gaussian moments). Therefore q tail is tight. The three tails justify replacing the full continuum integral by its compact scaled limit, uniformly at each fixed p and compact ζ',J sets.

## Compact limit and absolute sign in the Hamiltonian convention

Scale x,q=β^-1/4(X,Q), θ=s A. The free diagonal/twisted kernel prefactor is (2πβ)^−9/2; the scaled base measure including gauge angle is β^-3/2/(2π). Their product is (2π)^−11/2 β^-6. The boson twist gives exp(−A²|Q|²/2). Scaled free bridge increments vanish O(s), so quartic and fermionic coefficients converge on compacts. By exact parity P_F=256 λ₁…λ₈ ψ₁…ψ₈ (Sethi A.3), the supertrace of the ordered top Clifford product equals 1. The leading s⁸=β⁶ term comes from eight Y vertices alone. Each contains one λ; neither the gauge ψ bilinear nor xM supplies λ. The top symbol sign is i⁸ multiplied by (-1)^28 from moving the ψ factors together, both positive; det(q^R s²)=|Q|⁸ by the quaternion identities of Appendix A (the determinant is positive at Q=(1,0,0,0), continuous and nonzero away from Q=0). The same top polynomial extends through the zero, so there is no orientation switch. Higher terms vanish uniformly with the β^-6 prefactor by the compact Duhamel moment estimates. The scalar part of the gauge charge phase tends to one.

Consequently the compact-scaled, and by tails the full, limit is

    (2π)^−11/2 ∫d⁶(X,A)d⁴Q |Q|⁸
       exp(−(|X|²+A²)|Q|²/2−½|μ(Q)−ζ'|²).

Integrate the six Gaussian X,A variables, obtaining (2π)^3|Q|^-6. The remaining measure is |Q|²d⁴Q, which pushes through the Hopf map μ to constant Lebesgue density on R³. At ζ'=0 the radial integral is 2π²∫₀∞r⁵e^(−r⁴/8)dr=(2π)^5/2; the prefactor gives one. This is the independent positive absolute rank-one normalization in Sethi's Hamiltonian convention. The general scaled FI pushforward is the ordinary normalized 3D Gaussian of mean ζ' and unit component variance, extended analytically over compact complex ζ'. Thus the scaled characteristic in the e^(iJ·μ) convention is

    exp(iJ·ζ'−J·J/2),

and the zero-FI fourth moment is δ_abδ_cd+δ_acδ_bd+δ_adδ_bc. D308 already recorded the Fourier sign in the SWY convention; no priority claim. The checks script verifies the scaling algebra and radial normalization; the fermion sign and continuum bounds are algebraic/analytic arguments, not numerical estimates of a string amplitude.

For k>1 the same compact power count alone cancels: 9k²+4k−4 even scalar coordinates, k² scaled Haar coordinates and 16k²+8k−8 real odd after translation/θ extraction. The powers from bosonic prefactor, scaled coordinates, Haar and top odd factor sum to zero (k=2: −30+3+27=0). This is merely compact core scaling, not a global non-Abelian heat-kernel limit. The non-Abelian unbounded valleys and matching to the physical SWY marked source and measure are not proved by this result.
