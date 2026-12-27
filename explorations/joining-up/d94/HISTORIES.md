# D94. Fixed histories and the clock of the reference

**KNOWN** for the leading current, angular integral and coherent-state overlap. See [the search](SEARCH.md) and [numerical checks](numeric.md). **PROVED within the prescribed source model below** for the estimates with two frequency cutoffs. The model gives examples of both suppression and protection. It assumes control of the hard reference. None of these bounds is a bound on the complete Maxwell experiment.

## What the detector keeps

Use ℏ = c = 1 and metric (+−−−). In the pair frame a history scatters two null legs of energy E on axis a to two on axis b. Write s = 4E², v = (1, ±a) or (1, ±b), p = Ev. At the origin the incoming half-lines end and the outgoing ones start. On each half-line use stress

    E v^μ v^ν δ³(x − v_spatial t)

restricted to its half of the time axis. Its divergence at the vertex sums to Σ ηp δ⁴(x) = 0 with η positive for outgoing and negative for incoming legs. Each side of the event carries (2E,0). A second history uses a reference pair with the same total momentum in place of the signal. The signal species can be in vacuum on that branch. Labels are invisible to this stress. We compare specified paths, without inferring their probabilities from the stress.

For a smooth event convolve **all four legs together** with a real nonnegative smooth kernel ρ of integral one supported in |t| + |x| ≤ t₀/2, t₀ > 0. One choice is a normalised bump proportional to exp[−1/(1−r²)] for r² = 8(t² + |x|²)/t₀² < 1 and zero elsewhere. Convolution preserves conservation and gives a smooth transition of finite duration. The straight rays still extend to infinity. We give a version with a compact difference of stresses below. Simply switching a stress on and off would introduce extra forces.

Couple these prescribed sources linearly to the free radiative graviton field. Retain the joint hard signal and reference and trace just the stated band of transverse traceless (TT) modes. Assume a common incident coherent state of those modes, with any common dressing. Other modes must be retained with the paths or contribute no distinguishing record. The source Hamiltonian is linear in creation and annihilation operators, so its commutator at different times is a scalar. Time ordering thus gives a displacement up to a phase. For a coherent state the magnitude of the matrix element of a displacement f is exp(−‖f‖²/2), by normal ordering. Hence the joint off-diagonal element acquires in modulus the factor

    V = exp(−Γ),     Γ = ½ ‖f_signal − f_reference‖²_band.

The diagonals stay fixed. We assume the hard phases can be compared. Discarding orthogonal hard reference states instead would remove the fringe even at G = 0. An extra branch-dependent displacement in the discarded modes must be added inside the difference. This model neither prescribes a unique gravitational dressing nor counts constraint fields as independent TT oscillators.

## Current and normalisation

Put k = u q, q = (1,n), |n| = 1 in the pair frame. The Fourier transform with phase exp(ik·x) of the half-lines, contracted with a unit TT polarisation, is i F(u,n) ε:J(n)/u, where

    F(u,n) = ∫ ρ(x) exp(iu q·x) d⁴x,
    J(n) = Σ η p ⊗ p / (p·q).

Indeed the two half-line integrals with convergence factor exp(−δ|t|) are 1/(δ ∓ i k·v). Their collinear delta terms give zero after TT projection. Each projected numerator is bounded by E²[1−(n·v_spatial)²], so each projected quotient is bounded by 2E, including near a leg. Also q·J = 0. Translation of a whole event by X multiplies its amplitude by exp(ik·X).

For two simultaneous events replace J by their difference ΔJ. With coupling √(8πG) and measure d³k/[2u(2π)³] as in [Di Vecchia et al., (2.10)–(2.13)](https://arxiv.org/pdf/2204.02378), write

    W(n) = G/(4π²) Σ_pol |ε:ΔJ|²,     A = ∫ W(n) dΩ_n,
    Γ = ∫ W(n) dΩ_n ∫_band |F(u,n)|² du/u.

For one scattering versus a straight spectator, ΔJ = J. In this case their (4.18), or [Addazi et al., §4](https://arxiv.org/pdf/1611.03643), gives

    A = (2Gs/π) [−x ln x − (1−x) ln(1−x)],    x = (1−a·b)/2.

The factor ½ relative to the radiated number per logarithmic interval is essential. For a reference sharing the incoming axis, only the two outgoing axes enter x. For an identical event with a different label ΔJ = 0, so V = 1 in this model. Matching total momentum alone permits either this value or a positive A. For unequal incoming axes use the full difference current.

## Lab band with a common soft ceiling

Use a lab band λ < ω < Ω **intersected** with a fixed pair-frame ceiling u < Λ ≪ E. Let γ be the boost factor, β its speed and μ the cosine between n and the boost. Then

    d = γ(1+βμ),    ω = d u,    l = λ/d,    h = min(Λ, Ω/d).

Integrals are zero when h ≤ l. The measure is invariant and changing TT basis under the boost adds only a polarisation rotation and gauge terms killed by current conservation. Thus we can integrate in pair-frame angles with these limits. This restriction leaves the part of the lab band above the soft ceiling unanalysed.

Write ln₊ y = max(0, ln y). Uniformly in boost direction and magnitude,

    0 ≤ Γ ≤ A ln(Ω/λ)                            (0 < λ < Ω),
    Γ = A ln(ΩT) + O(1)                         (λ = 1/T, ΩT ≥ 1).

Here and below the constants may depend on the fixed event geometry, E, G, t₀, Ω and Λ. To see the second line, |F| ≤ 1 and 1−|F|² ≤ (ut₀)²/2 by averaging 1−cos over two independent points of ρ. Replacing |F|² by 1 costs at most A(Λt₀)²/4. The remaining radial integral is ln₊[T min(Ω, dΛ)]. Its deficit from ln(ΩT) is bounded by ln₊(Ω/Λ) + ln₊(1/d). The latter variable is at most −ln(1−|μ|), integrable against bounded W uniformly in orientation. This proves both the fixed-band lower bound on V and, for A > 0, its decay proportional up to fixed factors to (ΩT)^(−A) as the lower edge falls. The estimate includes all boosts with γt₀ ≤ T. In the pair frame alone replace Ω by min(Ω,Λ).

## Matched events separated in time

Move a copy of the scattering by proper time τ > 0 along the pair centre. The two histories have identical leading currents at u = 0. Now use W and A for **one** event against a straight spectator and insert

    P(uτ) = |1 − exp(iuτ)|² = 2(1−cos(uτ))

inside the radial integral. Fixed τ gives Γ ≤ A(Λτ)²/2 even if λ tends to zero, since P(z) ≤ z². At fixed λ the additional bound Γ ≤ 4A ln(Ω/λ) holds for any delay. With λ = 1/T and γτ ≤ T we get

    Γ = 2A ln₊[τ min(Λ,Ω/γ)] + O(1),
    Γ ≤ C Ωτ/γ.

A sufficient fit condition for the two smoothed vertices is γ(τ+t₀) ≤ T. The first estimate follows as below. The second also holds without a fit condition.

1. Replacing |F|² by 1 again costs a bounded amount. Extending the lower edge to zero costs at most A(τ/(T min d))²/2 ≤ 2A, since min d ≥ 1/(2γ). This bound includes empty intervals.
2. Set B(y) = ∫₀ʸ P(z) dz/z. Then B(y) ≤ y²/2 and B(y) = 2 ln₊ y + O(1) by integrating cos(z)/z by parts above 1. In ln₊(τh) replacing d by γ costs at most |ln(1+βμ)|, bounded by ln 2 − ln(1−|μ|). This proves the first estimate.
3. For the upper bound put r = Ωτ/γ. Since h ≤ Ω/d, the integral is at most 4π sup W times ∫₀¹ B(r/x) dx. This uses 1+βμ ≥ 1−|μ|. This last integral is r ∫ᵣ^∞ B(y) dy/y² ≤ const × r by the preceding bounds. This proves the second estimate.

Thus for τ = c T/γ with fixed 0 < c < 1 subject to fit, the exponent grows if ΩT/γ² tends to infinity and A > 0. It tends to zero if ΩT/γ² tends to zero. For example a boost proportional to T/t₀ with proportionality less than 1−c fits in the latter regime. This crossover concerns the selected lab band. With the entire frequency band specified in the pair frame one instead sets d = 1 and uses that frame's duration for a time-dependent lower edge. A statement about the log coefficient alone misses the delay dependence.

## A separate finite-duration source model

For a check with identical stress outside a finite interval take a single smoothed scattering S with distinct unoriented axes, and let U_X translate a stress by X. Use the following signed difference between two histories, with L > 0,

    ΔS = ∏_{j=1}^4 (1 − U_{L v_j}) S.

Place the eight events with an even number of translations on one branch and the eight odd events on the other, counting multiplicities. Each branch is a sum of positive-energy conserved histories. The event at the origin can carry the signal, with the others supplied by the reference. This costs eight incoming pairs on each branch. It is an externally specified network of independent sources. On leg j its own factor cuts its half-line to a signed segment of length L in coordinate time. The other factors translate that segment. Thus ΔS before smoothing has support between 0 and 4L and the two branches have identical stress outside this span after allowing for the smoothing. In the lab all increments have positive time component, with total 4γL since Σ v_j = (4,0). It suffices that γ(4L+t₀) ≤ T.

With λ = 1/T, the same W and A for a single scattering give

    Γ = 18 A ln₊[L min(Λ,Ω/γ)] + O(1),     Γ ≤ C' ΩL/γ.

Indeed the radial factor is now P_n(z) = ∏ⱼ [2−2cos(z q·v_j)] at z = uL. It is bounded by 256 and by a constant times z⁸ near zero. This gives the same bounds up to constants for smoothing and the lower edge as before, and the same upper-bound argument with B replaced by the integral of min(256, const × z⁸) against dz/z. For the logarithm expand the four factors in frequencies q·Σ m_j v_j with m_j in {−1,0,1}. The frequencies zero for every n have m = (r,r,−r,−r) in incoming then outgoing order, because the two spatial axes are linearly independent. Their constant coefficients sum to 16 + 1 + 1 = 18. For every other frequency w(n), the integral of exp(iwz)/z from 1 to any upper endpoint ≥ 1 has modulus ≤ const + ln₊(1/|w|), by splitting at 1/|w| and integrating by parts. This is angularly integrable since w is a nonzero constant or an affine function of a polar cosine with nonzero slope. The bound permits an angle-dependent upper endpoint. Integrating the constant term and replacing d by γ as above gives the stated estimate. The constants need not be uniform as the two axes coalesce.

## What remains open

The finite network closes the difference of classical stresses. It supplies neither a Maxwell apparatus implementing those paths nor a calculation of its success probability. A real detector would need a preparation of the reference, a joint measurement, control of phases and recoil, and a specification of the modes beyond this band. The smooth source is explicit, while the sharp frequency selection is still an ideal measurement. We have no bound on the omitted radiation, the gravitational constraints of a full dressed experiment or the errors in the leading approximation uniform in a growing boost range. These fixed histories do not replace a spin-two packet calculation.
