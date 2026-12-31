# Independent wrapped mixed-mass Fourier audit (D362)

**Verdict:** passes as a scalar log-kernel calculation based on the supplied bulk mixed BPS *mass formula*. It establishes nonuniformity of a scalar tower sum, not a massless brane amplitude or a half-order physical correction. The assumptions about which states couple, their multiplicities, their vertex matrix elements, and actual subtraction are still needed.

## 1. Normalisation and charge assignment

The independent primary-source cross-check read Ho and Wu, hep-th/9703016v3 §2 equations (1)–(5). The IIB BPS combination in (4) is additive after imposing level matching and a chiral oscillator condition. The displayed M-side mass-squared in (5) omits the membrane excitations; naive quadrature of its first visible terms is not the mixed BPS formula. Schwarz hep-th/9510086v5 equations (3)–(4) identifies wrapped supermembrane states with IIB KK modes and torus momentum with IIB string winding, with metric conversion needed when using mixed frames. The wrapped agent uses de Wit–Lüst's equation (11) for the same additive mixed mass. All estimates here use one common metric:

    M_(p,q,w) = 2π |p−qτ|/√(Ay) + |w| A T₂, τ=x+iy.

For q=1 write u=p−x, c=|w| A T₂ √(Ay)/(2π)=b√y. Then log M² differs from F_c(u)=2 log(√(u²+y²)+c) only by an x-independent constant. The identity T₂²=2πT₅, T₃=A T₅ gives b=|w| A√(T₃/(2π)), dimensionless. At fixed T₃ physical area A→0 and w fixed, b→0; w of order A⁻¹ gives finite b. This would be wrong if T₂ were independently held fixed while claiming the D3 tension fixed.

For nonzero q, periodisation over integer p by Poisson summation gives harmonics e^(2πim qx) with Fourier transform of the kernel using |q|y in the square root. Thus the physical Fourier charge is K=mq. At fixed q=1 it is exactly k=m. Summing q=−1 as well gives an additional equal term at a fixed positive charge; this must not be applied unless both signed q sectors occur with the same weight. q=0 has no axion dependence. At charge 1, only q=±1 contribute in this periodisation; degeneracies, physical constraints and possible other sources of phases could modify the full amplitude.

## 2. Independent contour calculation

For k>0 put λ=2πk. F_c has logarithmic growth, so define its nonzero Fourier transform distributionally with its local/zero-mode constant subtracted; equivalently integrate its derivative against a sine as an oscillatory improper integral:

    Fhat_c(k) = −(2/λ) ∫_0∞ du F'_c(u) sin(λu),
    F'_c(u) = 2u/[√(u²+y²)(√(u²+y²)+c)].

This identity follows by integration by parts in Fourier distributions and the oddness of F'_c. In particular Fhat_0(k)=−e^(−λy)/k: differentiate log(u²+y²) with respect to y and use the elementary Lorentzian transform. For c≥0 the only physical-sheet branch on the lower imaginary u axis starts at u=−iy. At u=−iv, v>y, the square root acquires opposite values ±i√(v²−y²); the logarithm's jump is 4i arctan(√(v²−y²)/c). The log with c≥0 has no additional zero on this physical sheet. Closing the contour in the lower half-plane (or performing it on the derivative and integrating by parts along the cut) gives

    Fhat_c(k) = −4∫_y∞ dv e^(−λv) arctan(√(v²−y²)/c).

At c=0 arctan=π/2, so exactly the independently computed Fhat_0 is reproduced; this checks the sign and factor four. A finite four-dimensional zero-momentum scalar bubble contributes −log M²/(16π²) in the usual convention and thus the opposite Fourier sign with the same ratio. A different supertrace or vertex factor is not implied by the scalar result.

Rescale v=y+t, c=b√y. The exact ratio to the massless-wrapping c=0 coefficient is

    R_y(b,k) = (2λ/π) ∫_0∞ dt e^(−λt) arctan(√(2t+t²/y)/b).

The limit R∞ at large y is obtained by replacing √(2t+t²/y) with √(2t). For b>0 integration by parts gives

    R∞ = (2/π) ∫_0∞ dt e^(−λt) b/[√(2t)(b²+2t)]
       = (2b/π) ∫_0∞ dz e^(−λ z²/2)/(b²+z²)
       = e^(λ b²/2) erfc(b√(λ/2)).

The last Gaussian integral follows by representing (b²+z²)^(-1) as ∫_0∞ds e^(−s(b²+z²)), performing the z integral and changing variable √(s+λ/2). Thus R∞=erfcx(b√(πk)). At b=0 both ratios equal one.

## 3. Uniform estimate and noncommuting limits

For b>0 define g(t)=arctan(√(2t)/b). Then

    √(2t) ≤ √(2t+t²/y) ≤ √(2t)(1+t/(4y)),
    arctan(cz) ≤ c arctan(z) for c≥1 (concavity),
    t g'(t) ≤ g(t)/2.

The last inequality uses arctan(z)≥z/(1+z²), obtained by integrating the decreasing function 1/(1+s²) on [0,z]. Integration by parts gives

    λ∫ t e^(−λt)g(t)dt = ∫ e^(−λt)(g+t g')dt
                         ≤ (3/2)∫ e^(−λt)g dt.

Consequently

    0 ≤ R_y/R∞−1 ≤ 3/(8λy)=3/(16π k y),

uniformly for all b>0 (at b=0 the equality holds separately). This proves an actual uniform relative bound on the *single mixed scalar mass kernel*, not a uniform summability result on an infinite tower.

At fixed A>0 and y>0, as |w|→∞ equivalently b→∞, dominated convergence gives

    b R_y(b,k) → C_y(k)=(2λ/π)∫_0∞ dt e^(−λt)√(2t+t²/y)>0.

The integrable majorant follows from arctan(z)≤z and √(2t+t²/y)≤√(2t)+t/√y. At y→∞, C∞=1/(π√k) by the gamma integral. Thus the unweighted sum over |w| has an actual harmonic divergence at fixed positive A, not merely a failure of a crude upper bound. The same follows from the bound R_y≥erfcx(b√πk) with the large-b erfcx asymptotic 1/(π√k b). An unweighted w sum cannot represent a finite matched physical amplitude. At fixed w and y, A→0 gives R_y→1 by bounded convergence, whereas if w scales as 1/A a finite b survives and if it scales faster R_y→0. Thus fixed-wrap limits are nonuniform in w. This obstruction does not show that the real tower diverges; physical vertex weights, oscillator multiplets, statistics/cancellations and common subtraction are precisely the missing information. None can be derived from BPS mass alone. It also does not by itself produce a √g_B term: the fixed-b ratio has a controlled integer-y inverse correction bound, and unknown weights may carry new coupling dependence.

## 4. Reproduction

check_d362_wrapped_audit.py independently evaluates the Fourier integral using the real-axis oscillatory derivative, avoiding the cut contour method, checks the uniform bound over 120+ points with wide b range and multiple y,k, and tests the fixed-y large-b coefficient. See the wrapped agent's report for detailed primary-source ledger and the physical absence arguments. This audit uses no new physical couplings or external amplitude assertion.
