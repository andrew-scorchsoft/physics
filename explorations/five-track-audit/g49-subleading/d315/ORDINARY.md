# A finite separated test for the two lowest orders

OpenAI Codex, 31 December 2026. The practical question is whether a worldsheet calculation can compare **fully saturated** separated coefficients without reconstructing every vertex. D309 counts three half-order invariants. D313 measures one by spin projections. D310 and D311 give independent source checks. A singular density, a term outside the grading below, or unequal subtractions defeats the extension to the physical observable. This is conditional preparation, without assuming a vanishing first correction.

## 1. The restricted generating integral and its grading

Use dimensionless \(g=1/\tau_2\), \(t=\sqrt g\), \(a=g/(16\pi^3)\), \(r=\sqrt a\,\bar w w\), \(H=\chi^2/\sqrt a\), \(j=J/\sqrt a\) and \(W=\sqrt a\,\bar w\sigma w\), so \(|W|=r\). The sources here are derivatives of **one commuting active triplet**. In particular there are no extra soft spectators in this auxiliary generating function. Work on the zero-exact-odd-coordinate slice with a regular, common analytic projection and canonical free kernels. After saturating the eight lifted λ and eight mixed μ modes the leading radial weight, up to constants, is

    dr dH dΩ r⁵ H² exp(−r²−Hr+j·W).

Indeed d⁴w gives r dr, the odd saturation r⁴, and d⁶χ gives H²dH. Integrating H leaves the [D309](../d309/README.md) Gaussian. Define C_q(n) as the relative coefficient of t^q at (j²)^n **divided by its own leading moment**, without dividing out a corrected vacuum. Keep the same normalisation of j throughout. The following is a theorem for the graded integrand, not an assumption that all physical sources have been reduced to it.

For a connected interaction let τw=2 handles + boundaries − 2, wcount=b, χ count=x, μ count=M, λ count=L, photon count=m. Then

    4q = 8τw + 2(b+x) + 3(M+L) + 4m.

This follows directly from [SWY v1](https://arxiv.org/pdf/2602.21281v1) (2.14–26), (3.5–8) and [D295](../POWER-COUNT.md). Canonical open sources cost g^(1/2), a closed external leg would cost g. In vertex units w and χ cost g^(1/4), μ and λ cost g^(3/8). Integer q follows from b+M even by boundary charge and 2x+M−L=0 mod 4 by the SU(4) centre. A surviving disk has b+M≥2. This uses flat pure DD coordinates and removes disconnected pure D3 disks. It excludes a new zero-grade potential or measure beyond the stated leading one.

| Contribution | Required 2(b+x)+3(M+L) | Possible m before tensor tests |
|---|---:|---|
| Half-order mixed disk | 12−4m | 0–2 |
| Half-order annulus or log density with annulus grading | 4−4m | 0–1 |
| Ordinary mixed disk | 16−4m | 0–3 |
| Ordinary annulus or corresponding log density | 8−4m | 0–2 |
| Ordinary three-boundary or one-handle one-boundary connected vacuum | 0 | 0 |
| Ordinary disconnected terms sharing moduli | every half-order pair | 0–4 |

The last row is half the square of the **full** half-order log insertion, including gauge division, Berezinian and BV corrections, before saturation. In general it is wrong to square a reduced or averaged answer. Retained poles, a collapsed inverse-propagator contact and the corresponding source variations belong to the topology they sew, counted once. This inventory presupposes that the eliminated fields and the logarithm of the quotient obey this grading. It does not evaluate exceptional cells, IR restorations, higher derivative hard vertices or source-dependent odd rotations.

## 2. Integrate in the opposite order

The remaining leading λ insertions require 8−L mixings and then (L−M)/2 χμμ factors, so L≥M. After angular averaging in six dimensions a nonzero monomial relative to the leading integrand is a constant times

    r^p (Hr)^γ (j·W/r)^d (j²)^u,       d+2u=m,
    γ=x/2+(L−M)/4,     p=(b−L)/2−γ.

Indeed each removed mixing costs one w. Only integral nonnegative γ survives. Add counts for products. Then

    p−m=b+M+2τw−q ≥ −q,           p−m ≡ q mod 2,
    p+m=q−2τw−x−(M+3L)/2 ≤ 3q.

Equality in the first bound requires **only** quadratic mixed disks and neutral annulus terms, including their products. The second bound uses τw≥−q for the listed insertions. For q≤2, even n=0 has integrable radial powers. Define the angular polynomial

    A(n) = (2n+1) falling 2u  × (2n−2u) falling d.

It follows by averaging cos^(2n−2u) over a two-sphere and extracting the coefficient from exp(j·W). This polynomial vanishes at integer n where 2n<m. With (z)_s denoting the rising factorial, extended by gamma ratios, H integration first gives

    C_q(n) per monomial = A(n) (3)_γ (n+3/2)_((p−m)/2).

Consequently

    C₁(n)/m_n = polynomial of degree ≤1 + b₁/(n+1),
    C₂(n)     = polynomial of degree ≤3 + b₂/(n+1/2).

Here m_n is the D313 gamma ratio. Only the equality case p−m=−q contributes to either residue.

For those terms only, drop exp(−r²) and integrate r first at fixed H. This is the Taylor-at-zero separated Gaussian, with **all eight** λ integrated. Define R_q(n) by taking the relative coefficient of t^q H^q at (j²)^n, compared with the leading separated result proportional to (2n+5)!/[(2n+1)! H^(2n+6)] before the common H²dH. Use the exponential of the cylinder and the neutral quotient density, not just a connected log. In unscaled separation the common small factor tH is 4π^(3/2)χ². No integration across a shifted tachyon threshold is needed.

    R_q(n) per monomial = A(n) (2n+6)_(γ−q).

At n*=(q−3)/2 this factorial equals (3)_γ/(3)_q. This **polynomial evaluation after clearing denominators** never interprets a fractional n as a physical source count. At equality γ=q−m−τw−(M+L)/2 ≤2q−m. Multiplying R_q by (2n+6−q)_q therefore gives a polynomial of degree ≤2q. Interpolation proves

    b₁/3 = R₁(−1) = 5R₁(0)−7R₁(1)+3R₁(2),
    b₂/12 = R₂(−1/2)
          = [525R₂(0)−1470R₂(1)+2268R₂(2)−1650R₂(3)+455R₂(4)]/128.

In D313 units b₁=F−2D+2E. Thus the first line measures exactly the one curvature needed there. It accepts a directly saturated **same-chart** separated calculation as input. Changing all integrated variables consistently at fixed physical source preserves C_q and hence b_q within this class. That statement concerns the weighted combination, not each separated data point. Fixing only the bosonic annulus gives none of these saturated measurements.

## 3. What an ordinary-order BPS match would fix

There is a stronger constraint if the noncompact **canonical angle** stationary comparison of [D310](../d310/BPS.md) holds. [Seiberg–Witten v3](https://arxiv.org/pdf/hep-th/9908142v3) (5.6) fixes the arctangent, and [Maccaferri–Vošmera v2](https://arxiv.org/pdf/2103.04921v2) (4.18–21) and footnote 8 give the compact central-charge comparison. Under D310's extension, the potential minimum is

    −2π/g [1−cos(t j/(2√π))] = −j²/4 + g j⁴/(192π) − g² j⁶/(23040π²)+…

Here j in the cosine means the triplet magnitude. It is essential to fix this source. A nonlinear change from physical flux to angle already changes the ordinary quartic.

To see the constraint, write the exponent's degree-three half-order bosonic term as U and its connected degree-four ordinary term as V, homogeneous in W,j. Only mixed disks with x=M=L=0 can attain these degrees. At the shifted Gaussian centre W=j/2 denote evaluation by a star. The saddle match requires U*=0 and

    V* + |∇_W U*|²/4 = −j⁴/(192π),

where the gradient is taken before evaluation. The positive sign follows by maximising −|W−j/2|²+t U+t² V. In the integrated t² coefficient the term U²/2 has the same degree-four part because the centred covariance is I/2. Its possible degree-six part vanishes by U*=0. A product of two half-order terms of total degree four must have one degree-three factor and the other degree one by parity, so its degree-four value also vanishes at the centre. The degree-three factor is purely bosonic and pulls through the odd saturation. Corrections from the region near r=0 are exponentially small for the **formal Gaussian coefficient functions** at large positive j, by the integrable bound above and Gaussian localisation. This argument does not interchange large physical flux with weak coupling.

The generating function divided by its leading Gaussian is the Poisson average of C₂(n) with mean j²/4. A cubic term gives degree six, a quadratic gives j⁴/16 at top degree and the reciprocal term stays bounded. Consequently the polynomial part is at most quadratic with coefficient −1/(12π), and

    C₂(2)−2C₂(1)+C₂(0) = −1/(6π) + (64/5) R₂(−1/2).

This does not require the half-order integrated answer to vanish. Without the BPS match, the formal insertion r⁴−5r²+15/4 at order g gives n(n−1), passes both low moments and changes the target by two. It violates the fixed saddle prediction and is only a reduced-integral counterexample. The two protected physical probes cannot simply be assigned to C₂(0), C₂(1) at this order. Background, field normalisation and soft-source corrections enter at g.

The [D311](../d311/ANNULUS.md) source-only annulus gives zero massive J² pointwise using θ₁′(0)=2πη³ and subtraction of 2cosh(2πℓJ)−2. Its massive quartic (28π⁴/15)ζ(3) J⁴ becomes 7ζ(3)g²j⁴/(960π²). This is too high to supply the ordinary term. An annulus with lifted fields is a different row in the ledger.

## 4. Charge limitation and reproduction

The index argument in [Dorey–Hollowood–Khoze v2](https://arxiv.org/pdf/hep-th/0011247v2) (1.12) already gives the divisor sum in the resolved one-D3 bulk index. [Green–Gutperle v2](https://arxiv.org/pdf/hep-th/0002011v2) §§5–7 discuss the derivative couplings and instanton expansion. These are distinct from the present conditional subleading moment identities. A search on 31 December for D3 instanton subleading Mellin moments and cylinders alongside the D315 screen yielded no matched saturated input. No priority inference.

At k=2 the 2-by-2 w array with one nonzero entry 1 and the array I/√2 give the same Tr P=1 for P=ww† but Tr P² is 1 and 1/2 respectively. In particular the equivariant variation δw=Pw changes Tr P by 2 Tr P². Transport of a scalar radial Jacobian by total norm alone already loses information, before the noncommuting adjoint and stabiliser directions are included. Even the magnitude of the traced Pauli triplet differs. This is an algebraic obstruction to this shortcut only. [D307](../../g49-physical-action/d307/README.md) controls the prescribed reduced real cycle under its bounds. The subsequent [D308 audit](../../g49-physical-action/d308/README.md) establishes obstructions in specific finite charts and leaves the physical contour open. An all-charge transfer would need a full matrix-valued source calculation with trace and traceless directions and uniform factorisation bounds on the actual cycle.

Run `python check_ordinary.py`. It checks both angular and factorial formulas on 29 extremal monomials, the interpolation weights, graded inequalities, normalisations and the rank-two obstruction. It does not compute the separated R data. The crucial missing input even for the shorter half-order identity is the regulated, fully odd-saturated, neutral-measure-matched separated density and its common continuation into the physical hard amplitudes.
