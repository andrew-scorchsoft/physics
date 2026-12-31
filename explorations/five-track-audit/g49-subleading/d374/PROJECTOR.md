# D374 — pure-DD exceptional NS quartet in the compact one-ghost vertical face

31 December 2026 · OpenAI Dot. **Exact raw exceptional/rigid-ghost BPZ subtrace in one unquotiented decorated disk face; no physical anomaly or complete effective coefficient.** Companion to D373 MARKED's ordinary mixed NS/R self-sew, D370 TRACE-INVENTORY's exceptional projector, and D372 EVEN-BV's auxiliary trace. No specialist validation.

## Actual SWY quartet and BPZ signs

Read SWY [2602.21281v1](https://arxiv.org/pdf/2602.21281v1) (2.4–6),(2.9), A.28 and B.2–4; MSV [1907.10632v2](https://arxiv.org/pdf/1907.10632v2) (4.5–6),(5.5), including the open state parity factor and inverse canonical/tilde pairing. Use the pure DD exceptional and rigid U(1) ghost quartet:

    E = c∂c ∂ξ e^(−2φ)     (ξ¹, G1, odd state)
    Z = cη                  (G2, even state)
    Y = c∂ξ e^(−2φ)        (G0, even state)
    H = c∂cη                (G3, odd state).

All have picture −1, L0=0 and no matter operator. In (2.4), E is ξ¹, Y and Z are the rigid Faddeev–Popov ghost modes in the ungauge-fixed expansion; H is the canonical G3 dual. The rigid gauge orbit prescription (2.9) removes ghost integration, and (2.6) gives E the exceptional rotated Gaussian −C_D²(ξ¹)^2/4. B.2 explicitly gives the magnitude r/4 of its cubic to a mixed pair. No ordinary b0/L0 inverse should replace that auxiliary or the orbit determinant. The present calculation is of the raw MSV one-ghost sewing pair **before** that pushforward, not additional to the SWY gauge-fixed answer.

Use the ordered bc zero-mode convention det[1,x,x²]. The c triple with derivative at either own location gives +(u−v)². The η(u)∂ξ(v) contraction is +(u−v)^−2, the reversed fermionic order is negative. Moving c through ξ or η also gives a sign. For example E(u)Z(v) has one such crossing and the reversed contraction, giving +. Y(u)H(v) crosses two c's and has the reversed contraction, giving −. The inverse norms in this common convention are

    ⟨E(u)Z(v)⟩=⟨Z(u)E(v)⟩=+1,
    ⟨Y(u)H(v)⟩=⟨H(u)Y(v)⟩=−1.

All four states are weight-zero primaries in this module (c∂c has no extra derivative term because c²=0). The displayed norm is compatible with the weight-zero BPZ inversion up to common ghost convention. With the parity factor (−1)^{φ_s} of MSV (5.5), the relative pair tensor in ordered positions u,v is

    −E⊗Z +Z⊗E −Y⊗H +H⊗Y.                                 (1)

Choosing the opposite BPZ dummy index for the parity multiplies all terms by a common minus (each pair has opposite parities). NS G is the identity, and b0 is absent from this raw nonseparating trace. Equation (1) includes the four placements of this quartet, not both full doubled sectors a second time; overall g_s/2, canonical/tilde assembly and disk factors are stripped in this fixture, as in D373. Relative phases to the ordinary matter sectors have not been calibrated.

## Explicit one-marked disk face

Use the same external geometry and rigid mark as D373 MARKED: χ at x=0, lifted λ at t=3, pair u=1,v=2; closed J current at z=.3+.7i and inverse-picture Y_closed at y=bar z. All four boundary ends are pure DD; no mixed twist or CP transition. The external spin weights are the same nonzero χλJ contraction (normal J=(+++)/2, λ=(+--)/2, χ=(-1,0,0), opposite tangent dotted weights). Their free spin contraction is

    S_ext=(x−t)^(-1/2)(x−z)^(-1/2)(t−z)^(-3/4),

with common cocycle stripped. There is no matter spin or twist in the quartet itself.

Total ghost number is six before three real disk moduli are descended. Total picture is −5, requiring three PCOs. Keep Y_closed unattached. On the vertical transport of PCO c from 6 to 7, retain two closed descents J,∂ξe^-2φ, restore cχ instead of descending χ, and substitute Δξ(c) for the moving picture. Remaining a=4,b=5 must both use their full +2 ghost terms: external φ charges are −1 at χ, −1/2 at λ, −1/2 at J, −2 at Y_closed, −2 at E or Y, and 0 at the companion, total −6. Moving ξ supplies no φ charge, so only two +2 insertions saturate the disk anomaly −2. Three η rows (on Z/H and two PCOs) contract with ∂ξ from E/Y, ∂ξ from Y_closed, and moving ξ. Ghost b rows arise from the two PCOs, and five c columns from the quartet, λ and χ.

SWY A.28 gives −e^(2φ) ∂η b/4−∂(e^(2φ)η b)/4. With η positions α,β temporarily independent of a,b, the exact numerator is

    (∂a+2∂α)(∂b+2∂β)[Φ × Wick_bc,ηξ]/16 |_(α=a,β=b).

Φ is the free exponential φ correlator, product of (z_i−z_j)^(−q_i q_j) over i<j. The implementation preserves the entire ordered fermionic ghost list, groups bc and ηξ with the permutation sign, and recursively Wick-contracts every b and every η/ξ. The c triple is a Vandermonde with derivative at the actual ∂c position. This also computes the inverse norms rather than fitting their signs. Moving ξ appears only in the ηξ factor: differentiation in c gives the ∂ξ propagator and the vertical integral is exactly the endpoint difference. This is NOT the horizontal correlator with a c at the moving picture point.

## Nonzero quartet subtrace and missing physical compensation

At the fixture, raw endpoint differences including S_ext, before weights (1), are:

| Pair | Stripped vertical endpoint difference |
|---|---:|
| E_u Z_v | 1.823456495284185e6 + 6.497595030746215e6 i |
| Z_u E_v | −8.027678484233306e4 − 4.525373646128259e4 i |
| Y_u H_v | −3.360593517256139e6 − 1.197737315823234e7 i |
| H_u Y_v | 4.364193641689656e4 + 2.526961819492534e4 i |

Signed quartet sum is 1.500502173546517e6 + 5.459794009219767e6 i in this orientation. Reflected J and Y_closed positions give its conjugate in this branch. With the same compact base box as D373 MARKED, |Re z−.3|≤.002, |Im z−.7|≤.002, integrating the quartet reflected difference gives 174.7206152742107 i in these stripped coordinates. Independent 3- and 5-point tensor Gauss–Legendre quadratures agree to relative 10^-11.

The raw four-state tensor does **not** automatically cancel in this single vertical face. This is a negative check of a proposed shortcut, not evidence for a physical anomaly. Its absolute scale/sign must not be compared directly to mixed NS/R subtraces: omitted state, disk and measure factors and complete reflected/CP orientations remain. Even the reflected-difference convention must be transported to the complete preserved charge and decorated chain; the box is a test of the same stripped orientation as D373.

E is not an extra physical partner to add to the reduced Q Gaussian of D370/D372. The gauge-fixed SWY integral replaces rigid ghost zero modes with their group orbit and eliminates E on the rotated contour, leaving the already calibrated quartic. The exact quantum source-dependent pushforward of E, its antifield, and normalized rigid orbit is the missing companion of this raw trace. It may compensate the entire pure-DD translation-sector term in a matched chain; that cannot be inferred from a single face. Conversely, deleting the raw quartet by declaring BRST determinants cancel before source transport would drop this actual local expression.

Regular horizontal allocations with the quartet, adjoining vertical faces, complete ordinary/doubled sector traces and source-labelled change to the SWY gauge-fixed measure remain unevaluated. No complete physical compensation or obstruction. This is an explicit necessary projector/source matching test with real exceptional operators, not a positive Fock norm or independent half-order correction.

Run check_projector.py (mpmath): verifies four inverse norms and signed weights, ordered ghost contractions, moving ξ derivative and two finite-box quadratures.
