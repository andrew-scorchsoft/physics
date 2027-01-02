# Massive mixed winding and local source limits

D443. **Exact Gaussian and local BCFT diagnostics, not a transported full marked string amplitude.**

## 1. Vacuum cancellation is not marked cancellation

In SWY [2602.21281v1](https://arxiv.org/html/2602.21281v1), (2.16–2.18), a separated mixed D(-1)/D3 ground pair has a normalized vacuum Gaussian contribution one. Apply the precise bosonic Fourier mark in (4.18), exp(−i J_F·wbar τ w/√2), to a massive such pair with h>0, leaving the fermionic Gaussian unchanged. Its normalized marked ratio is exactly

    det(h I₂)/det(h I₂+iJ_F·τ/√2)
      = h²/(h²+J_F²/2).

This uses the Pauli eigenvalues ±√(J_F²), and is independent of the normalization of the common vacuum Gaussian. At a real constant bosonic source, the physical mixed ND ground-state mass splitting is supported by [David, hep-th/0007235](https://arxiv.org/pdf/hep-th/0007235), §2 (2.5), (2.8), (2.13): the exact angles are ν=1/2+arctan b/π and ν' likewise, and the two relevant GSO ground-state energies are ±(ν+ν'−1)/2. The spectator compact coordinate contributes a separate KK/winding mass term. This supports the linear splitting in a constant tangent abelian field after the continuation to the Fourier source. We do not claim an absolute conversion of the BCFT flux normalization, orientation (selfdual versus anti-selfdual), arbitrary on-shell photon descendants, or an oscillator loop calculation.

In string-frame compactification r=R/sqrt(α'), the mixed DD winding n at coincident lifted transverse position has h_n=n²r². The exact direct Gaussian product for the nonzero positive and negative winding integers of one color is

    P(u) = ∏_(n≥1)(1+u/n⁴)^(-2),  u=J_F²/(2r⁴),
    log P = −2 ζ(4)u + ζ(8)u² + O(u³).

On a compact lifted position interval |x|≤κ R with κ<1 (after the appropriate 2π conversion of position to angular winding), h_n≥r²(|n|−κ)². The sum of h_n^-2 is O(r^-4) and the sum of h_n^-4 is O(r^-8), locally uniformly. The formula includes every massive winding Gaussian with this direct mark, not just the first.

For a central unmarked reduced source with characteristic function exp(−aJ_F²), a=2k C in the D308/D435 Fourier convention, the product mark contributes

    b=½∑ h_n^-2, d=⅛∑ h_n^-4,
    log P = −b J_F² + d (J_F²)² + O(J_F⁶).

Its fourth Taylor coefficient relative to the original Gaussian is

    [(a+b)²+2d]/a².

It is not one at fixed radius. For compact scaled J_F=O(sqrt(g_B)), C=π³/g_B, the compact-core direct Gaussian correction is O(1/(C r⁴))=O(g_B/r⁴) in the D442 window r=g_B^p, 0<p<1/4. This vanishes on that particular path; it does not vanish uniformly as r approaches the critical light-field scale g_B^(1/4). It establishes neither the sign nor the size of the complete string correction, as interacting contributions and the actual marked oscillator sector are missing.

This is an explicit counter-test to using vacuum Bose–Fermi determinant cancellation alone as a proof of marked cancellation.

## 2. What local T-duality supplies, and what is missing

Dorey–Hollowood–Khoze [hep-th/0105090](https://arxiv.org/pdf/hep-th/0105090), Appendix A (A.12–20), shifts χ, λ and D by D3 superfield values evaluated at the common center coordinates. For one D3 these are central; χ and λ in the gauge action enter commutators, so the central shifts can be removed from those commutators, while the D shift leaves a FI term and universal source Gaussian. Their construction is a zero-dimensional reduced source algebra. If a finite-worldline source were exactly the same time-independent central substitution (zero KK photons, common center fixed), the derivative of the constant identity vanishes, periodicity is preserved and the D shift would involve only its zero mode. This would give a local mechanism for transporting the source algebra. A shift of the central compact holonomy still requires a contour argument; more importantly, the actual complete marked string coupling has not been shown to be this substitution for every nonzero mode. Relative/worldline-dependent fields are not replaced by a common center without a uniform estimate.

Zero external winding tree disks in the transverse DD coordinate lift to the covering line; winding is conserved on tree factorizations with these external labels. This fixes the local leading tree ancestry used by the stipulated model, not the annulus and interacting string-mode contributions. The Gaussian example above quantifies the missing distinction even before those interactions.

No inference to the physical four-photon half-order, complete instanton integration class, or bound-state index follows. The checks reproduce the exact Pauli determinant, product expansion and fourth moment algebra. The formulas were independently derived and read by AI. No specialist review.
