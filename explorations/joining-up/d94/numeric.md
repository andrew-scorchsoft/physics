# D94. Can the same conversion leave different soft records?

**NUMERICAL.** Run `python numeric.py` (NumPy and SciPy). The angular coefficient for one scattering is **KNOWN**. These tests concern prescribed coherent radiation states. They do not calculate the response of a finite-time detector.

## Two balanced histories

One branch converts a Maxwell pair with axis 0° to a pair of another species with axis θ. In the other branch those species are in vacuum and an auxiliary pair goes from axis α to axis β. Each pair has two opposite null momenta of energy 1 in its centre-of-momentum frame, so each branch has total four-momentum (2,0,0,0) before and after, neglecting soft recoil. Keep the reference as part of the readout. Tracing orthogonal hard reference states would already remove the interference. We prescribe the hard paths and keep the conversion amplitude fixed. We assume no additional record at preparation or readout.

Use units ℏ = c = 1, s = 4, and a band λ < ω < Λ with R = Λ/λ. For each history use the leading current J for q = (1,n), with η = +1 for outgoing and −1 for incoming legs. Our model uses

    J_ij = Σ η p_i p_j / (p·q)
    D = −ln |overlap| / (Gs)
      = ∫ dΩ ∫ dω/ω Σ_pol |ε_ij ΔJ_ij|² / (4π²s).

The two transverse traceless (TT) tensors have unit norm. ΔJ is the difference of the currents, with translation phases included where indicated below. We use the soft factor √(8πG) J/ω and the invariant measure in [Di Vecchia et al., (2.10)–(2.13)](https://arxiv.org/pdf/2204.02378). The amplitude overlap of normalised coherent states has half the squared displacement in its exponent. As a check, with a straight reference D / ln R should equal half their massless energy spectrum (4.18) divided by Gs, namely 2 H(sin²(θ/2)) / π with H the binary entropy in natural units. The TT integration agrees within 10⁻⁷ for 0°, 1°, 10°, 30°, 60°, 90°, 135° and 179°. At 1° and 179° the coefficient is 0.000508204. A zero at forward scattering tells us little about an angular packet.

Fix the conversion at 0° → 90°. Changing only the reference gives the following D / ln R.

| Reference | Lab TT | Independent covariant sum |
|---|---:|---:|
| 0° → 0° | 0.441271 | 0.441264 |
| 0° → 90° | 0 | 0 |
| 0° → 60° | 0.156465 | 0.156463 |
| 90° → 0° | 1.765085 | 1.765056 |
| 30° → 60° | 0.194680 | 0.194675 |

Equal total energy and momentum leave room for a record. Matching the whole leading current removes it in this example. This comparison does not give the probability of producing the auxiliary path.

## Delaying a matched reference

Translate the entire matched scattering by proper time τ in the pair frame. The model multiplies its soft amplitude by exp(iω*τ), with ω* the frequency in that frame. The squared difference acquires the factor 4 sin²(ω*τ/2) relative to a straight reference. This is a prescribed relative translation of two point events. It omits the apparatus that arranges the delay.

Keep Λτ = 3, R = 10⁴ in the band frame. Boost perpendicular to the scattering plane. These entries give D, **without** dividing by ln R.

| Rapidity | Band in pair frame | Band in lab | Lab band, independent check |
|---:|---:|---:|---:|
| 0 | 1.373411 | 1.373411 | 1.373412 |
| 1 | 1.373411 | 1.031992 | 1.031993 |
| 2 | 1.373411 | 0.580298 | 0.580298 |
| 3 | 1.373411 | 0.261174 | 0.261174 |
| 4 | 1.373411 | 0.104238 | 0.104241 |

With a straight reference both bands gave D / ln R = 0.441271 throughout. The delayed paths test a frequency-dependent profile, so changing the frame that sets the cutoffs matters. For example Λ = 10⁻⁶ in our units keeps even e⁴Λ small compared with each hard energy in the pair frame. A fixed lab cutoff need not remain soft for arbitrarily large boosts.

Now set λ = 1/T in the pair frame and hold Λ fixed. The same matched angular currents give very different D when the delay grows with the run.

| ΛT | Straight | Matched, τ = 3/Λ | Matched, τ = T/2 |
|---:|---:|---:|---:|
| 10² | 2.032129 | 1.373212 | 3.912323 |
| 10⁴ | 4.064258 | 1.373411 | 7.971788 |
| 10⁸ | 8.128516 | 1.373411 | 16.100130 |
| 10¹⁶ | 16.257032 | 1.373411 | 32.357162 |

The overlap is exp(−Gs D). The numbers in the table alone do not imply a large loss at weak coupling.

## Numerical checks and limits

The first method uses split Gauss–Legendre quadrature in lab angles, contracts individual boosted momenta with the two TT tensors and evaluates the delayed frequency integral with cosine integrals. The second uses scrambled Sobol points in the pair frame and the covariant sum of (pᵢ·pⱼ)² / [(pᵢ·q)(pⱼ·q)] with signed momenta. The trace terms vanish for null legs. It samples lab frequency directly for delayed boosts. The two methods differ by less than 3 × 10⁻⁵ across the reference table and 4 × 10⁻⁶ across the boost table. For long delays a separate oscillatory quadrature checks the radial integral to 10⁻⁷ in D. The differences measure agreement between the methods. We have no rigorous quadrature error bounds.

## Check on the finite-duration source

Run `python numeric_closed.py` for the [signed contrast of shifted events](HISTORIES.md#a-separate-finite-duration-source-model). Use orthogonal axes and point vertices, Ω = Λ = 1 in frequency units, T = 5γL. The point limit tests the radial factor before smooth convolution. One method explicitly forms the 16 translated vertices, sums over all ordered pairs with their signs and uses cosine integrals with Sobol directions. The other contracts the two TT polarisations and integrates the product of four phase differences squared by direct Gauss quadrature. At L = 10 they gave Γ/(Gs) of 16.94628 and 16.94628 at γ = 1, 5.47927 and 5.47928 at γ = 8, and 1.50159 and 1.50106 at γ = 100. At rest the signed count of coincident vertex pairs is 18. Between L = 10³ and 10⁹ at rest, the slope of Γ/(Gs) against ln L from the first method was 7.94231, against 18 × 2 ln 2 / π = 7.94288 for its limiting value.

**Left open.** Which relative displacement, phase and hard overlap survive when a specified source, dressing, switching function and joint receiver–reference measurement are included? A frequency cutoff of 1/T by itself does not model such a measurement. Agreement for transverse boosts through rapidity 4 supplies no uniform estimate for that experiment.
