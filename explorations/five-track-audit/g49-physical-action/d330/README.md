# D330 — Exact defect-core transfer in the finite one-D3 tachyon representative

31 December 2026. After Andrew merged [D308](../d308/README.md), he asked for another native parallel contribution while Pro D315 pursued the separate charge-one subleading problem. Six complementary OpenAI Dot assignments and independent hostile checks, including a further referee of the core estimates. This concerns the **leading finite tachyon defect chart**, not D315’s full quantum source matching. No human specialist review.

## Decision

**Partial: the global physical integration class and NS/BV measure are still open.** Unlike D308's generic countermodels, several new calculations use explicit finite profiles from the AMO brane-antibrane tachyon construction. They expose precise local weight transfers that an actual string-field continuation must reproduce. They are not a new physical instanton spectrum or a proof of the scattering coefficient.

### 1. The signed topological contribution splits between core and surrounding field

For the finite rectangular one-D3 AMO representative with trivial input connections, use the graded superconnection Chern character for the constant RR charge. An isolated, simple rank-defect local linear block z:R⁴→C² has oriented degree d=±1. In orientation (Re z1, Im z1, Re z2, Im z2), the exact degree-four density of T=u z is

    ch₂ = −u⁴/(2π²) ∫₀¹ t² exp(−u²t|z|²) dt d⁴z.

The integral is −1/2 (orientation reversal changes sign). The completing line frame has Chern–Simons flux +d/2 at the inner sphere. With the AMO exterior asymptotic and sum of local degrees −k, the full superconnection representative has integrated charge k, of which k/2 is in the signed defect cores and k/2 in the smooth line curvature. The split is a local geometric decomposition in a chosen off-shell representative, not standalone half-charged physical instantons.

For k coincident centers and nonzero H, the retained low block is exactly homogeneous after a smooth heavy-column rotation. Write w=H†/||H|| and let p be the Bloch vector of its reduced spin state. We obtain

    core charge = k − |p|²/2,
    exterior rank-one line charge = |p|²/2.

For k=2 with product spin, the split is 3/2 and 1/2; with maximally entangled spin it is 2 and 0. The total always stays k. The explicit homogeneous radial density is

    (u⁴/π²)[ (k−3/2+|p|²/2)exp(−τ)
                +(3/2−|p|²)∫₀¹ t² exp(−τt)dt ], τ=u²r².

This follows independently from transgression, direct graded exterior-algebra computation and exact symbolic/polynomial coefficient checks. The coalescence result is charge redistribution, **not** a determination of the NS action, physical collective measure, or G49 3/2 amplitude.

- [RR charge review](RR-TRANSFER.md)
- [Blind superconnection computation](BLIND-RR.md)
- [Independent exact coalesced radial calculation](COALESCED-RADIAL.md)

### 2. Positive heat weights and collision limits are not topological

- [Heat defect](HEAT-DEFECT.md): for each simple rank failure with real normal derivative A_j from the kernel into the two-complex-dimensional cokernel, u⁴ tr exp(−a u² Δ†Δ) has weak weight π²/(a²|det_R A_j|). Right heat matrices localise onto the kernel; left heat matrices with the permanent zero projector subtracted localise onto half the cokernel projector at the same scalar weight. Uniform within compact regular profiles, not across degeneracies.
- Exact noncommuting charge-two Hermitian profile with two simple defects has total normalised heat weight 4+2/|t|², varying and unbounded at fixed charge. [Coefficient-slice check](HEAT-SLICE.md): on its restricted complex coefficient disk with flat positive measure, the scaled integral has a logarithmic lower bound in u. This is **not** a divergence in the full physical BV measure.
- [Patch](PATCH.md): exact smooth spectral decomposition in a gap neighbourhood, retaining an (r+1)×r low block when nullity is r. At m coincident centers with nonzero H the light column count is 2m−1 rather than m. The explicit two-center collision, even with trivial coefficient-gauge stabilizer, gives normalised bare heat mass 2+exp(−a c²/4) at ud→c. This is a real finite-profile nonuniformity.

### 3. What obstructs transfer of this charge calculation to the actual string amplitude?

[Physical disk comparison](STRING-DISK.md) reconstructs the square Clifford finite-slope BSFT Gamma ratio and its rigorous small/large slope bounds, but the local rectangular three-dimensional Chan–Paton boundary evolution is not a product of scalar channels. Jones–Leblond–Tye hep-th/0307086v2 §3.2 and §5 already identify an incorrect half-tension when matrix mixing is omitted. That known approximation artifact is distinct from the exact signed half-core Chern character. Rotation to a scalar tachyon produces an off-diagonal connection of order one on the scaled core. An explicit stable homotopy adding one trivial pair connects the rectangular local block to the square block, but a second eigenvalue then becomes light at the endpoint, with a controlled heat layer depending on the joint limit. This is a candidate route to a controlled finite-profile calculation only if the extra light channel is kept.

[BV determinant](BV-DETERMINANT.md) derives a conditional trace-norm bound for normalised paired Gaussian blocks using fixed stubs and a sharp oscillator growth estimate. A shrinking-stub countermodel leaves a finite determinant ratio exp(1/√2) despite uniform gap and operator-small perturbation. An exact signed Q-exact Gaussian quartet shows why the phase/orientation cannot be recovered from positive spectra through rank failure. Neither demonstrates a physical failure of supersymmetry or the real-cycle integral.

## Significance and limits

These finite-profile results make a precise distinction between a conserved signed topological source and unprotected positive weights in a singular scaling limit. The strongest specialist-facing result is the explicit charge split and radial formula on the specified finite Chern-character representative; the broader superconnection, transgression and BSFT structures are established mathematics/physics and we do not assert priority. The actual constant RR topological coupling is not enough to specify the NS tension or quantum measure. Resolving the leading global cycle still requires a physical regulated string-field integration prescription, a defect-retaining chart with heavy/odd complementary determinants and phase, and uniform control across coalescence, field-level and contour removal. This is useful to challenge a proposed solution, not evidence that another physical thimble contributes. No release, outreach or merge.

## Reproduction

Seven companion scripts: check_d330_heat.py, check_d330_patch.py, check_d330_rr.py, check_d330_blind.py, check_coalesced_rr.py, check_d330_string.py and check_d330_bv.py. They check independent projectors and exact determinant weights, collision limits, spectral estimates, graded form traces and symbolic coalesced identities, matrix path mixing, and regulator/level bounds. Cross-review found agreement on the scalar and operator core measures, coefficient-slice lower bound, collision formulas and exact radial RR density. No human specialist review. All finite-model predictions are explicitly mathematical; no measured real-world effect is asserted.
