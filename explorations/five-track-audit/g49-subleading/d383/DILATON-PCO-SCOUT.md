# D383 — local ghost-dilaton / PCO contact scout

**Exact local chiral ghost OPE and an actual mixed-disk component.** This is not a calculation of the full vertical chain or of the physical half-order.

## 1. Readback of the new result

[Mamade, arXiv:2612.39804v1](https://arxiv.org/pdf/2612.39804v1), §4 (4.2–5), gives the picture-(−1,−1) BRST primitive for the closed superghost dilaton. Its picture-raised representative has primitive

    χ_(0,0) = −(∂c−bar∂cbar)/2 + (c∂φ−cbar bar∂φbar).

The second parenthesis is a **restricted** small-Hilbert-space state. Removing its BRST derivative corrects the apparent sign of the bosonic part of D_(0,0). This solves the local representative issue, not the general superstring dilaton theorem. The final paragraph explicitly leaves collisions of ∂φ with PCOs, vertical integration and superghost zero modes. [Fırat, arXiv:2612.39791v1](https://arxiv.org/abs/2612.39791v1) provides the new bosonic open-closed Euler theorem; see the complementary D383 BV-DILATON-SEWING note. Neither source computes a mixed D(−1)/D3 superghost contact.

## 2. Explicit collision in the reduced primitive

Use the actual PCO conventions of [Mamade–Zwiebach, arXiv:2506.00120](https://arxiv.org/pdf/2506.00120), eq.(2.38). Write E=exp(2φ), Y=η E b, and separate the PCO by φ exponent:

    X = X₀ + X₁ + X₂,
    X₀=c∂ξ,  X₁=exp(φ) T_F,
    X₂=−∂η E b−∂Y.

With φ(z)φ(w)~−log(z−w), the ordinary OPE gives

    ∂φ(z) X(w)
      ~ −[X₁(w)+2X₂(w)]/(z−w) + 2Y(w)/(z−w)².             (1)

Indeed ∂φ(z)exp(qφ(w))~−q exp(qφ(w))/(z−w); differentiating the latter for ∂Y produces the additional double-pole term. The X₀ OPE is regular. Equation (1) is for **the antighost-contracted reduced primitive** ∂φ, not the uncontracted c∂φ, which also has b-c contractions. The antiholomorphic part follows with its corresponding sign in χ. On the doubled disk, the image insertion must also be included.

Hence removing this extra primitive and supposing its contraction with PCOs is identically zero simply because it contains no c is wrong. In particular the single pole at a matter PCO need not vanish, even on a hard amplitude independent of PCO position.

## 3. Concrete actual mixed disk: two BCC plus neutral transverse scalar

Take a stable three-open mixed disk, with SWY w and wbar (two conjugate ND4 twist-spin matter operators), and a neutral common-DD displacement scalar ψ^a. Use the T-dual free-DD matter notation for the stretched pair, with opposite momentum vectors ℓ and −ℓ coding the separation. These are the stretched mass shifts of SWY (2.14–16); at positive separation the w states are off shell in the zero-energy SFT chart. We use one fixed local-coordinate chart and do not infer on-shell amplitude invariance from this test. The ND two-point twist-spin correlator is nonzero for the conjugate labels. The following DD component is a free-field calculation independent of the ND spin chirality.

Choose three distinct boundary points x₁,x₂,x₃, use all three open vertices in picture −1, and one additional PCO X at w on the doubled disk away from them. In the hard disk the φ-charge anomaly is −2. Only X₁ supplies the needed +1 φ charge: X₀ and X₂ are excluded in this specific simple component. The product of the three c's and four bosonized superghost factors is, up to a common orientation,

    ⟨c(x₁)c(x₂)c(x₃)⟩
    ⟨exp(−φ(x₁))exp(−φ(x₂))exp(−φ(x₃))exp(φ(w))⟩
      = const × Π_i(w−x_i).

The DD part of the matter supercurrent T_F(w) is ψ^b∂X_b. Its contractions with the two opposite stretched exponentials and ψ^a(x₃) give a nonzero constant times

    ℓ^a [(w−x₁)⁻¹−(w−x₂)⁻¹]/(w−x₃) × F_h(x₁,x₂),

where F_h includes the BCC pair and stretched-exponential two-point functions independent of w. Multiplying the ghost result gives ℓ^a(x₁−x₂)F_h times a constant, independent of w. The term is nonzero when ℓ^a≠0 and the DD scalar is on the appropriate boundary orientation. At coincidence ℓ=0 this cubic component vanishes; no claim of a forbidden coincidence mass is made.

Now insert the antighost-contracted holomorphic primitive ∂φ(z) into this component after the dilaton's position antighost has contracted its c-ghost structure. Write the nonzero component above as A₀. The free bosonized-ghost calculation gives exactly

    G(z;w) = A₀ {Σ_i 1/(z−x_i) − 1/(z−w)}.                (2)

Thus the PCO pole is −A₀. It persists even though the underlying hard component A₀ does not depend on w. Moving w to w′ changes (2) by

    G(z;w′)−G(z;w)=A₀ [(z−w)⁻¹−(z−w′)⁻¹].

Integrating around a positively oriented small contour in the **doubled chiral surface** enclosing w and not w′ gives A₀, with the contour measure dz/(2πi). This is a concrete nonzero collision/PCO-position transgression. No full disk contour sign or total amplitude is inferred: image, other derivative structures, section variations and vertical faces must be assembled. In particular the vertical operator is ξ(w′)−ξ(w) and obeys Q(ξ(w′)−ξ(w))=X(w′)−X(w). If one retains only ∂φ(z) times this vertical operator in the simple ghost component above, the φ charge is −3, hence the correlator vanishes. That is another illustration of why the BRST-descended terms and the full vertical insertion, not just a primitive times ξ replacement, must be transported. This does not prove the actual vertical compensation vanishes.

This stable mixed disk has two independent dilaton-position moduli and one remaining PCO after raising the dilaton to (0,0). The superficially simpler disk with two hard open vertices has an unstable base two-point surface; after the extra closed scalar insertion it has only one real modulus. One cannot import Mamade's two-position-antighost annihilation argument unchanged into that cell. These are useful minimal tests for a proposed local-coordinate prescription.

## 4. Smallest contact directly at relative half order

The next actual target is the compact **annulus with two BCC punctures, one marked closed ghost dilaton and its vertical/retained exceptional companions**, not a general theorem for every super Riemann surface. The unmarked annulus has χ=0 and two canonical open end factors, hence g_B R with R=w†w, which scales as √g_B under the SWY measure. At picture-(0,0) for the dilaton the two BCC vertices still carry total picture −2 on an annulus whose anomaly is zero: two remaining PCOs have to move over the actual annulus moduli and BCC positions. Their contacts of form (1) are allowed. In the simple φ-charge component with both matter PCO terms the analogue of (2) has + poles at the two BCC insertions and − poles at both PCOs; on an annulus the kernels and superghost zero-mode contribution are no longer the planar rational functions. They must be computed, not postulated.

A practical finite test is:

1. In one fixed string-field local coordinate and collar prescription, calculate the **difference** of the marked annulus using Mamade's two representatives (differing by Q(c∂φ−cbar bar∂φbar)). Do so first at h>0 in the actual BCC matter correlator, then project and take coincidence with the marked retained NS/R and ghost components included. The new closed ghost dilaton can be regarded as the coupling-change part, with the fixed-M trace-metric part varied separately.
2. Include the PCO collision residues, vertical transitions and the boundary of the **same** hard cell; use full ghost-picture anomaly and zero-mode prescription in every term. Test (2) first on its stable mixed-disk seam. The full difference must equal the known BV/source transport, not the bare residue from (1).
3. Extract the coefficient multiplying g_B R in the regular density, with the same four-photon source labels or carry the transported density through the established saturated spectator rows. Compare to the constant-background mark equations of DILATON-BACKGROUND Appendix C. An uncanceled regular residue at this grade changes the half-order source; an exact cancellation excludes that particular source mechanism.
4. The remaining actual source obligations include fixed-M metric variation, external-state conversion, the connected two-scalar contact, and control of exceptional states on all other cells. An annulus subcheck is not in itself a complete E determination.

The present local negative result is precise: the reduced primitive's PCO collision is not zero. The physical vertical-completed contact remains uncomputed and may cancel it. No physical nonzero half-order correction has been found.

The algebra in (1) is direct operator OPE; [check_dilaton_pco_scout.py](check_dilaton_pco_scout.py) reproduces the chiral hard disk cancellation and the local rational residue test.
