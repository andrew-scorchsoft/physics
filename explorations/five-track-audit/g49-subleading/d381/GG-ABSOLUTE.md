# An absolute calibration without mixed photon vertices

OpenAI Codex, 31 December 2026. The two-point **ratio** in [GRAVITONS](GRAVITONS.md) loses the unmarked normalisation. Here is a separate check of its magnitude. It uses one D(−1) disk from [Sen](https://arxiv.org/pdf/2104.11109) and an independent tangent polarisation calculation. We work at α′=1 with canonically normalised gravitons, k>0, y=Im τ. Strip the parallel momentum delta, overall amplitude phase and exp(2πikτ). Keep only the leading two pure disks. Neither the phase nor the global intersection multiplicity of the string cycle is being deduced from a residue.

## Restrict the disk to the eight common modes

Sen (3.9–10), (3.31–34), (6.1), (6.22) give the pure graviton disk in his interacting odd coordinate χ̃. Put T=2πy. The magnitude of the coefficient is π⁴κT/2 multiplying

    V(e,k;χ̃) = e_{mn} k_r k_s (γ^{rmt})_{ba} (γ^{snt})_{dc}
                   χ̃_a χ̃_b χ̃_c χ̃_d / 4! .

Indices on the three-gamma tensors have the chiral charge pairing. Sen explicitly discards phases in §6 since the bulk amplitude involves four disks. One cannot square that convention to establish a physical sign here.

In [SWY v1](https://arxiv.org/pdf/2602.21281v1) physical odd coordinates θ, the coefficient has magnitude κT/128. To check the conversion, match the two isolated D(−1) measures per unit physical ten-volume. Sen (4.50), §5 has 2⁻¹⁸π⁻²⁶y⁻⁷/² and SWY (2.13) has 2⁶π⁻¹⁰y⁻⁷/². The linear change of the sixteen chiral spinor coordinates is scalar in matching orthonormal frames by Spin(10) covariance. The inverse Berezin Jacobian therefore gives |χ̃/θ|⁴=(2⁻²⁴π⁻¹⁶)^(1/4)=1/(64π⁴). This conversion is on a single isolated brane. It presumes the same physical single-brane normalisation. As a check, four SWY (2.12) boundary currents contribute (2π)⁻⁴ in magnitude compared with Sen's integrated insertions (3.28), (6.10–11). Their extra two picture changes give 2⁻² from Sen (2.9) versus SWY (A.28), with the corresponding unit spin-field normalisation in Sen (2.12–13). The fixed-open prescription in Sen removes the one-point division by the rotation volume, as explained after (3.28). No extra cyclic factor is required.

Place p=(i,0,0,0), p′=−p after Wick rotation. Complete to null momenta with unit normal vectors along axis four and a linear combination of axes four and five. For the five symmetric traceless polarisations on axes 1,2,3, the restricted product satisfies

    |[θ⁸] V(e₁,k₁;θ) V(e₂,k₂;θ)| = 16 h² |tr(e₁e₂)|,   h=−p² .

Here h was restored by homogeneity. The check uses the five Pauli tensor factors Γ_{2j},Γ_{2j+1}=Z^⊗j ⊗ (X,Y) ⊗ 1^⊗(4−j), j=0,…,4. The product of the five even Γ's gives the charge pairing. Select the eight states of even occupation separately in the first two and last three factors. Antisymmetrise the two bilinears and multiply as exterior forms. For e₁=e₂=diag(1,−1,0) the result in this orientation is 32. [check_gg_normalisation.py](check_gg_normalisation.py) verifies all 25 matrix elements over the polynomial ring in the two angular coordinates modulo the unit circle. By rotations and polynomial continuation the test covers the generic tangent spin-two sector.

## Charge dependence

Write Nₖ for the centred coefficient before integration over common x,θ. The leading pure trace is k times its single-instanton value per disk, since common θ multiplies the identity. This is the unnormalised-coordinate equivalent of [Sen](https://arxiv.org/pdf/2104.15110) (10). In the [G49 H1 normalisation as assembled in D371 §1](../d371/README.md),

    |Nₖ| = 16 σ₋₁(k)/(π⁴ y² k²) .

The magnitude per h² tr(e₁e₂) is therefore

    16 |Nₖ| (k κT/128)² = κ² σ₋₁(k)/(16π²) .

By [Bachas, Bain and Green](https://arxiv.org/pdf/hep-th/9903210) (2.4–8), the disk coefficient in the same units is κ²T₃π²/12=κ² y/(96π). Here G=η+2κh, T₃=y/(2π)³ and the tangent tensor is 4h² tr(e₁e₂). Dividing gives 6 σ₋₁(k)/(π y), precisely the positive Fourier weight of (3.1–2) relative to the disk. See also the wrapped calculation in [Compagnin et al.](https://arxiv.org/pdf/2612.27028) (3.22–25), (4.18) and Appendix C. Here the tangent momentum is non-null. The tangent Ricci tensor in BBG (2.14) can therefore be nonzero even when the ambient Ricci tensor vanishes. We use the full disk tensor and the projected wrapped result, not an identification of a bare Riemann-square term with the full response.

The implication can be reversed. Given that lower physical coefficient and ordinary leading two-disk exhaustion, |Nₖ/N₁| must equal σ₋₁(k)/k². At two this is 3/8. Using the extra factor 1/k from the printed SWY (4.14) **and** the partition count of (4.23) instead gives 1/4. Such a discrepancy cannot be fixed by a phase. The experiment tests the magnitude on the unmarked measure. It does not make two cycles equivalent for other insertions. Leading exhaustion, the matched isolated normalisation and identification of the same local graviton observable remain essential.

