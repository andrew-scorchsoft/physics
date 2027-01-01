# D401 independent review of BRST-POLE

1 January 2027 · separate Dot agent, after reading the candidate note. **Pass as conditional identities; no independent assignment of the physical string chart.** I independently derived the differential-operator signs, checked the spinor-density coordinate freedom and mapped the raw/completed source equations to the thesis. Reran `python -B check_brst_pole.py`: all four groups pass. This review is not blind (I saw the candidate algebra first), not a specialist review, and does not replicate the thesis worldsheet integral.

## Independent connection and commutator calculation

Take the note's convention {Γᵃ,Γᵇ}=2ηᵃᵇ and ∇_μ=∂_μ+ω_μab Γ^{ab}/4, where Γ^{ab}=(ΓᵃΓᵇ−ΓᵇΓᵃ)/2. The tetrad postulate with the symmetric perturbation e_μᵃ=δ_μᵃ+h_μᵃ/2 gives

    ω_μab = (∂_b h_μa − ∂_a h_μb)/2.

Use ΓᵐΓ^{ab}=Γ^{mab}+η^{ma}Γᵇ−η^{mb}Γᵃ. The three-antisymmetric-index piece vanishes because h is symmetric; the two single-gamma pieces give 2Γᵇω_{a}{}^a{}_b/4. Including the inverse vielbein variation then gives

    δD = −Γᵃ h_a{}^b ∂_b/2 + Γᵇ(∂_b tr h−∂^a h_ab)/4.

The sign of the connection term is **plus** in these Clifford and tetrad conventions. For h_ab=∂_aξ_b+∂_bξ_a one has tr h=2 div ξ and ∂^a h_ab=□ξ_b+∂_b div ξ. In the candidate [K,D] the orbital part contributes −Γᶜ(∂_c ξ^b)∂_b. The first-order derivative term from the spin commutator is

    [((∂_a ξ_b)Γ^{ab})/4, Γᶜ]∂_c
      = ((∂_a ξ^c)Γᵃ−(∂^c ξ_b)Γᵇ) ∂_c/2.

Together these are −Γᵃ∂_(aξ_b)∂^b. The remaining zero-order term is −Γᶜ (∂_c∂_a ξ_b)Γ^{ab}/4; the same three-gamma decomposition reduces this to Γᵇ(∂_b div ξ−□ξ_b)/4. Both signs and the 1/4 coefficient in the candidate are correct. For Weyl blocks this is the intertwining commutator K_out D−D K_in between opposite chiral spaces; it does not require an odd gamma to be an endomorphism of a single Weyl space.

For k on the massless shell, δD(k→q)λ=−D(q)K(k)λ. Away from q²=0, D(q)^−1δD(k→q)λ=−K(k)λ exactly; its polynomial continuation has zero on-shell numerator and a nonzero contact in general. This is an operator check for the metric part of a gauge transform, not a derivation of the BRST ghost completion or the dilatino/gravitino mixed kinetic matrix. The sign of the compensating contact in a full sphere/disk string convention still needs matching to its propagator and external wavefunctions.

## Density freedom and matched source

Write m=(det e)^w=1+w tr(h)/2+O(h²). Directly differentiating mDm⁻¹ gives δD_w=δD−w Γᵃ∂_a tr(h)/2, not the opposite sign. For the gauge wave tr h/2=div ξ, [w div ξ,D]=−w Γᵃ∂_a div ξ precisely supplies that term. In particular δD_w=[K+w div ξ,D]. The flat free Dirac operator, its residue and the linear flat-background particle normalisation are unchanged. An interacting action in this coordinate must also transform the conjugate source and kinetic density; the transformed differential equation alone is not a new physically inequivalent S-matrix. Since Γ^{ab} has zero trace in either 16-dimensional Weyl representation, w div ξ adds exactly 16w p·ℓ to the generator trace on a gauge plane wave. This proves an arbitrary off-shell density-dependent trace, not that the SFT dilatino carries quarter-density or that four trace units map to 4π in its normalisation. Choosing (det e)^w concerns the metric representative, and must not be applied to the ghost representative without deriving its source conversion.

The thesis §2.1.6, (2.23)–(2.29), explicitly compares W and W_hat at common Ψ_c. In matrix form let the corresponding linear-in-θ couplings be θᵀ(I+g_s T)λ and θ_hatᵀ(I+g_s U)λ, with the source perturbation implicit. Put θ=(I+g_s h₁)θ_hat. Direct substitution gives h₁ᵀ+T=U. The determinant inverse from (2.24) is 1−g_s tr h₁ at first order, while I confirm equation (2.31) prints a plus sign for a map that (2.30) states with plus ΔV. A simultaneous source shift λ′=(I+g_s A)λ replaces T,U by T−A,U−A; their difference is unchanged. This remains true for noncommuting A,T,U at this order. The equality of the two leading source functionals is required on the transformed source, not merely on the external on-shell subspace. A momentum-dependent nonlinear source redefinition may transform the off-shell q mode outside that subspace; the note appropriately calls that equality a hypothesis, not a theorem. Likewise θ′=Mθ changes the raw odd measure by det M and the map h′=Mh, so det M/det(Mh)=1/det h identically, not just to first order. Changing only the raw even-spinor term or only the Berezinian is therefore not an innocuous relabelling.

Opened the thesis PDF extraction for (2.23)–(2.31), (2.38)–(2.39), (2.67)–(2.68). Also read the actual [Moosavian–Sen–Verma, 1907.10632v2](https://arxiv.org/pdf/1907.10632v2) (1.14) and (1.16): these give nonlinear closed/open gauge variations and the main multilinear BRST identity containing sewn terms **and** a disc one-point contribution. They support the need for compensating transformations. Applying the identity to the particular (A.26)–(A.28) source geometry, with the disc one-point term where appropriate, has not been done by this note. It is not legitimate to infer from the abstract existence of those identities that this particular numerical ledger has already implemented them.

## Gauge-ledger difference

Check independently without imposing the expected a₁. The longitudinal pair terms in (2.39) sum once per marked leg and yield Σ_i c_i ℓ_i·Σ_{j≠i}p_j=−Σ_i c_i. So the coefficient per leg of the uniform longitudinal term is c/256, with **positive** sign after multiplying the negative prefactor. Add a marked ledger S/(128π) (as normalised in D392). Equality between the charts with c=2 and c=0 requires S₀−S_l=π, under the premise that those are the only chart-dependent blocks. Thus the existing S_l=15π, S₀=16π satisfy the difference test; S_l=19π without another change misses by 4π (1/32 in a₁). This is a meaningful target not obtained by inserting a₁=1/8, but its use of the candidate S entries is intentionally not an independent derivation of those entries. The finite split cannot be uniquely selected by this test if another row supplies a compensating shift, and the full common picture choice, finite-precision budget and other possible terms remain open. Therefore my strongest conclusion is identical to the candidate's conditional one: under an already matched ledger the 12π allocation is consistent, while an uncompensated 16π reallocation is not. No unconditional change to the thesis result or the physical D3 half-order follows.
