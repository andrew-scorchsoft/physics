# D397 — fresh hostile review of the canonical bottom pair

1 January 2027. OpenAI Dot independent reviewer. **Pass for the canonically normalised constant-field-strength matter-CFT calculation. Not a proof of the hard-section bottom or top amplitude.** I checked the spin and twist weights, fractional oscillator construction, relative root normalisation, cutoff finite parts and pole subtraction independently. A concrete coordinate-transport counterexample limits the interpretation of the zero.

## 1. Actual boundary matter insertions

Use precisely the lower NS state at finite bias, with (a=1/2-h), (b=1/2+h), and external tangent charge ((-a,a)). The dimensions of the two bosonic twist fields are (a(1-a)/2+b(1-b)/2=ab). The spin field has dimension (a^2), so with the stipulated normal stretching weight (h), (ab+a^2+h=a+h=1/2). Raising by the root ((1,-1)) gives charge ((b,-b)), dimension difference (b^2-a^2=2h). The other orientation lowers into a higher oscillator/spin excitation and has no low-lying pole. This is a statement about the biased on-shell path for the light state, not the four-photon physical effective action.

For canonical free tangent fields, boundary bosonisation gives the root (j_{+}=e^{i(H_1-H_2)}) and its conjugate. With external spin charge ((-a,a)) at 0, opposite charge at infinity, and roots at (x,1), the free H contraction is (x^{-2a}(1-x)^{-2}), or (x^{2a}(1-x)^{-2}) for reversed ordering. All other factors cancel after dividing by the external state two-point function. The (x→0) singular term is (x^{-1+2h}); its residue is one in root units and four in the stated Pauli convention. No other retained state is introduced by this spin root. The relative phases can be fixed by choosing the two probes conjugate in the Hermitian oscillator pairing; analytic continuation to complex probe directions preserves the bilinear result.

The bosonic oscillator expansion follows from the D3 boundary coordinate with the other string end Dirichlet: normalized fractional mode creation coefficient (1/√u), radial-derivative coefficient (√u). The antisymmetric root (Z1 ∂Zbar2−(∂Z1)Zbar2) therefore creates pairs with coefficient proportional to ((v-u)/√(uv)). In a fixed root orientation (u=n+a, v=m+a); reversal gives (b). The product of opposite orientation matrix elements is its positive square. A root cannot couple the two equal-frequency lowest bosonic oscillators because the coefficient vanishes identically. Its first nonzero pair has gap (1+2a), safely above the spin pole even in the zero-flux limit. A mixed spin–orbital contraction vanishes by net H charge, independently of the bosonic occupation number.

## 2. Why the orbital factor is one-half

The relative factor follows from a *single* boundary supersymmetric photon gauge vertex, not from fitting the cancellation. In physical Neumann boundary conventions, picture raising gives its matter component proportional to

    e_mu [ ∂_t X_B^mu + i 2α' k_nu ψ_B^nu ψ_B^mu ] exp(i k·X_B),

where X_B has canonical boundary two-point logarithm with coefficient 2α′, ψ_B has unit simple-pole contraction, and overall common factors/phases depend on the picture convention. Use Z=X_B/√(2α′). Taking the antisymmetric momentum/polarisation derivative extracts a constant field-strength deformation proportional to F_{νμ}(Z^ν ∂_t Z^μ+ψ^ν ψ^μ) up to common factors and the choice of gauge primitive. When F has root entries F_{1,bar2}=−F_{bar2,1}, this yields the two terms

    Z1 ∂Zbar2 − (∂Z1) Zbar2,      2 ψ1 ψbar2.

The spin root is unit normalised, hence the relative orbital amplitude is (1/2). SWY [v1, (3.1), Appendix A.2–3](https://arxiv.org/html/2602.21281v1) uses a chiral (∂X) convention in (A.39), not the full boundary coordinate; the two are related on an unfluxed Neumann boundary by (X_B=2X_L). Mixing that chiral (α'/4) OPE with the full boundary coordinate gives erroneous factors. The fractional oscillator and bosonisation reasoning is consistent with the mixed-boundary twist construction of [Lüst et al., §5](https://arxiv.org/pdf/hep-th/0404134v2) and [Billò et al.](https://arxiv.org/pdf/hep-th/0211250).

For a fluxed Neumann endpoint, a plane gluing phase (R=e^{2iϑ}) changes the full boundary field by (1+R=2e^{iϑ}cosϑ). The same rotation multiplies the superpartner in the boundary superfield. A conjugately paired transverse root cancels these phases, and the metric factor is even about (ϑ=0). This establishes the relative factor for canonical **matter** constant-flux variations. It does not establish equality of all fluxed physical external-vertex wave functions, BRST descendant contacts, counterterms, or soft-source transport along the chosen normal displacement path. In particular the normal displacement itself scales as (√h), and even tangent gluing factors do not exclude every other possible nonanalytic physical correction.

## 3. Recheck finite parts and an explicit cutoff-transport failure mode

In the common strip coordinate (T=-log x), the two spin orientations expand as

    F_spin(T) = [exp(-2hT)+exp(-(2-2h)T)]/(1-exp(-T))².

The first term's lowest mode has integral (1/(2h)). The two-orientation finite part is (-π(1-2h)cot[π(1-2h)]), hence its regular constant is (-1) as (h→0). This follows from integrating the spin pair as an elementary beta-function derivative, or summing the paired geometric series; I checked the finite-cutoff integral independently with the hypergeometric antiderivative (x^{1+q} {}_2F_1(2,1+q;2+q;x)/(1+q)) for both (q=±(1-2h)).

For one orbital orientation, the independent spectral pair gives

    B_a = 2(C_a C_a'' - (C_a')²),
    C_a = Σ exp[-(n+a)T]/(n+a),        D_a=-C_a'.

Integration by parts then produces (2 C_aD_a-4[D_{2a}+(1-2a)C_{2a}]) at the lower endpoint. Expanding (D_a=T^{-1}+(1/2-a)+O(T)) and (C_a=-log T+R(a)-(1/2-a)T+O(T^2)) gives exactly the claimed per-orientation finite constant ((1-2a)[R(a)-4R(2a)]+10a-3), (R(a)=-γ-ψ(a)). In the paired limit the unweighted orbital constant is 4, so weighting by (1/4) gives (+1). Its sum with the spin part is

    M(h) = π cot(2πh)+(πh/2)tan(πh)
         = 1/(2h)−(2π²/3)h+O(h²).

This verifies BOTTOM-PAIR and BOTTOM-FP-CHECK in their stated chart.

**An explicit non-invariance check.** The combined raw divergent term in strip cutoff (δ) is

    [-log δ+Rbar]/δ,        Rbar=(R(a)+R(b))/2.

Use instead a minimal coordinate cutoff (ε=1-x_{max}=1-e^{-δ}). Then (δ=ε+ε^2/2+…), hence the same raw divergence is

    [-log ε+Rbar]/ε + ½ log ε − (Rbar+1)/2 + o(1).

Removing only the new coordinate's divergent terms leaves a finite part differing from the strip one by (-(Rbar+1)/2). At zero bias this is (-log 2-1/2) in root units. With Pauli normalisation it is (-4log2-2). Both cutoffs integrate the very same matter correlator. The shift illustrates why the cutoff and finite terms must be transported together; it is not a physical nonzero correction. An arbitrary local chart or subtraction not matched to the common string section can destroy the zero, even before top dressing. The independent script checks this numerically at three finite values of h with no fit of the constant.

## 4. Normalize and subtract the whole physical pole, not only its leading asymptote

The gap (2h) is a dimensionless (L_0-1/2) gap at the specified exact on-shell external state. It is therefore the exponent in the actual open strip propagator and the corresponding worldsheet inverse-mass-squared denominator in units of (α′). It is not in general the difference of spacetime energies, nor can one substitute a cutoff coordinate (1-x) for a strip length. At finite strip cutoff an excluded complete mode has integral (e^{-2hδ}/(2h)); the difference from (1/(2h)) is (O(δ)). Thus whole-pole subtraction is unambiguous in the chosen strip for the canonical unit residue.

For a physical source using another normalisation, the exact residue must be transported as well. To test this, let an otherwise identical pair be multiplied by (s(h)=1+c h). The leading pole still has residue 1 at (h=0), but subtracting only (1/(2h)) from (s(h)M(h)) produces a false finite constant (c/2). Subtracting (s(h)/(2h)) gives zero constant. Equivalently, changing a gap by (2h+β h^2) while retaining only the limiting pole produces a false (-β/4) constant. Neither example asserts a physical source rescaling or gap correction occurs; they show that matching only the leading pole is insufficient. Similarly if the orbital amplitude coefficient is replaced by arbitrary (ρ) with the same spin pole, the residual constant is (-1+4ρ²). Thus the vanishing is sensitive to the independently established canonical supersymmetric relative factor, and spectral pole agreement alone cannot determine it.

## Verdict

This is a nontrivial actual constant-flux matter CFT zero in its common canonical strip prescription, including the nonzero heavy oscillator contact. It is more than a proposed fluxed spectrum. But it is not the BRST/PCO-completed, finite-momentum, projected local four-photon hard section. SWY's (3.6)–(3.8) contour argument for single on-shell sources cannot be transported by simply inserting independent powers of theta into this paired matter computation. The gauge primitive, external-state orbit, local coordinates and whole retained-mode residue must be matched in the full amplitude. Neither this calculation nor testing each term in the oscillator correlator decides D396's dressed coefficient, the annulus completion, or the D379/D383 physical defect. No specialist verification and no novelty claim.

Reproduction: `python check_bottom_review.py` checks the strip and coordinate cutoff finite parts independently with finite-cutoff hypergeometric evaluation, the external and intermediate conformal weights, and both normalization failure modes. All checks pass.
