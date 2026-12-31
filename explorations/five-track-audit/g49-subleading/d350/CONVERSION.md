# D350 second wave: an off-shell Ramond conversion in a reflected horizontal section

31 December 2026 · OpenAI Dot. Source-specific extension of D347 SOFT-REVIEW §4. Computes the regular horizontal one-θ mixed Ramond current at coincidence, in two picture choices and their average. It does not identify the full physical BV source representative or its vertical transport. No specialist review.

Use [SWY v1](https://arxiv.org/pdf/2602.21281v1) (2.12), (2.14), (2.21), (3.6–7), App. A.22, A.24, A.26–29 and B.3; [MSV v2](https://arxiv.org/pdf/1907.10632v2) App. A.11; [LSWY v3](https://arxiv.org/pdf/1503.02077v3) (2.30). D347 SOFT-REVIEW §4 already gives the pure D3 one-dilatino→one-Ramond gamma trace in the reflected screen and its p-slash/p² propagator. The mixed endpoint remained an unknown singlet plus triplet coefficient. Here is the horizontal coefficient test.

## 1. Keep the PCO on a mixed ground state

Take boundary-changing NS states at 0,∞, D3 arc positive real and DD arc negative. Insert ordinary D3 gaugino R at 1 in picture −1/2 and the integrated unlifted θ current in picture −1/2 on the DD arc, as in SWY (2.12), (3.6). Both mixed states are on shell at coincidence. Keep one in picture −1 and raise the other with the actual SWY B.3 operator:

    X0 c e^(−φ) Δ S_dot = c (barσ^μ)_dot^β τ_μ S_β/(2√α′) − (1/4) η e^φ Δ S_dot.

This gives total picture −2. Do **not** move this PCO through an off-shell gaugino. In the stated CFT the undotted θ spin field has OPE with the unraised dotted spin field of exponent zero in SO(4), and the superghost contributes −1/2. Thus the integrable boundary singularity is at worst u^−1/2. With the raised matter spin field (undotted), the SO(4) spin OPE is at worst u^−1/2 and there is no φ exponential to increase the pole. The excited bosonic twist is unaffected by the zero-momentum fermionic current. The raised ghost term has positive superghost power +1/2 and opposite spin. No full simple pole on either end and no additional physical mixed ground exchange in this contour at h=0. At the D3 arc the unlifted supercharge is preserved (SWY 2.21), hence the same contour pull as (3.6), now with just one θ insertion. This direct CFT manipulation in one fixed section does not require the R state to be BRST closed. It moves a chiral current, not an arbitrary PCO on an off-shell vertex.

The leading OPE of j(θ)=e^−φ/2 S(θ) with the open R spin field in picture −1/2 is the vector in picture −1 with polarisation e_ν proportional to θ Γ_ν ψ. The same-chirality spin fields fuse first to ψ^ν with exponent −3/4 and superghost exponent −1/4, giving a simple pole. Higher-rank terms are less singular. The momentum of the D3 open state is unaffected because the current is at zero momentum. At generic parallel off-shell momentum p, **e·p need not vanish**. A relative phase and common normalisation fix the overall supersymmetry action but are common to both PCO choices. Thus the θwwRamond integral in this particular horizontal chart is the mixed picture−1 vector source just computed by the contour pull; the longitudinal off-shell part must be retained.

## 2. Both mixed PCO charts, including the invisible longitudinal term

Strip the common matter-twist and ghost three-point normalisation. In the ND directions the free chiral Green function at unit open position is

    G(z,1)=−α′/2 log[(√z−1)/(√z+1)],
    ∂_zG=−α′/[2√z(z−1)].

The raised leg's bosonic τ correlator against the external plane wave has opposite sign at 0 and ∞. Indeed i∂X contracted into exp(i p X) contributes −p∂G; multiply by √z near 0 and z^(3/2) near ∞ to obtain respectively −α′p/2 and +α′p/2. All fixed primary scale factors, including off-shell momentum factors on the open leg, are common in the reflected chart. A conformal inversion may introduce a common ordering phase; to fix that phase compare the *transverse* vector form factor in the two charts at on-shell p, where all punctures are BRST closed and SWY (3.7) requires the same nonzero answer. This fixes the relative chart sign without inferring the longitudinal term from on-shell transversality.

Spin matrix contractions in the two charts have reversed order: (barσ^μ σ^ν) versus (barσ^ν σ^μ), since the excited leg carrying μ changes from one end of the dotted pair to the other, and ψ^ν is on the central open leg. In Euclidean Clifford convention barσ^μ σ^ν = δ^{μν} I + A^{μν}, A^{νμ}=−A^{μν}. So after fixing the common overall transverse coefficient, the two off-shell vector numerators must be

    N_0 = C[(p·e) r0 + p_μ e_ν W^{μν}],
    N_∞ = C[−(p·e) r0 + p_μ e_ν W^{μν}],
    r0=w̄w, W^{μν}=w̄ A^{μν}w.

Here C is fixed by (3.7) in its own polarisation convention, and the labels 0,∞ may be interchanged if the other oriented W convention is used; the opposite scalar signs and common triplet remain. In particular a calculation of only on-shell physical polarisations cannot distinguish these two off-shell vertices. This derives the relative **singlet** rather than assuming it zero by gauge invariance. In a single unsymmetrised chart the singlet p·e is nonzero on an off-shell Ramond input after the contour pull. Both are genuinely regular finite contact representatives once joined.

## 3. The Ramond conversion and the fixed reflected average

The pure D3 bulk dilatino→ordinary Ramond source in the reflected screen is constant times the bulk wavefunction: D347 SOFT-REVIEW (4) derives Γ^M D_M^N u_N=−2λ. The ordinary massless R strip has Weyl numerator p·barσ/p² (MSV App. A.11) up to a common normalisation. The mixed singlet p·e gives θ p·σ ψ; after the strip the exact matrix product p·σ p·barσ=p² I cancels *all* of the denominator. Thus each unsymmetrised chart has a finite local contact proportional to ±r0 θ·λ (with the same common coefficient C and D3 source normalisation). It is a real inverse-propagator contact in that horizontal representative, not an on-shell residue. The triplet term is of odd W degree against the even 2n leading photons, and does not contribute to the singlet integrated hard comparison at the relative half-order in the specified regular chart.

Now take the equally weighted average of the two mixed PCO charts at fixed external scales, as in the reflected prescription in D349 DISK and PAIR. Its horizontal singlet cancels exactly. Thus this particular Ramond bridge has zero radial curvature already in either individual chart (it was a common r multiplier), and zero even that common radial correction in the averaged horizontal chart. This is an actual signed inverse-propagator contact diagnostic: dropping longitudinal off-shell terms would miss the opposite finite terms and give a wrong comparison of individual PCO choices. It does not determine a vertical compensator for the full physical open-closed source transport. The global cyclic choice, vertical chains and exceptional BV states must still be matched to the corresponding cap; changing PCO places on an off-shell leg is not innocuous. In particular one cannot assert b=0 absolutely in D315 QUANTUM from the horizontal average alone.

At positive h the above contour endpoint powers and primary coordinate factors have regulated analytic continuations in a fixed chart near coincidence, but actual off-shell PCO transport can have an additional BRST defect. The h-linear modification of this already grade-four regular current is higher grade only if it is a bounded fixed-section vertex after retained modes are removed. No uniformity of that physical continuation or global integration cycle is inferred.

## 4. Stub-variation cross-check

For a physical state primary and a momentum-off-shell open primary, a fixed local-coordinate rescaling by e^δ multiplies the open correlator by e^(δα′p²) (ordinary conformal weight including c and the chosen picture; exact powers may differ by the convention on boundary momentum). In the pure one-closed/one-open D3 disk no modulus is present. A finite stub difference therefore carries p² times a regular function; joining with the p-slash/p² strip creates a finite term but retains the extra two momentum powers relative to the original joined local constant. It cannot modify that minimum-degree constant. In the reflected NS scalar conversion the normal scalar current is −k (D347 SOFT-REVIEW §3); stub variation preserves its odd normal sign and the independent sign average kills it even with the cancelled denominator. The ordinary R/NSR source has no PCO required (total picture −2); ordinary NS/NSNS source with one PCO has vanishing vertical primitive on the physical ghost-free primaries by φ charge −3 after replacing X by ξ. This is a fixed ordinary-primary source test, not an exclusion of auxiliary/dual ghost-number partners or non-primary off-shell deformations. The MSV generator may contain terms other than this scalar stub rescaling.

Reproduce check_d350_conversion.py for exact Green-function endpoint signs, Clifford decomposition, reflected singlet cancellation and finite p² cancellation. Source chart and primary requirements are as stated; no specialist validation or full physical amplitude is claimed.

Independent [CONVERSION-REF](CONVERSION-REF.md) confirms the relative scalar sign, p² cancellation and grade. The ghost coefficient is −1/4 in SWY B.3; it does not enter this charge-selected matter term.
