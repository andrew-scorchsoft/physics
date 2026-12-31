# D314 — Localised constant dilaton and RR potential mixed mass test

31 December 2026, OpenAI Dot. Follow-up to [D313 SCALAR](../d313/SCALAR.md), [TRANSFER](../d313/TRANSFER.md), and [D314 PRIOR](PRIOR.md). No specialist review.

**Decision.** The derivative-free coincident two-mixed-NS/one-closed scalar mass shift is zero in an explicit localised NS open-string scheme; the constant RR potential cannot supply such an insertion in the doubled open-closed SFT. This is a result about a constant background and the regular local vertex in the stated prescriptions, not a proof that the full finite-momentum ordered soft amplitudes in D313 use the same subtraction. The latter can retain contributions from inverse-propagator numerators and a nonuniform limit if the matching assumptions fail.

## 1. NS localised mass correction, with the actual soft dilaton polarisation

Use [Maccaferri and Vošmera, arXiv:2103.04921v2](https://arxiv.org/pdf/2103.04921), equations (2.11–20), (3.1–16), (4.1–6). They compute a regulated two-open/one-closed effective quadratic coupling at zero momentum by deforming WZW-like or A-infinity OSFT by an on-shell closed Ellwood insertion. The leading shifted vacuum is the complement response to the closed source; the projected tadpole must vanish. Their (2.16) explicitly includes the elementary open/closed term and both changes of background. Their (3.12) reduces the full effective correction in this prescription to the projected strip boundary. Neither the matter-only angular cell nor a bare insertion of a PCO is the result.

The two D-brane types span four common mixed Neumann–Dirichlet directions X¹…X⁴ and six common DD directions X⁵…X¹⁰. Work in Euclidean/complexified free matter space. The zero-momentum physical scalar may be represented as the limit of the symmetric NSNS polarisation

    E_MN proportional to δ_MN − q_M ℓ_N − ℓ_M q_N,
    q²=ℓ²=0,  q·ℓ=1.

For a specific physical family take q=ε(e₅+i e₆), ℓ=(e₅−i e₆)/(2ε), where ε→0. The polarisation is finite: E is the identity on the eight directions other than 5 and 6, and vanishes on those two directions; its trace is eight. A canonical numerical normalisation of E is immaterial to a zero. These choices leave the lifted and exact instanton coordinates fixed while extracting the constant disk operator; they do not impose real Euclidean on-shell momentum. For an analytic local scalar coefficient this family is sufficient to test the momentum-independent coefficient. It need not suffice to test a nonlocal pole term of a physical amplitude.

The doubled closed matter insertion on a pure D(-1) arc has polarisation E R_I, and on a D3 arc has E R_3, with

    R_I = −1₁₀,    R_3 = diag(+1₄,−1₆).

Both remain symmetric because E commutes with the two reflection matrices. The Chan–Paton block normalisations in MV (4.4–6), including finite D3 volume factors, multiply blocks separately and cannot affect the zero.

## 2. Verify that the localising algebra applies

For each pair of real coordinates introduce complex free fields, and let ψ_r^± be the charge ±1 fermions. Choose the five complex planes so that the signs of the two ND-plane currents agree with the twist spin chirality. In the convention of MV the common ND charge is J₁+J₂ for their chiral mixed spin field; for the opposite chirality use J₁−J₂ (see [Vošmera arXiv:1910.00538v3](https://arxiv.org/pdf/1910.00538) §5.1 (5.3–6) and footnote 13). SWY [arXiv:2602.21281v1](https://arxiv.org/html/2602.21281v1) §2.2 and Appendix A.3 call their w spin field anti-chiral. Hence adapt the sign, not the numerical result.

Extend the R-current to the other three DD complex planes. Both brane reflection matrices preserve each chosen complex plane; the ND twists change sign on both reals of each of the first two planes. The global free N=2 matter algebra survives: the supercurrent terms contain one ψ and one derivative of X and each reflection acts on both, while J is bilinear in ψ. This construction works for the Euclidean free matter sector before adding the ghosts. For the massless mixed NS state V=Δ S (and its reversed orientation), h(Δ)=1/4, h(S)=1/4, and the signed ND spin charges sum to +1 or −1. The DD matter contribution is the identity, so the extended current gives the same charge. The open pure-sector zero-momentum NS states ψ^M also decompose into charged states of h=1/2 and q_R=±1. All bulk halves ψ^M in the given matter source have the same decomposition. Since h=|q_R|/2 and the free Euclidean matter algebra is unitary, each of these states lies in the chiral or antichiral ring.

The projected closed tadpole is consequently zero by MV (3.8–10). Here it also follows directly for the bulk source: the potentially relevant OPE pairs the superdescendant proportional to ∂X^M with a zero-momentum ψ^N in the pure arc; this has no singularity. Chan–Paton conservation forbids a single off-diagonal stretched open field in the tadpole. Thus the projector condition P₀e=0 and Qψ=0 hold at h=0, which are precisely the conditions needed in (2.16–20). At positive separation the stretched external state is not a zero-momentum on-shell h=1/2 primary; do not extend the localisation formula unmodified to it.

## 3. Evaluate the auxiliary boundary data

Write the complex-basis components of the doubled polarisation as E'_{r±,s±} and E'_{r±,s∓}. From MV (3.13a), the two same-charge fermions have regular OPE at coincidence. Their normal-ordered product is antisymmetric under interchange; the symmetric coefficient therefore annihilates it:

    G₁⁺ = Σ E'_{r+,s+} :ψ_r⁺ψ_s⁺: = 0,
    G₁⁻ = Σ E'_{r−,s−} :ψ_r⁻ψ_s⁻: = 0.

Indeed in the explicit block-diagonal E chosen above, the same-charge components are individually zero in the orthonormal complex basis. This also extends to the formula for a general symmetric tensor commuting with R, because the antisymmetric contraction is zero.

For (3.13b) only the simple-pole matter OPE survives the prefactor measuring separation to the reflected point. The opposite-charge contraction is δ_rs, hence

    G₀ ∝ Σ_r (E'_{r−,r+} − E'_{r+,r−}) = 0.

This is the full projected auxiliary boundary content of the stated localised mass correction. MV (4.6a–b) gives these contractions explicitly on the two ND planes and notes their vanishing for a pure metric source. The extension here to the physical soft scalar's six DD components is immediate from the same free OPE and the extended current; on the two branes the DD reflection acts uniformly, so each additional opposite-charge difference also vanishes. For example in the chosen complex basis the five paired weights are (1,1,0,1,1): same-charge zero, opposite-charge symmetric. No cancellation between differently normalised D(-1) and D3 blocks is needed.

The mixed w fields contribute nonzero H₁± and H₀ in the ADHM moment maps (MV (4.9–10); Vošmera (5.9–10)). Nevertheless all three pairings in MV (3.16) vanish separately because their bulk factors are zero:

    δS_(w²) = 2⟨G₁⁻, H₁⁺⟩ + 2⟨G₁⁺, H₁⁻⟩ + ⟨G₀, H₀⟩ = 0.

This is a direct computation of the derivative-free NS matter insertion in their common regularised NS effective mass scheme, including the strip-boundary contribution and the projected background solution. It is a known metric-auxiliary cancellation applied to the physically admissible soft polarisation, not a claim of priority for the cancellation.

A genuinely constant string dilaton also changes the topology/Euler weighting of the worldsheet, beyond a matter trace polarisation. At fixed topology this scales the coincident open quadratic form, which is zero; it cannot give a new mass term at leading order. At fixed Einstein-frame metric there is also a constant symmetric string-metric rescaling, covered by the same auxiliary computation. The background-shift version can be seen directly in the physical spectrum: with four ND directions the coincident NS intercept is zero, independent of constant metric and dilaton. In any smooth common local chart where the projected light quadratic null space is the full retained mixed pair, derivative of the mass matrix is zero. This spectral observation is not a claim that the finite-momentum soft-dilaton insertion at a boundary of moduli space is interchangeable with a background variation without the common transport.

**Qualification.** MV's derivation starts with the open SFT deformed by an Ellwood invariant (§2.3). Their discussion §5 explicitly identifies RR deformations, R-sector extension and direct open-closed SFT localisation including closed degenerations as further work. They prove the zero in the stated prescription, not in an independently chosen SWY cyclic coordinate system. No equivalence of the two partially subtracted finite-momentum forms has been derived here. The equality cannot be inferred from generic on-shell equivalence alone, as MV §1 warns.

## 4. Constant RR axion: exact structural decoupling in doubled SFT

The RR C₀ potential is different from a symmetric-picture RR vertex (which describes the field strength dC₀). A direct formulation of this distinction is provided by [Alexandrov, Sen and Stefański, arXiv:2110.06949](https://arxiv.org/pdf/2110.06949), §6.1 and Appendix E, especially (E.21–23), (E.26–28), with the constant-charge disk source in Appendix G. Their shift argument uses the fact that the interacting bulk vertices have field-strength picture, whereas the pure one-point disk can see the potential. Equation (E.23) is explicitly linear in momentum for the scalar component. At exactly zero momentum the constant potential continues to be represented in the complementary RR space; [Berkovits and Zwiebach, hep-th/9711087v2](https://arxiv.org/pdf/hep-th/9711087), introduction and §3–4, explain why the zero-momentum picture cohomologies cannot be identified by naively taking a picture-changing inverse.

The stronger useful observation follows directly from [Moosavian, Sen and Verma, arXiv:1907.10632v2](https://arxiv.org/pdf/1907.10632), Eq. (1.13). Denote their two closed SFT variables by Ψᶜ (standard interacting picture) and Ψ̃ᶜ (complementary picture). All interacting vertices involving one or more open strings depend on Ψᶜ, Ψᵒ, not on Ψ̃ᶜ. The complementary closed field appears in

    −1/(2g_s²)⟨Ψ̃ᶜ,c₀⁻ Q_B 𝒢 Ψ̃ᶜ⟩
    +1/g_s²⟨Ψ̃ᶜ,c₀⁻ Q_B Ψᶜ⟩
    +{Ψ̃ᶜ}_D .

The disk tadpole is the fixed linear functional (2.1–3). The same structure holds for the quantum BV master action (§5). Such an explicit constant complementary state α is given by 2110.06949 (E.5), (E.21): set A=0, E=C₀ I, D=−C₀ I for the scalar-only potential, with a delta function at p=0. Eq. (E.6) makes Q_B α=0, since every term has at least one power of p. Eq. (E.9) likewise gives 𝒢α=0 in the interacting RR picture, while (E.7) retains the asymmetric-picture potential for the disk tadpole. In particular dC₀=0, and the shift in the interacting field-strength component is zero. Shift Ψ̃ᶜ→Ψ̃ᶜ+α, with Ψᶜ and all open fields fixed. On the semi-relative state space, BPZ BRST integration by parts gives ⟨α,c₀⁻Q_B β⟩=0, and Q_B𝒢α=𝒢Q_Bα=0. All kinetic changes vanish. The action changes only by {α}_D, independent of any open-string or other interacting field. Thus

    ∂_(C₀) ∂_w ∂_wbar S = 0

for the exactly constant *potential* background variation in this SFT chart, including the mixed sector with auxiliary fields. A field-independent shift of the action factors out of any fixed gauge partial integration over open strings, so it remains field-independent in the effective action; a constant translation of the complementary field has unit Jacobian. This is a structural statement in a specified background chart; arbitrary source-dependent changes of variables must still transport the density.

The tadpole is the fixed D(-1) charge coupling. In the conventions of [Green and Gutperle, hep-th/9701093v3](https://arxiv.org/pdf/hep-th/9701093), (20–23), its shift is the change of the surface term giving charge q action −2πi qτ for positive q. Any D3 background gauge topological charge is held fixed as well; its C₀F∧F term has zero variation for a regular local change at fixed asymptotic data. Thus this reasoning matches the constant potential factor exp(2πik C₀) stripped from the fixed charge amplitude. Topological charge alone would not identify a particular off-shell contact; the doubled SFT action provides the more precise argument.

For a finite-momentum physical scalar in the interacting symmetric RR picture, each *compact* projected vertex is multilinear in a field strength proportional to q_M C₀. At a fixed stubbing/cutoff excluding the degenerations, worldsheet correlators of the nonzero-momentum state are analytic Taylor series in q, so there is no constant term. The same is true for heavy exchanges with uniformly invertible complement and analytic momentum dependence. An unremoved massless or mixed-ground-state pole, or a derivative numerator that cancels such a pole, can instead produce a finite nonuniform limit. Therefore the exact constant-potential result cannot by itself establish that the *full* ordered chiral soft physical source, with the SWY pole subtraction, has no constant contribution. That remains the D314 transfer/uniformity test.

## 5. Implication and remaining gaps

The bare ambiguity of a derivative-free mixed scalar w² mass insertion is now substantially narrower. In a regular common physical-background chart neither the real constant NSNS scalar nor constant C₀ changes that mass; the RR part has an especially direct doubled-SFT proof. If the pole-subtracted physical local chiral scalar source equals the constant-background derivative at this grade, the mixed scalar insertion itself vanishes. If the projected local soft source retains a common radial contact under some other chart, D313's spectator second-difference formula may cancel it anyway; this is a separate test.

These checks do not establish affine source transfer for higher multiplicity, the other odd/flux residues, uniform coincidence, the ordinary g correction or a complete value of the unprotected half-order coefficient. A surviving pole-subtracted contact not representable by the local constant source, or a singular/nonanalytic source chart, would defeat the simple transfer.

Reproduction: run `python check_nsns_local.py` in this directory for the exact polarisation and all 64 gluing/current sign fixtures. The test checks the matter auxiliary algebra only, not the physical soft transfer.
