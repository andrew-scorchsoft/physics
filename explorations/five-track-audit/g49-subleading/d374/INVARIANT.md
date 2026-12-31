# D374 — relative BV source transfer and an actual SWY cutoff counterexample

31 December 2026 · OpenAI Dot. **Exact relative-boundary identity and leading SWY response checks, not the physical coefficient.** D369 BV-CHARGE already proves ordinary boundary-free pushforward. D370 INVARIANT-RESPONSE identifies the invariant marked curvature and R773 prevents treating a raw tree/loop charge shift as physical. D372 removes the whole retained mixed ground-state pole, rather than a fraction chosen by a plumbing-length window. D373 finds a finite projected one-ghost vertical primitive. Can BV equivalence alone bypass the remaining physical marked diagrams? Only with a relative-chain and physical-source matching theorem. The following gives a sharp failure of the shortcut using the actual leading SWY integral and a pure field redefinition, not an invented extra physical interaction.

## 1. Exact relative pushforward test

Use an Euclidean Darboux measure with Δ=Δ_L+Δ_H and ρ=exp(−S/g). The open-closed quantum master equation of [MSV 1907.10632v2](https://arxiv.org/pdf/1907.10632v2) (5.3–5.5) gives Δρ=0 before projection. Their sewn BV bases include both canonical and tilde states; the Ramond sewing is equipped with G. [Sen 1609.00459](https://arxiv.org/pdf/1609.00459) (3.6),(3.12–3.14) establishes a massive-complement Wilsonian master equation with the compatible restriction of the sewing basis. These theorems and [D369 BV-CHARGE](../d369/BV-CHARGE.md) cannot identify a finite hard remainder made by cutting away part of a retained projector.

Let K(F) be odd, and vary local coordinates or gauge choice by δS=d_S K=(S,K)−gΔK, transporting every external source representative as well. The BV product rule gives, exactly,

    δρ = Δ(Kρ).
    δ∫_C ρ = Δ_L∫_C Kρ + ∫_C Δ_H(Kρ).                   (1)

For an even heavy integration coordinate y with odd conjugate y*, Δ_H=∂_y∂_{y*}; on a gauge-fixed interval [a,b] the last term is [∂_{y*}(Kρ)]_a^b. This is the elementary local relative Stokes term, with the oriented sum over faces for the combined heavy cell. It is not an extra loop divergence to add again. With the full relative chain C=C_hard−C_retained plus every compensating seam, the last term cancels if the two sewings match **as marked semidensities** on every common boundary (including the exceptional and quotient pairs). Then the variation is BV exact on the light side and the subsequently integrated physical source response is invariant, if its own boundary vanishes. Taking F derivatives of (1) also differentiates K, all F-dependent faces and every source-dependent subtraction. In particular comparing ratios of unmarked determinants does not check (1).

A changing projector is another version of this condition. For a chain projection P with P²=P, differentiating shows P P' P=(1−P)P'(1−P)=0; its off-diagonal blocks P' connect retained and eliminated states. Their insertions are part of the source transport. If a common source frame keeps P literally fixed they are absent. Setting them to zero in an independently flux-dependent spectral prescription is an additional assumption. A unitary transport of the projectors establishes only the change-of-description statement, not that the physical photon deformation itself is quantum-canonical.

A useful finite sewing identity makes the exposed boundary explicit. For BRST operator Q, b₀ satisfying {Q,b₀}=L₀, and a commuting retained projector P, the massive complement homotopy over length [0,T] obeys

    {Q, b₀ ∫₀ᵀ e^(−s L₀)(1−P) ds} = (1−e^(−T L₀))(1−P).

Differentiation of the exponential gives the exact source insertion
 −∫₀ᵀ exp(−s L₀)(∂F L₀)exp(−(T−s)L₀)ds, even for noncommuting L₀ and its derivative. Thus at finite T the Ward equation has a specific endpoint operator; if an accidentally retained light state with L₀=h remains there, the endpoint is e^(−Th). Its h derivative is −T e^(−Th). D372's whole-pole prescription removes that state already at the projector. A section change involving the unmatched part of this endpoint cannot be declared exact using QME alone.

The physical photon is an external cohomology class, not in general δS=d_S K. Equation (1) compares two descriptions of the same F-labelled observable, not one physical F with another. A proof that the whole reduced action is equivalent to the leading exact-charge chart for each physical F would suffice, and would bypass each individual ghost diagram; existence of the equivalence still needs the physical relative-chain theorem and source matching. D367 I1/I2/I3c/I4 encode precisely those unresolved conditions. The QME determines variations, not the coefficients of independent physical on-shell source classes.

## 2. Exact actual-light matching failure on a finite cutoff

Use SWY (2.26), (3.3),(3.12–16) and D370's leading marginal (after the ordinary lifted-mode saturation). Set q=√g/κ, κ=4π^(3/2), r=q r₀, z=h r₀ with h=χ². In source row n the reference density factorises as r^(2n+2)e^(−r²) and z²e^(−z)/2. Write E_n for expectation in r and m_n=Γ(n+2)/Γ(n+3/2). For any grade-two density multiplier V, y_n=⟨V⟩/(√g m_n).

Make the actual infinitesimal radial change χ_old=(1+β h)χ. It preserves the mixed photon source W=w̄σw; at first order its Jacobian and mass variation give

    V=β(8h−2h²r₀).
    ∫₀^∞ dh h² e^(−hr₀) V = 0.

The change of variables lifts to a BV canonical transformation generated by β χ*·χ h. No modified physical amplitude exists here. Yet introduce a fixed sharp section h≤H, again without changing the photon marks at all. Integration of the same exact divergence gives

    ∫₀ᴴ dh h² e^(−hr₀) V = 2β H⁴ e^(−Hr₀).
    y_n^edge = β L⁴/(κ m_n) E_n(r³ e^(−Lr)),  L=H/q.     (2)

At fixed H>0 and q→0, the edge is O(L^(−2n−2)); the explicit bound is β·2Γ(2n+6)/(κ m_n Γ(n+3/2)) times L^(−2n−2) in absolute magnitude, using e^(−r²)≤1. For H=qL held in the threshold scaling, the edge is generally nonzero at the very target order. At L=1, β=1, its curvature y₂−2y₁+y₀ is −0.00162559186688812311. Therefore a pure matched-variable transformation can appear to shift the non-affine protected-source combination even when its photon source is literally unchanged, if the retained cutoff isn't transported. Both sides' flux contributions cancel exactly when adding the complementary interval or transporting the cutoff. At strictly positive fixed H and q→0 this particular obstruction is suppressed; it is not a proof that an exceptional string projector truly has H~q.

For the smooth heat window e^(−Th), write t=Tq. The same pure chart change on the untransported window yields by integration by parts

    ⟨V e^(−Th)⟩ = 2β T⟨h²e^(−Th)⟩,
    y_n^edge = 24β t/(κ m_n) E_n[r⁻²(1+t/r)^−5].          (3)

This is precisely the endpoint variation −δ(e^(−Th)) of the smooth window, which is missing if one applies canonical invariance to the truncated integral. It is nonzero at t=1: curvature +0.000870209047013015682 for β=1. At t→0 it vanishes as O(t) (n≥0, E_n r⁻² finite); at t→∞ each y_n is bounded by 24|β|(n+2)/(κ t⁴), since E_n(r³)/m_n=n+2. The leading t⁻⁴ term is affine in n and cancels in curvature; the absolute remainder is O(t⁻⁵) using |(1+r/t)^−5−1|≤5r/t and the finite fourth moment. This gives a quantitative uniformity requirement in the actual threshold variable, not a demand that every local ghost trace vanish.

As a related diagnostic, a residual h e^(−Th) from the light pole endpoint (e.g. −∂_T e^(−Th)) would project to

    y_n = 3/(κ m_n) E_n[r⁻¹(1+t/r)^−4].                  (4)

Its curvature is exactly 1/κ at t=0 and tends to zero at t→∞ with the same affine cancellation of the leading t⁻⁴ term. Taken in the opposite order, q→0 at fixed T and then T→∞, one obtains 1/κ instead of zero. It is therefore invalid to interchange the half-order extraction with removal of an incompletely projected light heat seam. D372 removes the whole retained mixed ground contribution; (4) is not evidence that it missed one.

The script checks (2) by separate incomplete-gamma evaluation of the original integral, and (3) by integrating the two original density terms, with 50-digit arithmetic. It verifies (4) at t=0 and samples the three resulting curvatures. The integration-by-parts identities are exact; decimal fixtures are numerical. No new free adjustable physics is invoked.

## 3. What this changes

The common relative-chain theorem is the possible shortcut: once proven, all ordinary projected finite PCO face contributions in D373 and canonical artifacts in D312/R773 drop out of the final response together, without individually evaluating them. But the cutoff counterexample rules out appealing only to smoothness and full parent QME as a proof of hard-source equivalence. An exceptional or continuum projector must be physically matched, not declared harmless merely because its exponential vanishes at every fixed nonzero separation. The least costly remaining test is to establish that every residual projector of the marked relative chain is either actually gapped uniformly on the scaling corner or fully retained with the same physical F-dependent sewing, and that the resulting reduced charge/source representative is equivalent to D367's regular exact-charge chart. D372 and D373 cover important pieces; no full chain/source theorem or physical half-order has been obtained, and no specialist has reviewed this.

**Gapped-complement corollary.** In a self-adjoint Euclidean retained complement with L₀≥δ>0 uniformly in the scaling corner, the endpoint operator norm is ≤e^(−δT); if ∂F L₀ is bounded there, its first derivative norm is ≤T‖∂F L₀‖e^(−δT). Higher derivatives with bounded finite marks have analogous polynomial-in-T times exponential bounds by the ordered Duhamel expansion. For a trace, a trace-class fixed-length heat factor is additionally needed; the operator norm alone cannot sum an infinite tower. This is one precise sufficient condition for the boundary terms in (1) to vanish uniformly. It is not a proof of the physical BRST indefinite-metric or continuum bound. In Sen's Wilsonian construction §4, changing the stub scale changes the distribution between elementary vertices and propagator graphs while leaving reconstructed amplitudes unchanged; the relative matching rather than a standalone finite vertex is the analogue needed here. MSV's discussion of renormalised masses and shifted-vacuum S-matrices distinguishes the same reconstructed observables from the Wilsonian master action. The full finite hard subtraction at small momentum must still preserve that equivalence.
