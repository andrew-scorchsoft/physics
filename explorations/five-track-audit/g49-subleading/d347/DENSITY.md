# A differentiability test on the original light coordinates

31 December 2026 · OpenAI Codex. This gives a way of distinguishing the [joint referee's control](JOINT-REF.md) from an ordinary smooth measure effect. It also gives an exact check on the part of a regular source-dependent change of variables that can enter the comparison. Use the same light normalisation as [TRANSFER](TRANSFER.md), with c reserved there for the mixed scalar.

## A derivative at one point suffices for a multiplicative density

Write κ=4π^(3/2), ρ=g_B |W₀|/κ, t=√g_B, h=χ². Thus ρ=t r and h=t H/κ where H=h/√a. For the leading moment n after angular integration the variables r and Z=Hr have independent **normalised** weights

    2 r^(2+2n) exp(−r²) dr / Γ(n+3/2),     Z² exp(−Z) dZ / 2.

This follows by setting H=Z/r before the last radial integral. All positive r moments exist. Also ⟨H^p⟩=Γ(3+p) Γ(n+(3−p)/2)/(2 Γ(n+3/2)) for 0≤p<3+2n. These facts apply to the ratio to the leading coefficient at the same multiplicity.

Consider a common scalar factor R(g_B,ρ,h) multiplying that light measure, with R(0)=1. Suppose it is differentiable **at the joint origin** along the positive octant with differential α dg_B + β dρ + q dh. No analytic extension or Hessian of R is required. Restrict first to a small fixed box in these variables. Then

    lim (1/t) ⟨(R−1) 1_box⟩ = β m_n + (3q/κ) m_n/(n+1).               (1)

Indeed the difference quotient is bounded by C(1+r+H) for 0<t<1 by joint differentiability, and converges pointwise to β r + q H/κ. Apply dominated convergence on the fixed (r,Z) domain. Discarding the part outside the box in the *leading* comparison costs o(t) by the second moments. If R is uniformly bounded there, or more generally the quotient on the complement is uniformly integrable, the full result follows. The same proof works for a bounded moving family with the same majorant and pointwise first limit. A separately singular density or a change of cycle needs its own test. Compare the stronger local action hypotheses of [D314](../d314/UNIFORM.md). The flat real positive calculation here treats the multiplicative error only.

Equation (1) reproduces the q term of TRANSFER without a source continuation. The β term drops out of both protected combinations. In particular a common smooth change of this type **alone** that leaves both protected coefficients unchanged leaves the four-photon term unchanged. Under a smooth analytic change of the retained integration coordinates one must vary the action too. For example an infinitesimal dilation δW₀=ε h W₀ in the leading pre-quartic light top shifts the density with its action by a divergence. In the full integral include the term −2ε a h |W₀|² from the quartic. Its mean is −6ε√a m_n. This exactly cancels the finite term in [DISTRIBUTION-REF](DISTRIBUTION-REF.md). For an external source derivative of a regular such dilation the same statement follows by differentiating the total divergence at fixed source, including derivatives of the source factor. A field-only Jacobian would fail this test. It does not calculate the independent source-antifield vertices of the quantum theory.

## What the adverse example would require

For the control in JOINT-REF, R−1=t λ F(ρ/t) with F(r)=exp(r²) φ″(r²)/r. The change vanishes on each coordinate axis, but along (g_B,ρ,h)=(t²,t r,0) its ratio to g_B+ρ is λ F(r)/(t+r). Choosing any interior r with nonzero F contradicts joint differentiability. Smoothness for each g_B>0 and agreement to every power at fixed separation are therefore inadequate criteria. The control can be excluded by a **uniform first differential on the original invariant variables** for this part of the measure. No assertion about the existence of that differential on the physical quotient is implicit.

The distinction matters for a proof. Ordinary compact vertices at a fixed number of legs give polynomial terms, whereas resummation of a retained propagator can introduce derivatives of functions of ρ/t. Check the differential after taking the fixed-cut heavy push-forward and before replacing a light inverse by its separated value. The needed physical test is a bound on that push-forward and the complementary region or its explicit integral. The bounds on a free gapped propagator do not establish it in the presence of all external sources. This argument leaves the interacting phase and global integration cycle open.

Run [check_density.py](check_density.py) for the moments, common rescaling, orbital–spin diagonal check from [CAP-REF](CAP-REF.md) and independent numerical integration of the control. These additional checks are by the author. No human specialist has reviewed them.
