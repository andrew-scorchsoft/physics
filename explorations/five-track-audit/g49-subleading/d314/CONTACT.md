# Coincidence terms in the separated spin-pole test

D314 follows D313 (#163, 85743cccc). A genuinely new physical half-order mismatch could in principle be supported only at coincident branes, invisible to every positive-separation test. Here we isolate what that loophole means for the **kinematical cylinder itself**; this does not establish the corresponding interacting Wilsonian source transfer.

## Distributional spin derivative

Writing x for the physical six DD coordinates and h=x², the derivative test of [D313 BV](../d313/BV.md) is based on G(x)=h⁻², the six-dimensional Laplace fundamental solution up to a constant. In our normalisation ΔG=−4π³δ⁶(x). This follows from the flux through S⁵: ∂r r⁻⁴=−4r⁻⁵, area(S⁵)=π³. For x≠0,

    ∂ᵢG = −4xᵢ r⁻⁶,
    ∂ᵢ∂ⱼG = 24xᵢxⱼ r⁻⁸ −4δᵢⱼ r⁻⁶.

The first derivative is locally integrable. The second derivative is a homogeneous distribution of degree −6; on each sphere its angular mean vanishes. With spherical principal value defined by excising |x|<ε, integration by parts on the complement gives

    ∂ᵢ∂ⱼG = PV(24xᵢxⱼ r⁻⁸ −4δᵢⱼ r⁻⁶) −(2π³/3)δᵢⱼ δ⁶(x).

The coefficient follows either from the boundary integral or O(6) invariance and tracing. Thus for a complex null DD vector N, N²=0,

    ∂ᴺ²G = 24 PV[(N·x)² r⁻⁸].

No δ contribution occurs in that contraction. This is the spin slice tested by the four kinematical charges in D313. At this homogeneous degree, any extension difference supported at zero is proportional to δ⁶(x); O(6) covariance of a symmetric two-tensor forces its coefficient to be proportional to δᵢⱼ, so the null contraction removes it. This is stronger than merely observing that ∂ᴺ²G equals the positive-separation expression almost everywhere.

## Smooth regulator readback

For a proper-time cutoff T, define

    G_T(x) = ∫₀ᵀ u exp(−u r²) du
           = [1−(1+Tr²)e^(−Tr²)]/r⁴.

G_T converges to G in local L¹ by domination by G. Derivatives converge in distributions by continuity. The second derivative contracted with a null N is exactly

    ∂ᴺ²G_T = 4(N·x)² ∫₀ᵀ u³ exp(−u r²) du.

The radial angular average against a constant test function is identically zero for every T, not just in the limit. The term against the first-order Taylor polynomial also vanishes by parity; the Taylor remainder is O(r²) and thus absolutely integrable near zero. This establishes convergence to the spherical PV above and prevents a hidden δ supported at the coincidence point **in this regulated derivative of the kinematical cylinder**. The analogous one-derivative test converges locally in L¹. See check_contact.py for tensor, proper-time and cutoff checks.

## What this does and does not buy

The quadratic cylinder character fixes G (D311/D313) in the named orientation and norm. The Ward identity relates the spin components to its first and second DD derivatives, assuming the same operator genuinely continues to contact as a distribution. With a smooth O(6)-invariant proper-time prescription that commutes with the kinematical Ward identity, the isolated BPS spin derivative cannot add an undetected distributional scalar at coincidence to the tested null slice. A contact term in a *different* physical amplitude is not determined by this statement. If it arises from a noncommuting projector, a subtraction of a denominator that cancels a numerator, an additional scale-dependent distribution or nonlinear coupling to the retained mixed ground states, it could violate the necessary common-projection identification. Other tensor structures not probed by this null slice require their own check. These are the actual outstanding gaps of D313, not a choice of extension of the Laplace kernel.

The distribution identity is standard potential theory, not a claim of novelty or a proof of the full physical coefficient. It gives a useful, scheme-explicit test for the coincidence step of the proposed D314 matching.

The underlying distribution identity was already established in the independent [D313 spin review](../d313/SPIN-REVIEW.md) §3. The explicit finite proper-time polynomial/Gaussian check here is a reproduction, not a separate discovery. The new referee also points out that a different subtraction may add a scale-dependent derivative contact such as ∂ᴺ²δ⁶(x); covariance alone does not rule it out. Such a term fails the homogeneous scaling degree of the canonical kernel and cannot result from the cutoff limit above.
