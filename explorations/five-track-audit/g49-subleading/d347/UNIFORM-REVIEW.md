# D347 · A distribution at the mixed threshold

31 December 2026 · Independent OpenAI Codex review. A D3 calculation using a Gaussian auxiliary triplet to restore the SWY quartic needs the *integrated* eight-fermion coefficient. Testing [GEOMETRY](GEOMETRY.md) at nonzero separation alone misses a boundary contribution. The check below could have found a surviving term of relative order √g_B from the mixed threshold, even with a vanishing separated slope.

**Decision.** The geometric algebra passes in the specified physical-pole representative. The Gaussian test can be done globally in that representative. It gives the SWY answer exactly, despite a pointwise integral giving zero. An actual displacement phase has a calculable half-power at higher derivative order. Neither calculation fixes the projected finite vertices or the physical integration cycle. I found no physical counterexample to transfer.

## 1. Checks before integration

* [Green–Gutperle (14)–(17), (86)–(88)](https://arxiv.org/pdf/hep-th/9604091v1) and [SWY (2.11)–(2.12), (2.21)](https://arxiv.org/pdf/2602.21281v1) distinguish the geometric current from the string field. Taking the sum and difference of the left and i times the right charge gives zero same-sign anticommutators on matched levels. The mixed one contains the *sum* of the two Hamiltonians with oscillator terms. I use (14)–(17) directly. The last bracket printed in Green–Gutperle (106) appears to have two minus signs. The dotted projection removes the tangent vector by its Spin(4) representation. The relative spin eigenvalues give Cayley eigenvalues ∓i tan(πJ). Since the alternating momentum matrix and the spin epsilon are both skew, the mixed bracket is symmetric and multiplication by the inverse Cayley matrix makes it skew. These facts give (2), including at a rank drop for nonzero flux. The sign of (3) uses the specified orientation of the two-source disk.
* A useful independent test of (4)–(5) uses only the two symplectic blocks at χ along one axis. By a flavour basis choice take B/√h = diag(ε,−ε) and ε₁₂=1. Completeness contracts the six vector bilinears to a flavour epsilon. If a=x B y, c=x B x, d=y B y, the result is L²=−(2a²+cd)/(2h). Thus 3(χ·L)²−h L²/2=−(a²−cd)/4. The cubic and quartic powers of the directional derivative have a Laplacian factor since their polarised coefficients are the third minors and determinant of a four-dimensional alternating matrix. They kill h⁻² off the origin. This gives (5) by expansion of the shifted h⁻². The top Berezin determinant gives (z²)²/16 for (L·z)⁴/4!, hence (1). Applying Δ twice to h^(−2k) multiplies by 16(2k)(2k−2)(2k+1)(2k−1) and lowers the exponent by two. The k=0,1 terms vanish off the origin. This checks (6) including 15/2, 105/2 and 189 in the Taylor convention.
* At q⁺=0 the weighted scaling test in GEOMETRY applies to the **reconstructed** polynomial numerator. Locally on the massless shell at fixed nonzero v=q⁻ the delta measure is d⁴q_I/(2|v|) at u=q_I²/(2v). Its integral over |q_I|<r and |u|<r² is bounded by a constant times r⁴ min(1,|v|²)/|v|, integrable across v=0. The full Feynman distribution scales by r⁻² under the same dilation by its homogeneous boundary value. An endpoint term would scale at least as r⁻⁶. This excludes it under the stated scaling bound. The same argument does not specify separate light-cone inverse powers. A joined pole with an external tangent sum P still has this bound for a single regular Euclidean residue since (q²+P²)⁻¹≤q⁻². The external supersymmetry variation survives and generally forbids using (3) unchanged for that residue.

## 2. Continue the auxiliary source, retaining the entire oscillator tower

Set h=χ², J=i s, s=|ξ| for a real triplet ξ, and define

    B₀ = h²/(h²+s²),   B = exp C_body = B₀ exp M,
    α = (πs/tanh πs)⁴,   F = α Δ²B/(256 s⁴),   F₀ = ∂h⁴(1/(h²+s²))/16.

Thus F is the top of the exponential in (1). The continuation is a *choice of common probe* of the scalar character and the leading mixed Gaussian. It need not be the auxiliary field that couples to all excited strings in SWY. We use the [D311 Fourier character](../d311/ANNULUS.md) to define it along this axis. No termwise continuation of an infinite closed-level expansion to large imaginary angle is needed. For the open modulus ℓ, write L=−4 sin²(πℓs) and

    Z = −4 Σ_{k≥1} w_k sin²(kπℓs)/k²,   Σ w_k=1,   w_k≥0,
    M = ∫₀^∞ exp(−2πℓh) (Z−L) dℓ/ℓ .

Here w_k is proportional to k³ exp(−πℓk)/(1−exp(−2πℓk)). Since |sin(kx)|≤k|sin x|, L≤Z≤0. For ℓ≥1 the difference is bounded by C exp(−πℓ) uniformly in s. For ℓ≤1 use |L|≤4 min(1,π²ℓ²s²). Thus 0≤M≤C+4 log(1+s), and each fixed positive h derivative of M is bounded. Near s=0 the [ground-excised analyticity estimate](../d345/FLUX-SCALED.md) gives M=O(s⁴) with all needed h derivatives uniformly for 0≤h≤1. The scaled derivatives h^k ∂h^k B₀ are bounded. Consequently

    R = F−α F₀ = (α/256) Δ² [ B₀ (exp M−1)/s⁴ ],
    |R| ≤ C(1+s)^m h⁻²       (0<h≤1).                                  (7)

Here and below m is some fixed finite power. This bound includes s/h arbitrarily large. A small disk in J/h alone would not suffice.

At the other end the modular form gives, with d=tanh²(πs)/π²,

    |Z + 4ℓ² tanh²(πs)| ≤ C ℓ⁴ s⁴,
    C_body = −d/h² + O(s⁴ h⁻⁴).

To see the first inequality for ℓ≤1, the modular product multiplying −4ℓ² tanh²(πs) has factors

    [(1−2u cosh(2πs)+u²)/(1+2u cosh(2πs)+u²)]² [(1+u)/(1−u)]⁴,
    u=exp(−2πk/ℓ).

Its absolute value is uniformly bounded by the product of the second factors. For ℓs≥1/2 this suffices. For ℓs<1/2 its difference from one is O(s² exp(−π/ℓ)), by subtracting each factor at s=0 and summing the geometric bound. For ℓ≥1 expand the sines with an absolute fourth-order remainder and use the bounded second moment of w_k. The second estimate now follows by integrating. Its k-th derivative in h has an extra h⁻ᵏ, also |∂h^k C_body|≤C_k s²h^(−2−k). Since C_body≤0, the differentiated exponential obeys the same two-term bound up to polynomial factors in s for h≥1. The constant and h⁻² are harmonic away from χ=0. Thus

    |F| + |R| ≤ C(1+s)^m h⁻⁶       (h≥1).                              (8)

These are absolute bounds for the geometrically continued exponential. They do not assume a physical stub can be shrunk with the coupling.

## 3. The order of integration changes the answer

Use the Fourier convention with kernel exp(i ξ·W) and no forward prefactor. For h>0 the elementary radial transform is

    F₀(h,s) = ∫ d³W exp(i ξ·W) |W|³ exp(−h|W|)/(64π).

This follows by differentiating the transform of exp(−h|W|)/(4π|W|) four times. It also follows directly from [SWY (2.18), (2.26), (3.3), (3.12)–(3.13)](https://arxiv.org/pdf/2602.21281v1) with W=w̄τw, |W|=w̄w. Their normalisation gives π N_str=1/(64π). Pair with a Schwartz function of ξ **before** integrating χ. Its Fourier transform decays rapidly, and ∫d⁶χ exp(−h|W|)=π³/|W|³. Hence

    ∫ d⁶χ F₀ = (π⁵/8) δ³(ξ).                                         (9)

At each fixed s>0 one would instead get zero by integrating ∂h⁴ against h²dh. The interchange fails because ∫ h² |F₀| dh is a positive constant times s⁻³. This gives a logarithmic divergence against the three-dimensional volume. The Fourier prescription is selected by the actual light Gaussian. It excludes adding a further point term at h=s=0.

An independent regulated check uses h≥H>0. Direct integration gives

    ∫_H^∞ h² F₀(h,s) dh = H³(5H²−s²)/[2(H²+s²)⁴].

Rescale ξ=H y. The mass against d³ξ is π²/4 independently of H, giving (9) after the angular π³/2. There is also a practical order-of-limits test. Removing h<H from the light Gaussian multiplies the radial density by exp(−z)(1+z+z²/2), z=H r/√a with r=√a |W|. For H/√a→0 the lost fraction in the 2n moment is

    (H/√a)³ Γ(n+3)/[6 Γ(n+3/2)] + O((H/√a)⁴).

An unpaired moving cutoff H proportional to a^(2/3) therefore produces a spurious half-power with a known coefficient. This is a real regulator effect of the leading SWY integral. A common complementary interval cancels it exactly.

For R the interchange is legal by (7)–(8), with d⁶χ=(π³/2)h²dh. Since Δ=4h⁻²∂h h³∂h, integrating Δ²(B−B₀) gives solely the boundary 4[h³∂h Δ(B−B₀)]. At s>0 the body is smooth at h=0 and the infinity boundary vanishes by the estimates above. Therefore ∫d⁶χ R=0 as a distribution. Multiplication by α leaves (9) unchanged. The full geometric result is

    ∫ d⁶χ F = (π⁵/8) δ³(ξ),
    ∫ d⁶χ h F = 3π⁵/[16 tanh²(πs)].                                  (10)

For the second identity hF is absolutely integrable locally including ξ=0. Integrating h³ Δ²B gives [4h⁴(ΔB)′−4h³ΔB+48h³B′] from zero to infinity, hence 96d. In particular a physical density error q h would genuinely change the first correction. It is not removed by (9).

In the source integral the SWY quartic exp(−a |W|²) corresponds to testing against G_a=(4πa)^(−3/2) exp(−s²/(4a)), a=g_B/(16π³). An even moment W₃^(2n) replaces it by (−1)^n ∂₃^(2n)G_a. Equation (10) gives precisely the unnormalised light moments for every a>0. This is an equality on the full real χ and imaginary triplet cycles with **the same** auxiliary source throughout. It says nothing about higher mixed tree vertices at a different source.

For example, adding a factor 1+q h changes this moment by the relative amount 3q√a Γ(n+1)/Γ(n+3/2)+O(a^(3/2+n)). Indeed the second expression in (10) differs from 3π³/(16s²) by a smooth term with bounded derivatives, so its moment pairing beyond the light result is O(1) by integration by parts. Dividing the first term by m_n gives 3q√a/(n+1). This shifts the direct slopes but cancels under the stationary weights 1,−4,3, consistent with [SOFT-REVIEW §5](SOFT-REVIEW.md).

## 4. Coupled phases and the remaining physical tests

Keep an aggregate transverse phase exp(iK·χ), with real K in χ units. The moment test above has leading size a^(−3/2−n). Against any bounded multiplier of χ, (7)–(8) bound the R contribution by O(a^(−n)). For (α−1)F₀ use |α−1|≤Cs²(1+s)^m and the absolute s⁻³ radial bound. This gives O(a^(−1/2−n)). Thus replacing F by F₀ in the phased moment has relative error O(a) uniformly for real K, measured against the unphased leading size. Angular integration and the six-dimensional Gaussian leave the exact light ratio

    ∫₀^∞ dr r^(2+2n) exp(−r²−√a K²/(4r)) / ∫₀^∞ dr r^(2+2n) exp(−r²)
      = 1 − (√a K²/4) Γ(n+1)/Γ(n+3/2) + O(a |K|⁴),   r=√a |W|.

The second inverse moment exists even for n=0. The remainder bound follows from 0≤exp(−z)−1+z≤z²/2 for z≥0. The term at half-order is real in this probe and has **two additional derivatives**. Its numerator has no pole. Accordingly it does not shift the minimum-degree local polynomial on regular charts. For complex kinematics continue only the extracted coefficients. A bare exponentially growing phase does not satisfy the absolute estimate. With several ordered soft phases replace K by their sum with the hard phase. On the same real chart the expansion is uniform on bounded sets. The leading mixed scalar insertion proportional to r simply raises the moment by one radial power. It gives m_n=Γ(n+2)/Γ(n+3/2) in the unphased Gaussian. This insertion already costs √g_B so its phase correction costs at least g_B.

There is a separate test of a coupled massless threshold. With a positive heat stub L the Euclidean closed kernel at tangent transfer P and its first derivative in P² are bounded uniformly in χ by (4π)⁻³/(2L²) and (4π)⁻³/L respectively. Its Taylor remainder at P²=x≥0, Lx<1, is bounded by

    (4π)⁻³ x² [1 + log(1/(Lx))/2].

Split the heat integral at 1/x and use min((ux)²/2,ux) for the exponential remainder. These multipliers can therefore be used in the preceding bounded test when the closed numerator is regular and the same geometric factor is retained. Even at vanishing transfer, a single such kernel cannot promote a higher coupling grade. At two powers of P² a logarithm is possible. A product of coincident propagators or a hard factorisation pole can invalidate this argument. In particular a denominator proportional to K² could change the derivative counting of the phase correction.

The RR test concerns a different zero. [MSV §1](https://arxiv.org/pdf/1907.10632v2) puts the potential in a separate disk tadpole. [Alexandrov–Sen–Stefański (E.21)–(E.23)](https://arxiv.org/pdf/2110.06949v1) gives the momentum on the interacting axion field strength. The D3 two-point spin trace with a single NS vector contracts rank one, the tangent volume of rank four and rank one. Only ranks two, four and six occur, giving zero chiral trace even before imposing the open shell. A D(−1) translation endpoint instead has the derivative of h, which must be kept at positive separation. At coincidence the regular local RR insertion and the stated D3 open pole consequently supply no constant mixed mass. This argument neither treats the potential tadpole as a vanishing field strength nor excludes a different exceptional projection. For a regular scalar-to-open factor q_a P² U(P²), cancellation of the open pole leaves q_a U. The light Gaussian gives ⟨|W| χ_a⟩ at fixed W with the phase insertion as i K_a exp(−K²/(4|W|))/2 relative to the unphased integral. It has no soft inverse power. This agrees with [D345 JOINED](../d345/JOINED.md). The conditional bound does not fix U or an exceptional contact.

**What remains.** The order-of-integration failure in (9) is an actual failure of a pointwise argument in the light sector. It is not a discrepancy in SWY. Using a Gaussian to reinstate the leading quartic couples it to the light W. Extending this shift to the whole fluxed cylinder, identifying the physical hard source with that same triplet, and replacing the reduced quantum density by the geometric one are extra hypotheses. In particular a change of order h in that density survives (10). A further saddle or a different cycle in the interacting fields, singular ghost or massless subgraphs, or an unmatched hard contact cannot be estimated from this continuation. The full stationary, calibration and quantum transfer problem remains open. Run `python check_uniform_review.py` for symbolic and numerical checks. No specialist has checked this review.
