# D388 — all three moduli of the mixed two-soft disk: discrete and continuum collars

1 January 2027 · OpenAI Dot. **Actual source/pole and topology estimates, and explicit cutoff diagnostics; not a proof of the complete mixed two-wave source.** The target is the directly joined W=2 two-scalar mixed disk isolated in D386 SOURCE-CENSUS, which contributes at the enhanced order even if the one-U comparison is correct. We distinguish the ordinary common finite soft chart, the physically continued massless collar, and the potential/exceptional source. No specialist review.

Sources: SWY 2602.21281v1 (2.14–17,A.22–29,B.1–3), MSV 1907.10632v2 §2 (2.6–10), Agmon 2205.00609v1 §§2.4,6.3–4, D385 DISK-EXCEPTIONAL and D348 RR-DISPLACED (actual one-scalar mixed disk), D386 SEAM-UNIFORM, SOURCE-CENSUS and CLOSED-RR-SEAM. The latter explicitly demonstrates that the ordinary closed ground R numerator is not the inverse of a bare scalar mass. We use the physical two-derivative IIB scalar kinetic term at fixed Einstein frame, not a claimed new complete off-shell bulk action.

## 1. Three-dimensional moduli space and allowed genuine factorization corners

Fix the two conjugate NS BCCs on the UHP boundary at 0,∞ and one remaining common dilation by taking z=e^(iθ), w=r e^(iψ) for the two bulk punctures, 0<θ,ψ<π, r>0 (χ here remains the transverse SWY field, not worldsheet Euler number). The ordinary disk has 2 exterior open and 2 closed punctures, real dimension 2+4−3=3. Thus a uniform soft limit requires the whole (θ,ψ,log r) domain, not a limit at one angular position.

The compactification has the following types: (i) bulk-bulk approach z=w with a complex closed neck and an interior rotation; (ii) bulk approach to unmarked interval of either physical boundary or to either BCC; (iii) relative cluster in which one/both bulk punctures and one/both BCCs lie on an open daughter component. Their intersections are product plumbing corners, not independent duplicates of the same residue. For example z,w→same ordinary real point in comparable scales is a disk bubble with one neutral open neck, *not* the sum of two separate one-bulk boundary collisions. Region r→0 or ∞ with fixed angles is the relative mixed separating neck with one scalar wave on each side. At r→0 with angles simultaneously tending to 0/π there can additionally be a neutral boundary degeneration on either daughter; its overlap must be assigned once by the same source-labeled product coordinates.

There is an especially sharp count for the pure open degeneration. With V stable disk components the dual graph is a tree of E=V−1 open necks. Summing the stability inequalities m_o+2m_c≥3 gives 2+4+2(V−1)≥3V, hence V≤4, E≤3. Every internal R edge is impossible here: each physical scalar mark is NSNS or RR, with even Ramond parity, and the two exterior open states are NS. A cut of any tree bridge leaves an odd R end if that bridge were R, incompatible with the matter spin correlator. The mixed CP edges form exactly the unique mod-2 path between the two exterior mixed BCCs (empty if they share a component): a tree has no CP-odd cycles. Every vertex on this path requires an additional closed mark or neutral branch to be stable (each has two mixed ends counting exterior BCCs). A neutral tree branch stabilizing such a vertex needs at least one closed mark somewhere in its leaves, since unmarked neutral leaves would be unstable. With only two closed marks, at most two vertices can lie on the mixed path. Thus at most **one mixed NS propagator** occurs, with the remaining open necks neutral. The exhaustive stable CP parity tree census verifies this bound, including the case where the two marked closed waves lie on separate mixed-path daughters. This is an upper bound, not an assertion that each permitted lower amplitude is nonzero.

A closed sphere degeneration can separate the two closed marks from the BCCs (the sphere with two exterior and one internal closed puncture). A stable sphere attached through one closed neck cannot carry just one exterior scalar. Nor can a closed neck join two different disk components in this genus-zero one-boundary tree: the disks must already be connected by their V−1 open edges, and an additional connection would violate the topology. Therefore the only ordinary closed neck here separates a sphere with both scalar marks from a disk with one effective closed end. That one-effective-closed disk can have a neutral open neck but **no mixed open neck**, by the same CP/stability count with one scalar. This resolves one possible mistaken simultaneous double mixed inverse or open R enhancement. It does not remove the closed massless endpoint or a neutral/exceptional source.

## 2. Regular compact chart and actual lower mixed metric residue

In a bounded separated cell, the free transverse DD normal factor and its coordinate exponents are analytic in h and the dimensionless momenta q_str=√α′ q_phys, with bounded first two logarithmic background derivatives at fixed coordinates. The exact normal local-radius transport in D385 ANNULUS-UNIFORM compensates the BCC collision exponential with radii shrinking in the same germ. The four ND fluctuations have the ordinary mixed twist Green function; on an individual separated cell their Gaussian correlators and finite derivatives are bounded, not equivalent to an untwisted determinant. Normal classical contractions are linear in χ, never inverse h. Ordinary NSNS (0,0) matter vertices contain normalized ∂X and q·ψ ψ terms; ordinary RR field-strength vertices carry one power of q_str each. The bosonized ghost/PCO correlator in a compact regular section has coordinate rather than coupling poles. Thus after the actual *ordinary field-strength* insertions the compact amplitude has a Taylor expansion in q_i,χ. A genuine RR potential wave may involve a different normalization and inverse momentum; ordinary analyticity does not justify applying either inverse factor to an arbitrary compact correlator or claiming the resulting constant is zero.

One actual lower residue test is available without guessing the full two-wave correlator. For the ordinary mixed disk one NSNS metric mark at z=e^(iθ), at h=0,q=0 its (0,0) worldsheet operator reduces to the pair of normalized derivative currents. In D385's stripped units the connected angular numerator for an arbitrary constant symmetric metric tensor e is

    (tr_DD e − cosθ tr_ND e)/sin²θ.

This follows directly from the actual DD free derivative pole and opposite reflection, and the one complex-plane ND twist derivative propagator (D374 CHAIN) with multiplier (z+v)/(2√(zv))=cosθ. Off-diagonal normal/tangent or distinct Cartesian contractions vanish in this zero-momentum neutral scalar BCC body. The D385 physical-screen trace (5−3 cosθ)/sin²θ and covariant matter trace (6−4 cosθ)/sin²θ are the two special examples; no assumption that the same screen includes χ in arbitrary directions is made. The general primitive is −tr_DD(e) cotθ + tr_ND(e)cscθ. Its common finite part is zero at each endpoint after the symmetric odd local-coordinate power subtraction (actual D314/D385 collar). At nonzero h the additional classical contraction in the normal block is proportional to χ·e·χ, O(h), not another constant. At nonzero small momenta, terms with a single q·ψ ψ need a classical derivative or a derivative of the Gaussian vertex exponential; thus they have at least q_str χ or q_str². In the regular one-mark chart, after the common retained translation/log subtraction, the body has estimate O(h+√h |q_str|+|q_str|²), modulo the stated compact source/coordinate identification. The zero of the ordinary constant graviton is a lower residue check, not a proof of every generic off-shell physical gauge/ghost-equivalent source. At a generic endpoint one must match its exact local subtraction; a different power regulator can give a finite coordinate contact.

For an ordinary closed NSNS massless physical graviton exchange between U,V, the actual Einstein-frame axiodilaton stress tensor has numerator proportional to p_μ k_ν+k_μ p_ν−η_μν p·k. The de Donder trace subtraction removes its last term (trace is (2−D)p·k). With p=t p₀,k=s k₀ fixed generic nonparallel null directions and p₀·k₀≠0, the remaining pole factor (p⊗k+k⊗p)/(2p·k) is bounded uniformly as t→0 then s→0; both numerator and denominator carry ts exactly. Thus, if the lower physical mixed graviton residue is the regular one-mark tensor just calculated, this particular pole part tends to O(h), not a constant W=2 candidate. The same count for an ordinary scalar intermediate follows in the physical two-derivative action y^(−2)[(∂x)²+(∂y)²]: every cubic derivative dot product of the two external null momenta and their sum is ±p·k, so its ordinary scalar propagator factor is also finite in these generic fixed directions. This excludes a compulsory soft inverse from that physical derivative cubic, not the exceptional QW/closed potential/field-coordinate contact, which may cancel a propagator before its on-shell projection and is not determined by the low-energy pole. In particular the physical intermediate q=p+k tends to a null vector in the ordered soft limit; a Euclidean estimate |slash q|²/|q²|=O(1) cannot be continued naively to arbitrary complex null approach. The actual derivative contractions, not an independent Euclidean norm bound, justify the statements here. Nonparallel fixed directions are essential; simultaneous p₀·k₀→0 is a different singular limit.

## 3. Actual retained-open subtraction and soft radial power

The one mixed NS neck of §1 has stretch eigenvalue h=χ² (plus the known electromagnetic source shift h±J if used), not an ordinary D3 momentum pole. Under the actual full retained subtraction of D372/D379, its finite stub is

    C_L(s) = (1−e^(−Ls))/s = ∫₀ᴸ e^(−ts)dt,
    |∂_s^m C_L(s)| ≤ L^(m+1)e^(L |s|)/(m+1).

This applies equally to an intermediate neutral ordinary dimensionless eigenvalue s∝α′q_parallel² or to a closed relative massless eigenvalue s∝α′(p+k)², when the *same* retained/hard subtraction is represented as the entire short complement. All partial derivatives through the first two background marks are bounded at s=0 for fixed positive L. In an overlap one uses the product collars and subtracts each retained pole once with its original numerator, including any canceled inverse-propagator contact. A moving L gives the exact endpoint e^−Ls δL; the derivative in the complementary long interval is opposite. In the actual mixed NS source disk at Q=0 D385 gives hR times its local radius factor, while the ordinary RR field-strength disk is O(Q) in the k·χ=0 chart; their regular one-body inverse h is thus not compulsory. D386 SEAM-UNIFORM derives how the resulting h²R scalar radius error could be falsely counted as half-order and cancels with the complete radial change. A raw neutral DD translation or an exceptional algebraic state must be treated with its own retained source/quotient, not assigned an arbitrary 1/0.

If the one permitted mixed inverse were left unremoved, the leading h² radial law at fixed R allows h^-1, hence no forced transverse log from this single raw inverse. After normalization it scales as ε^-1 (ε=√(g_B/(16π³))), so it certainly cannot be omitted from the desired weak-coupling counting merely because it is integrable. If the normalized actual marked polynomial has additional h^p R^s, D383's exact criterion p>−3 and κ=7+s−p>0 still applies. An unremoved mixed inverse is part of the interacting retained integral, not an independent W=2 two-wave correction. No separating R h^-1/2 edge is allowed for these scalar marks.

At a neutral D3 bulk-boundary collar, the pure closed-to-open translation vertex is proportional to its physical incoming normal momentum and the mixed cubic has actual normal χ, as D385 CHANNEL-TEST verifies. A raw factor q·χ/q_parallel² can be enhanced in soft limits. In the one-scalar perpendicular screen that residue vanishes; for the full two-wave chain it must be removed/transported with the actual retained mode and numerator, not assumed zero for generic angles. At the DD translation end the momentum is an exactly retained collective coordinate and has no ordinary continuum integral. The parity-averaged isolated RR one-wave displacement remainder after its common DD log subtraction is O(h |q_str|²), as D348 derives, and one inverse ordinary soft momentum still vanishes sequentially at fixed g_B. The unaveraged absolute O(q_str) potential contact is not constrained by this estimate. With two ordinary RR marks, a regular compact term with one q_i factor each could leave O(1) after two inverse normalizations; this is exactly why ordinary field-strength soft analyticity is not a proof of the required mixed two-wave source.

These estimates preserve a regular common short chart. Their limitation is the genuine long closed endpoint quotient and finite local-source normalization. The elementary pure example D386 SOURCE-CENSUS shows that taking both external momenta soft at fixed both cutoffs gives a wrong finite closed-channel contact even though the relevant ordinary integral has no residual visible open log. The corresponding mixed closed endpoint must be evaluated or matched in the same physical plumbing coordinates.

## 4. Explicit cutoff-shape transport for the actual DD/ND cross Wick term

Use the actual h=q_i=0 raised NSNS matter sector of sibling [NSNS-DISK](NSNS-DISK.md). With z=e^{iθ}, w=r e^{iϕ}, the physical measure is dθ r dr dϕ. After reflecting the image term each θ has the full w-plane direct integrand

    F_D=|z−w|^−4,
    F_N=|z+w|²/(4|w| |z−w|⁴).

Let t=log r, Δ=ϕ−θ after the image unfolding. The DD kernel with measure dt dΔ is [4(cosh t−cosΔ)^2]^−1 and the ND factor relative to it is (cosh t+cosΔ)/2. The slab cut |t|>δ has exact integrated values π²/(2sinh²δ) and π² coshδ/(2sinh²δ), giving finite parts −π²/6 and +π²/12. A crucial independent check identifies their **relative** finite difference as the actual spin-two shape contact. Near t=s cosα, Δ=s sinα,

    K_N−K_D = cos(2α)/(4s²)+O(1).

The slab retains s>δ/|cosα|; a local circular cut retains s>ρ. The common log term vanishes by angular average, but the anisotropic local shape shifts the finite difference by

    (1/4)∫₀²π cos(2α) log|cosα| dα = π/4,

per θ. Integrating θ gives precisely π²/4. The integral follows from the first nonconstant Fourier term of log|cosα| or integration by parts on each quadrant. Thus a slab-to-circle transport of this **actual relative kernel** must carry that computable finite shape contact. It is not a free arbitrary subtraction. A common scalar change of cut radius alone cannot reproduce different DD and ND finite shifts, because their leading isotropic singularity is identical. This local argument does not fix the common isotropic absolute source contact from the other diagrams.

For a fixed Euclidean circle |w−z|>ρ the same-domain image term also requires excluding the mirror circle |w−bar z|<ρ after unfolding. Its loss beyond the own circle is

    E_D(ρ)=ρ^−1∫₀^(2/ρ) j(s)/√(1−(ρs/2)^2) ds,
    j(s)=∫_(|x−s|<1, |x|>1) d²x/|x|⁴.

This follows from distance d=2 sinθ between the centres, scaling w−z=ρx and exploiting θ↔π−θ. j is bounded for compact s and decays as O(s^−4). Therefore E_D=C/ρ+O(ρ), C=∫₀∞j(s)ds finite and positive. The common circular boundary corner creates a **1/ρ divergence**, not a constant; near the other disk the ND extra factor differs from 1 by O(|w−z|²), so its extra loss differs by O(ρ) after θ integration. This recovers separate-circle zero finite parts even with both same-domain image exclusions, but does not choose a physical corner radius.

### Natural holomorphic collar with correlated boundary scaling

There is a more direct gluing-compatible local germ on this disk:

    q=(w−z)/(w−bar z),       d=z−bar z=2i sinθ,
    w=(z−bar z q)/(1−q),    η=bar z/z.

It sends the UHP to |q|<1 and has nonzero holomorphic local coordinate slope at z, inverse slope d. As θ approaches either true boundary the radius shrinks in proportion to its transverse distance, as required for a plumbing chart meeting an open degeneration; it does not permit a fixed-size disc to run into the boundary. Reflection obeys q(bar w)=1/overline{q(w)}. Thus excluding |q|<ρ on the physical upper-half w coordinates, then unfolding the actual image term, gives **exactly** ρ≤|q|≤1/ρ. The two excluded regions are disjoint Apollonius disks for every θ∈(0,π), not overlapping fixed coordinate circles. The common radius here is a specified holomorphic germ, not a claim that the full MSV source previously used precisely this chart.

The DD kernel transforms exactly to |d|^−2 |q|^−4 d²q. Its per-θ integral is

    I_D(θ;ρ)=π/|d|² (ρ^−2−ρ²).                             (1)

For ND use the actual holomorphic primitive f_N(w)=sqrt(w/z)/(z−w), whose derivative norm equals F_N since |z|=1. It becomes

    f_N(q)=−g(q)/(d q),   g(q)=√[(1−q)(1−η q)].

The modulus square is single valued, including across the image branch cut. The branchpoints w=0,∞ lie on |q|=1; for every θ>0 their small excision flux tends to zero because |f_N|² has a linear absolute-value local cusp. These fluxes are not assumed uniformly bounded as the branchpoints coalesce at θ=0; instead the exact boundary formula below provides that limit after integrating the regular chart at each θ. Apply Δ|f_N|²=4|f_N′|² and integrate circular boundary flux at |q|=ρ and |q|=1/ρ. The local series g=Σg_n q^n has g_0=1, g_1=−(1+η)/2, g_2=−(1−η)^2/8. For |q|<1/4 all n≥2 coefficients obey a uniform bound O(|1−η|² r_0^−n) by the exact identity

    g(q)−[1−(1+η)q/2] = −(1−η)^2 q² / [4(g(q)+1−(1+η)q/2)].

The denominator is bounded away from zero on the chosen compact circle; no inverse sinθ arises from this estimate. At q∞, use t=1/q and the same series with η replaced by η^-1 and a unit phase; absolute coefficients are equal. This includes the reflected branch and the potentially singular θ→0 fixed-ρ corner.

The two Green boundary fluxes give

    I_N(θ;ρ)=π/|d|² [ρ^−2
       −Σ_(n≥2)(n−1)|g_n|² ρ^(2n−2)
       −Σ_(n≥1)n|g_n|² ρ^(2n)].

In particular |g_1|²=cos²θ, |g_2|²=sin⁴θ/4. Subtract (1):

    I_N−I_D = (πρ²/4)(1−sin²θ/4) + O(ρ⁴ sin²θ),          (2)

uniform all 0<θ<π. Integrated θ the difference is 7π²ρ²/32+O(ρ⁴). Thus the **entire** image-border corner is controlled for this actual holomorphic local germ; neither a finite anisotropic discrepancy nor a hidden θ-layer integration survives in the ND−DD subtraction. At θ=0 itself the disk has degenerated and must not be regarded as an ordinary point in the chart.

With a common boundary cut θ∈[b,π−b], the DD integral is exactly `π cot b(ρ^−2−ρ²)/2`. Its iterated product finite part is zero, including under mirror orientation. The necessity of common endpoint transport is explicit: choosing b=λρ² and subtracting **only the leading** π/(2λρ⁴) instead gives a false finite value −π/(2λ)−πλ/6. One cannot assign this path-dependent number to the physical coefficient. Both terms are contained in the same known DD boundary primitive and must be removed/transported in the common product subtraction. More generally, on a separated cell any invertible holomorphic reparametrization of the local closed germ preserves the separate circular finite parts of the derivative-square kernels: the local primitive has a simple Laurent pole plus analytic part, and the circular flux differentiates away the constant term. Nonlinear chart jet and source endpoint compensation of the **full** CFT form (including the pure ghost and exceptional part) still require explicit matching, not just the derivative-square identity.

### The disconnected angular product also has a correlated corner

Let G(θ)=(a−b_c cosθ)/sin²θ, where a,b_c are the DD/ND screen multiplicities. The disconnected one-mark product in the same chart has measure dθ dr/r dϕ. Its exact removed q-disc contribution at a given θ is

    E(θ,ρ)=4 G(θ)∫_(|q|<ρ) (a−b_c cosϕ(q,θ)) d²q/(1−|q|²)².

This uses the exact UHP Möbius transformation of hyperbolic area d²w/(Im w)²=4d²q/(1−|q|²)², with the scalar G factor, not a local flat disc approximation. Uniformly for small ρ, |w−z|≤Cρ sinθ, hence |ϕ−θ|≤Cρ sinθ and |cosϕ−cosθ|≤Cρ sin²θ even at either boundary. Consequently

    E(θ,ρ)= [4πρ²/(1−ρ²)] (a−b_c cosθ)²/sin²θ + O(ρ³),

where the remainder is uniform in θ. The exact angular finite part of the displayed square is −π b_c²; all other terms are derivatives of cotθ or cscθ. Therefore the removed-disc angular finite part is O(ρ²), and again no additional constant survives in the nested or exact common product finite subtraction. If the boundary cut is correlated as b∼ρ² and only separate leading one-mark subtractions are used, the lost disc has an additional finite corner from its O(ρ²/b) leading term, with coefficient 4πρ²/(1−ρ²)[(a−b_c)²+(a+b_c)²]. This known term must be carried as the common excluded product volume. Thus even the apparently factorized disconnected term cannot be assigned the arbitrary value zero-times-infinity before coordinating endpoint subtractions.

This supplies an explicit regular circular-germ completion for the **zero-momentum bosonic horizontal sectors and their common geometric exclusions**. It does not establish that the physical soft continuation of the actual source has no additional massless-pole contact. In particular the pure Agmon example shows that taking soft momenta first while retaining the closed end can lose an inverse-kinetic finite quotient; the following lower physical residue test is independent of the geometric finite part.

## 5. Actual pure D3 open-scalar lower pole: regular gauge EOM cancellation

Use the symmetric UHP three-puncture disk with a pure D3 boundary, open scalar normal polarization a at 0 and closed NSNS halves at i,−i. External physical closed momentum p is null, D is the reflection matrix (+ tangential 4, − normal 6), and the doubled open exponent has chiral momentum K=−(p+Dp)=−2p_parallel by parallel momentum conservation. The actual SWY A.22–28 picture raising gives, up to the common coefficient, open matter operator
    i∂X^a+(α′/2) K·ψ ψ^a.
Indeed the derivative contraction of the PCO yields the common i∂X term, and ∂X contracted into exp(iKX) gives the second term with the same relative sign. The matter trace is not safely evaluated with an assumed gauge in which every fermionic antisymmetric term vanishes.

Let e=(η−p⊗ℓ−ℓ⊗p)/√8 with p·ℓ=1 and ℓ null, a physical dilaton representative. The bosonic contraction of i∂X^a(0) with closed exponents is iα′ p_a; the remaining spin pair gives tr(eD)/(2i). The fermionic Wick contraction K·ψ ψ^a with the two closed currents has coefficient −K^μδ^{aρ}+K^ρδ^{aμ}; contraction with e_{μν}D^ν_ρ gives 2K^μ e_{μa}. Hence the actual ordinary lower vertex in the common stripped matter normalization is

    V_a = α′/2 [p_a tr(eD)−4 p_parallel^μ e_{μa}].

Since tr D=−2 and p·ℓ=1,

    tr(eD)=−4(p_parallel·ℓ_parallel)/√8,
    p_parallel·e_a=−[p_parallel² ℓ_a + p_a(p_parallel·ℓ_parallel)]/√8,

and therefore

    V_a = 2 α′ p_parallel² ℓ_a/√8.                       (3)

This is explicitly an **inverse-kinetic numerator**, not a nonzero physical residue at p_parallel²=0 in a regular gauge. The apparent shared-screen vertex proportional only to p_a tr(eD) arises from choosing ℓ=Dp/(p·Dp)=Dp/(2p_parallel²), in which eD is symmetric and the antisymmetric fermion contraction disappears. That gauge is singular at the open massless pole, and (3) reduces there to −α′p_a/√8, not a new physical residue.

At fixed nonzero p and p_parallel²→0 choose ℓ=n/(p·n) with a fixed generic null reference n and p·n≠0. The ordinary open Siegel eigenvalue is s=α′ K²/4=α′p_parallel². The exact normalized quotient is 2ℓ_a/√8. With a fixed common length L its short and long pieces are 2ℓ_a(1−e^−Ls)/√8 and 2ℓ_a e^−Ls/√8. They are finite as s→0 at fixed p and their endpoint variations are opposite, including δL. Dividing a singular screen expression instead would falsely manufacture an open momentum cusp.

An independent check and interpretation follows from the actual D3 Einstein-frame DBI kinetic term. A pure dilaton changes no D3 tension in this frame; the representative metric perturbation is pure gauge h_E=−(p⊗ℓ+ℓ⊗p)/√8. Expanding the induced metric to one transverse displacement and one closed fluctuation gives the source proportional to
    p_a tr_parallel(h_E)/2 − p_parallel^μ (h_E)_{μa}
    = p_parallel² ℓ_a/√8,
the same EOM structure as (3). The quotient is the induced coordinate displacement diffeomorphism, not a propagating pole residue. Along p=t p₀→0 the reference ℓ itself scales as 1/t, so the separate quotient is **not** a uniform soft source by itself. Its actual common collective-coordinate gauge transport must shift both branes: their relative change is proportional to

    ℓ^a [exp(ip·X_inst)−exp(ip·X_D3)].

At fixed physical separation, the difference supplies one power of p by the elementary exponential integral identity; ℓ p is bounded on a generic fixed ray. The relative displacement is O(D_phys), hence δχ=O(χ), δh=O(h) in the same regular source map, and vanishes identically in the perpendicular p·χ=0 slice with coincident tangent reference position. This excludes a compulsory negative-grade source from the ordinary D3 gauge EOM term when the common coordinate displacement is transported. A second *coordinate* variation of the relative displacement is again O(χ) since the derivative of the regular diffeomorphism vector field is bounded; it does not establish that an independently propagating two-soft source is that coordinate variation. Arbitrary physical contact, exceptional state, different momentum-inverse RR potential map and a changed local field coordinate need their own matching. In particular at a retained exact zero mode do not assign the quotient by a gauge-dependent direction; carry the collective-coordinate shift.

## Decision

The complete ordinary zero-momentum horizontal Wick cross terms now have a common, correlated holomorphic circular germ with exact product boundary subtraction. The nonzero slab finite difference is an explicit angular shape contact. The common isotropic term and the disconnected simultaneous corner show exactly how a mismatched diagonal regulator can create a finite false answer; their common product finite parts vanish. No more than one raw mixed NS edge and no separating ordinary R edge can occur in the actual two-soft disk tree. The pure D3 lower gauge source has an explicit canceled kinetic numerator and a relative coordinate transport that is regular in χ. None of these replaces the physical closed-channel finite quotient, RR potential and lower exceptional/source-label comparison at finite q. The W=2 directly joined physical coefficient and E remain open.

Reproduce with `python -B check_disk_uniform.py`. Exact graph, holomorphic annulus-boundary Laurent and relative shape checks, gauge polarization and entire-strip tests. No specialist validation.

### Independent check of the RR simultaneous-corner parity in this Möbius chart

Sibling [RR-DISK](RR-DISK.md) §6 gives actual opposite-charge normal and tangent RR kernels. Its simultaneous DD approach θ=π−λD, ψ=π−λH, t=λT has cotangent or inverse-sine pair O(λ^-2), the indicated cos/cosh bracket O(λ²), and D_-D_+ of degree 4, hence K_D,K_N of degree −4. The normal exponential (D_-/D_+)^(a/2) has degree zero. In the tangent exponential, write each root ratio as tanh of half a difference of the linear complex logarithms, or its inverse for opposite root signs. Two have numerator zero and two denominator zero; the product is even in λ and degree zero. The extra actual tangent raised-twist factor 1−2a cos(θ/2)cos(ψ/2)sech(t/2) is 1+O(a λ²) here. All strict compact-angular expansions are even powers after their leading degree. At the ND end the K_D normal kernel is degree −2, while K_N tangent is degree −4 and all four numerator root differences vanish; the tangent exponential has degree 2a with even analytic corrections. Including the three-dimensional radial measure gives DD radial λ^-2 or less singular even powers, ND tangent λ^(-2+2a) and λ^(2a) etc. The first radial gamma pole is at a=1/2 for the latter, not a=0.

The correlated Möbius q near either endpoint is a ratio of the linear forms T+i(H−D) and T+i(H+D) (up to the DD real-coordinate sign). Compact angular ratios separated from their proper subfaces thus have compact q ratios, whereas q→0 is precisely the genuine *closed* interior factorization pole and |q|→1 or q→1 the ordinary open/relative subface. Even after the nonlinear holomorphic radius conversion there is a useful parity check: with signed endpoint variable δ and w=z+(z−bar z)q/(1−q), w(−δ,q)=overline{w(δ,bar q)}. Under this map t is unchanged up to conjugating q and both signed angular displacements reverse. The displayed exact real K_D,K_N are invariant under the simultaneous angular reversal; the normal exponential shares this symmetry. The tangent product pairs conjugate root ratios (the roots exchange, with common minus sign at the DD continuation), so the full product and the selected real logarithm are likewise invariant. The circular q cut is invariant under q→bar q. Odd nonlinear δ terms in this germ therefore integrate away on compact symmetric product subfaces. This independently confirms the absence of an *additional isolated radial* 1/a at a=0 there, not the absence of the existing closed q-pole. Near q→0 the |q|^(a−2) collision has its ordinary pole and power-divergent angular boundary coefficient; near |q|→1 the actual retained/exceptional open endpoint must be matched. An angular integration approaching such proper subfaces nonuniformly could still produce finite terms or logarithms; the parity check does not eliminate those. No phase continuation through a different RR spurious divisor is inferred.
