# D388 — same-ray mixed translation: actual B/A apparent pole and common diffeomorphism test

1 January 2027 · OpenAI Dot. **Exact lower ordinary RR derivative, common-coordinate gauge test and a uniform bound in the regular source class.** This does not identify the full physical RR potential/exceptional source with the ordinary finite-momentum field strength. No specialist review. Addresses the remaining same-ray cross issue in CROSS-DISK, using the actual D348 RR-DISPLACED, D385 DISK-EXCEPTIONAL, D386 SEAM-UNIFORM and D388 DISK-UNIFORM regular-gauge D3 inverse-kinetic numerator.

## 1. The apparent pole is a finite *gauge conversion*, not a retained physical residue

Let n be a unit D3 tangent axis, d a unit common normal DD axis, mutually orthogonal. Use complex null rays

    p=A(n+i d),    k=B(n−i d),    p·k=2AB.

The physical dilaton mutual screen uses `ℓ_p=k/(p·k)=Dp/(p·Dp)=(n−id)/(2A)` where D is D3 reflection. For any regular physical reference ℓ with p·ℓ=1, the actual pure D3 scalar/open lower vertex in DISK-UNIFORM is `V_a=2 α′ p_parallel² ℓ_a/√8`, including the essential open fermion term. Dividing by its ordinary NS open eigenvalue s=α′p_parallel² gives exactly the finite gauge coordinate conversion `2ℓ_a/√8`; its short and long pieces are the same coefficient multiplied by (1−e^−Ls) and e^−Ls. Both carry their actual endpoint derivatives. At fixed nonzero p and regular reference this is not a physical massless pole. Along the chosen radial ray ℓ_p∝1/A; an isolated D3 transverse conversion multiplying a derivative O(B) can then give an apparent B/A in the ordered soft limit A→0 first. This is why a compact or radial simultaneous argument would not suffice.

The full vector ℓ_p nevertheless satisfies (k·ℓ_p=0) identically. Its normal contribution is k_D·ℓ_{p,D}=−B/(2A) and its tangent contribution +B/(2A). The former cannot be taken as the variation of the whole pure D(-1) wave phase, which depends on both tangent and normal position. The D3 tangent diffeomorphism is a worldvolume/source-position reparametrisation; it must be carried when expressing the same physical mixed configuration.

## 2. Exact lower RR mixed-pair displacement derivative and cutoff dependence

Use D348 RR-DISPLACED (1) with q=k the ordinary closed RR **field strength**, D_phys=X_inst−X_3 normal separation, h=D_phys²/(4π²α′), ζ=k·D_phys, Q=α′ k_D², E_Q(θ)=sin(θ/2)^−Q. The mixed response per unscaled WbarW, relative to the calibrated pure RR disk, is

    F(D,Q)=Z_h/(8 C_D) [π Q I(Q,ζ) − i ζ T(Q,ζ)],
    I=∫₀^π E_Q(θ)e^(iζθ/π)dθ,
    T=FP∫₀^π E_Q(θ)e^(iζθ/π)tan(θ/2)dθ.                   (1)

Here C_D=π³/g_B, Z_h is the common open external coordinate scale factor, and the finite part T is taken by the exact D348 retained DD translation logarithm subtraction in the stated angular chart. The logarithm coefficient in the full F before subtraction is

    R_trans(D,Q)=−i ζ e^(iζ) Z_h/(4 C_D).

At D=0 the residue is zero, but its normal derivative is −i k_a/(4C_D), **not zero**. The source-labelled retained projector must therefore be differentiated with the lower amplitude; discarding the pole at coincidence before differentiating it loses a finite source/chart term.

At ζ=0 let M(Q)=∫₀^π θ E_Q(θ)dθ. In the angular cutoff δ=π−θ, subtract 2 log(1/δ) from T. Set u=sin²(θ/2). Then E_Q tan(θ/2)dθ=u^(−Q/2)/(1−u) du and upper u=cos²(δ/2). The exact regular value is

    T(Q,0)=2 log 2−γ−ψ(1−Q/2).                             (2)

Indeed subtracting 1/(1−u) gives −γ−ψ(1−Q/2) and −log(1−u_upper)=2log(1/δ)+2log2+O(δ²). Thus from the actual D348 lower formula

    ∂_{D_a}F(0,Q)= i k_a/(8C_D) [Q M(Q)−T(Q,0)],
    Q→0: ∂_{D_a}F(0,0)=−i k_a log2/(4C_D) (angular chart).   (3)

If the same cutoff is described by a sewing radius δ=c q_strip+..., c>0, subtracting the q_strip logarithm instead changes T by −2log c and the derivative by +i k_a log c/(4C_D). This is precisely the common residue-derivative contact (−R_trans′ log c), not a freely specifiable new W² interaction. The symmetric finite difference from Q=0 in (2) is analytic O(Q) and zero at Q=0; it does not determine this absolute chart constant without matching the projector.

Equation (3) provides an explicit **countermodel to discarding the common translation/source transport**: insert just the D3 gauge conversion ℓ_{p,D} in this finite lower derivative while keeping the other brane and wave fixed. At D=0 the resulting term is proportional to B/A times log2 (or log(2/c) in the changed germ). Its value depends on the permitted local radius despite having the same lower ordinary field strength. No claim that this partial term is a physical amplitude. It identifies a concrete missing counterpart and why h=0 by itself is not a uniform excuse to omit it.

## 3. Common finite-wave displacement and phase: uniform relative bound

The actual worldvolume EOM numerator gives the D3 coordinate change with the same linearized target-space diffeomorphism as the Einstein-frame scalar metric representative. In a common gauge/source transport the D(-1) position carries that same diffeomorphism. Write its vector field, absorbing a fixed common normalization, as ξ_p(X)=ℓ_p exp(i p·X). The relative variation is

    δD^a = ℓ_p^a [exp(i p·X_inst)−exp(i p·X_3)].

Strip the common tangent position phase, and in the normal slice use dimensionless r=D_phys/√α′=2πχ, A_s=√α′ A, B_s=√α′ B. Then δr is proportional to a fixed vector ℓ_0 times (e^(i A_s v_+·r)−1)/A_s. The elementary integral identity

    (e^x−1)/x = ∫₀¹ e^(t x) dt

shows uniformly in A_s→0 that |δr|≤C |r| exp(C|A_s||r|). It is exactly zero at r=0 for finite A_s as well. Its odd part in r is O(|r|) and its even part is O(|A_s||r|²), times the same exponential envelope. No 1/A_s remains after the common relative displacement; this does not require exchanging the weak-coupling h→0 limit with an independently divergent D3 pole.

The **full** lower ordinary relative wave at fixed k has phase e^(ik X_inst)F(D,Q). Its coordinate variation is

    δ[e^(ik X_inst)F] =
       e^(ik X_inst)[ i k·ξ_p(X_inst) F +
               (ξ_p(X_inst)−ξ_p(X_3))·∂_D F].             (4)

For these same rays the first term vanishes exactly because k·ℓ_p=0, including the tangent position phase. The statement also has a direct finite-k ordinary field-strength check without ever dividing an RR vertex by momentum: the ordinary axion one-form is F_1=i k exp(ikX) times the common scalar polarization. It is closed, and its Lie derivative under the gauge diffeomorphism is Cartan's identity L_ξ F_1=d(i_ξ F_1). The contraction is i(k·ℓ_p) exp(i(p+k)X)=0 exactly; thus the finite field-strength polarization and wave-label transform together to zero in this mutual screen. If a different reference ℓ_p is used, the pure phase in (4) is canceled instead by the inverse pullback of the external source (whose finite field-strength variation is d(i_ξ F_1)); omitting its tangent or label transformation would leave a spurious gauge-phase term. This is a geometrical identity for the true finite ordinary one-form source under a **common** coordinate change, not an identification of the exceptional RR zero-momentum potential with that one-form. It is also only the phase/polarization of the single RR wave in this independent W² disk: a generic one of the four hard photon momenta K_i need not satisfy K_i·ℓ_p=0. The fixed D3/instanton background breaks normal translation, so no total normal momentum cancellation across the hard chain has been assumed. Hard photon vertex and relative-source-coordinate variations, including the changed spin/field frame and possible metric shear ∂ξ=O(1), must separately obey their common Ward identity; the result here is not a proof for all four hard factors.

### Bound including the leading relative-light integral

For Q in a compact complex neighbourhood with Re Q<1, the subtracted T in (1) can be explicitly written

    T(Q,ζ)=e^(iζ) T(Q,0) +
      ∫₀^π E_Q(θ)[e^(iζθ/π)−e^(iζ)]tan(θ/2)dθ.

The difference removes the endpoint pole because |e^(iζθ/π)−e^(iζ)|≤C|ζ|(π−θ)e^|ζ|. Its first and second ζ derivatives have the analogous bound with 1+|ζ|. I and its first two derivatives are bounded by C e^|ζ|. The D3 endpoint is integrable in this neighbourhood. This is a uniform analytic estimate of the **subtracted** actual lower part together with its chart constant, not the unremoved log. At each fixed h the common δ→0 limit and these derivatives commute; logarithmic chart variation adds exactly the residue contact shown above.

Use the actual fixed positive off-shell external stub factor Z_h=e^−Λh, Λ>0, in the regular chart (D385/D386 radius transport); (|ζ|≤C |B_s||r|). From (1) and the above analytic formulas,

    C_D|∇_r F| + C_D|∇²_r F|
       ≤ C |B_s| (1+|r|)^m exp(−Λ h + C |B_s||r|),

for small bounded |B_s|, with finite m and constants independent of A_s. This follows by direct differentiation of Z_h,Q I,ζT; the whole expression vanishes at B_s=0. The same statements hold on a coherent radius chart after its exact field-coordinate transport (D386); an unbounded arbitrary local germ would not satisfy this particular majorant. Combining with δr gives a uniform O(C_D^-1 |B_s|√h) bound near h=0, multiplied globally by a polynomial times exp(−Λh/2) for bounded small A_s,B_s. Because the leading relative W row is normal-sign even, the potentially linear √h term actually averages away. Decompose each factor into odd/even r parts: the odd displacement is O(r), the even part O(A_s r²), the odd gradient is O(B_s r) by the Hessian bound, and the even gradient O(B_s). Their even product after angular projection thus obeys

    |(δr·∇F)_even| ≤ C C_D^-1 |B_s| h (1+|r|)^m e^(−Λh/2).

The constant pure RR normalization is O(1/g_B) and cancels C_D^-1. With the regular mixed-pair body R and the actual leading SWY light density, E[h R]=3 exactly in every photon row. The bounded polynomial/exponential factor preserves a uniform O(|B_s|) majorant on this normalized ordinary relative-coordinate contribution, independent of A_s and with no inverse ε at weak coupling. In particular at each fixed y the prescribed A→0 then B→0 yields zero. Even at h→0 the leading term is killed by the relative difference before any singular momentum division. This is stronger than an isolated lower vertex B/A power count; it uses the actual lower source and the common displacement on both ends.

## 4. Limits and decision

The actual lower ordinary RR derivative has a chart-dependent O(k) term and nonzero derivative of its retained translation log at coincidence; an isolated D3 normal gauge conversion produces a spurious B/A even with h=0. Its common finite-wave relative coordinate transport, and full ordinary one-form phase along these same mutual rays, have the uniform bound just derived and contribute no compulsory enhanced constant. The proof assumes the same normalized collective-coordinate diffeomorphism and retained translation projector at both branes, with the actual RR wave/label transport; it does not prove that the complete physical two-scalar source chain in this SFT realizes just this gauge-coordinate change, nor determine an asymmetric RR potential map. Additional BRST/exceptional contacts, hard sources that change odd saturation or the mixed field frame, and the independent physical two-wave contact may survive this test. E remains open.

Reproduce with `python -B check_same_ray_transport.py`: exact lower finite angular constant and derivative, chart-shift sign, same-ray complex contraction and finite-wave phase, uniform difference fixture and parity bound. No specialist review.

### Independent check of the ordinary off-shell RR neutral closed bridge

The sibling off-shell bridge has numerator proportional to the pure-hole slash q contraction with the mixed lower projected vector (P_Nq), where (P_N) projects the four ND directions; the remaining six are DD. In the ordinary closed ground normalization (L_0^+=alpha' q^2/2), the same (alpha') multiplies its quadratic numerator. Stripping common constants leaves the real Euclidean quotient

    f(q)=q·P_N q/q² = 2/5 + q·(P_N−(2/5)I)q/q².

This follows from (mathrm{tr},P_N=4) in ten dimensions, not a spin-independent claim that the full source integrand is isotropic. It is genuinely direction dependent (1 on ND rays, 0 on DD rays). The trace part is algebraic, with isotropic angular mean 2/5; the traceless part need not be proportional to the inverse kinetic eigenvalue and can have a genuine nonzero analytic pole numerator at complex q²=0. Therefore the entire quotient cannot be discarded as an EOM. Nor can its Euclidean directional limit be used as the physical constant RR potential.

For the same dimensionless finite stub (L) put (s=alpha' q^2/2). Its ordinary long/short pieces are (f e^{-Ls}) and (f(1-e^{-Ls})). The latter, i.e. the entire short complement after matching the whole retained lower inverse, obeys (0≤f(1-e^{-Ls})≤Lalpha' |q|²/2) for real Euclidean q. It tends to zero uniformly over directions; the long piece retains the directional quotient unless its lower exchange and source partner are carried. At fixed M the bare quotient has no (alpha') variation; the actual (alpha') or L variations of the opposite cutoff weights cancel identically. A fixed physical cutoff Lα'/2 makes each weight fixed. This is the ordinary kinetic/scale identity, not an identification of its RR potential or exceptional source.

For illustration, with the unnormalized isotropic ten-dimensional heat-kernel measure,

    ∫ d^10 q f(q) exp(−Lα' q²/2) = (2/5) π^5 (2/(Lα'))^5.

Thus a nonzero 2/5 trace is entirely compatible with a regular ordinary continuum and with the vanishing short limit at a fixed soft q. The actual integrated mixed graph need not have that isotropic weight and this calculation is not its physical finite coefficient. The ball |q|<δ has long contribution O(δ^10) and short O(Lα' δ^12), at fixed α', even before improved numerator factors. For real Euclidean shifted loop momentum, |f|≤1 and away from zero (|∂f|≤C/|q|), (|∂²f|≤C/|q|²). A regular bounded residue on compact momentum support (or common integrable Gaussian majorant) gives integrated continuity under small shifts by dominated convergence, and the first two weak derivative integrals are locally integrable in d=10 or d=6. These are bounds for **integrated** real Euclidean momentum with regular source profiles, not uniform pointwise continuity of f at q=0, nor bounds along shifted complex null poles. The exceptional fixed-charge tilde RR potential term is purely the separate charge insertion in MSV; the subtraction of this ordinary lower bridge, its actual Weyl/source transport and the inverse momentum normalization in the physical axion continuation must still match that exact zero-mode prescription. No physical nonzero contact or zero E is inferred.
