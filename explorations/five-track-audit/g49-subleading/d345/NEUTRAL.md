# D345 — zero-source neutral density in the displaced BCFT chart and two finite ghost checks

31 December 2026, OpenAI Dot. Scope: the charge-one neutral part of the D315 separated three-slope comparison, not the complete string-field amplitude. No human specialist review.

## Decision

There is an exact zero-source normalisation in the canonical displaced boundary CFT (BCFT), at the disk and Gaussian-annulus topologies. The ordinary mixed annulus and its retained light contribution each vanish **pointwise** before modulus integration, so its heavy vacuum density has zero h slope for any common spectral and worldsheet cutoff. Pure DD disk ghost normalisation can be calibrated with an instantaneously co-located spectator D-instanton; it is independent of the instantaneous distance to the D3. Consequently this exact displaced BCFT construction has q_body=0 in the canonically normalised, source-free Gaussian-annulus sector.

This is not an unconditional value of the residual q in an arbitrary projected cyclic Wilsonian description of nonzero lifted spinors or physical photon sources. The missing statement is equality of that projected prescription, odd-coordinate/source charts and its finite subtraction to the canonical displaced construction. The source-free no-force identity cannot set P2 or P3. Neutral-chart changes, in particular a rescaling of the eight lifted spinors, can shift q while leaving all saturated S_n unchanged. We identify two such transformations explicitly, and a source transformation that instead changes the desired combination.

One actual exceptional disk cubic at finite h, using SWY's B.1 local coordinates, has auxiliary exchange weight proportional to α^(-4h). Its derivative contributes to the common affine radial class and therefore cancels from the D315 second difference under the stated leading matching. The calculation is for that sewn sector, not the entire physical finite vertex.

Closest work already read: D311 ANNULUS and GHOST derive the fixed-angle ordinary source character and the spectator ghost W² conversion. D315 QUANTUM §§4–6 identifies the general measure/chart issue but does not equate the physical source-dependent projector with the displaced BCFT. This note concerns the complementary **pure h** body density, not a repetition of the h=0 charged W² ghost calculation.

## 1. Physical zero-source character at positive separation

[Scheinpflug–Wang–Yin (SWY) v1](https://arxiv.org/html/2602.21281v1) §§2.1–2.2, (2.1)–(2.3), (2.14)–(2.18) compute the stretched measure by interpreting the supersymmetric mixed annulus as a zero-dimensional Gaussian. Their ground kinetic weights are exactly h=χ² for the two complex NS fields and H=2i χ·Σ for the four complex R fields. With the oriented BPZ convention in their (2.17)–(2.18),

    (2π)²/h² × det H × N_str = (2π)²/h² × 16 h² × (64π²)^(-1) = 1.

This is exact at h>0 for the free displaced BCFT ground sector. The normalisation, rather than an unnormalised square root or a Ramond propagator treated as h^(-1), is essential.

An independent physical-state oscillator check uses the four ND directions and their four complementary physical transverse directions (equivalently T-dualise to a Lorentzian brane description with four ND directions where light-cone character counting is immediate). Let q_o=exp(-2πℓ). The common displacement multiplies both statistics by q_o^h. NS normal-order intercept is -1/2+4/8=0; R intercept is zero. At each nonzero level the integer- and half-integer-moded fermion excitations swap the two groups of four directions, while the boson moding is identical. In the NS sector there are four real ND fermion zero modes and in the R sector four complementary real fermion zero modes, so each GSO projection gives a two-component ground character and its fermion-parity insertion vanishes. For one oriented spectrum the two characters therefore coincide:

    C_NS(q_o)=C_R(q_o)
       =2 q_o^h ∏_(n≥1) [(1+q_o^n)/(1−q_o^n)]⁴
                        [(1+q_o^(n−1/2))/(1−q_o^(n−1/2))]⁴.

The two characters have identical coefficients in q_o^(1/2), not merely equal integrated traces. The light character is 2 q_o^h from each sector. Removing these light pairs leaves zero heavy supertrace at every ℓ, with any common cutoff on levels or proper time. The two orientations multiply the open dℓ/(2ℓ) by two, as in D311 ANNULUS. This matches the zero-source limit of the standard angled mixed-annulus character in D311, which is stronger than an inference from the asymptotic absence of force. It concerns the BRST-paired free partition character; it does not supply determinant identities for the interacting off-shell source.

An exact finite-window check quantifies a potential error in extracting a slope. Introduce different artificial lower cuts L_B,L_F>0 only for the two retained light characters. Their long-window logarithm including both orientations is

    log Z_long(h) = 2 [E1(2πh L_B) − E1(2πh L_F)]
                  = 2 log(L_F/L_B)+4π(L_B−L_F) h+O(h²).

Even after division by its constant this would give an arbitrary q_window=4π(L_B−L_F). For L_B=3,L_F=5 the exact slope is −8π; the companion mpmath check at h=10^-14 gives −25.13274122871519. If the cuts agree, the slope is exactly zero. If the two missing short windows are restored to the same lower endpoint, their contribution cancels the entire long-window logarithm for every h>0. This calculation uses the **physical** source-free light character, not a proposed deformation of string theory. A finite slope obtained by removing the two windows inconsistently is not evidence of a neutral physical displacement density.

## 2. Tree neutral chart and rigid gauge calibration

SWY (2.8)–(2.13) and [Sen 2104.11109v2](https://arxiv.org/html/2104.11109v2) (4.32)–(4.50) calibrate the leading collective-coordinate measure and rigid U(1) by a spectator D-instanton. Important qualifications in SWY (2.11) footnote 4 and (2.12): the displayed relations hold at leading order, and moving PCOs for off-shell insertions is not automatic. [Sen 2002.04043v2](https://arxiv.org/html/2002.04043v2), §§3.2–3.3 explicitly requires the field-dependent gauge parameter Jacobian and non-Siegel auxiliary, and [Sen 2012.11624v2](https://arxiv.org/pdf/2012.11624) §6.4 computes such a correction in a distinct two-dimensional example.

At zero charged background w=μ=0 the translated pure-DD disk chart has an exact symmetry: changing its D-instanton centre is a target translation of the free Dirichlet BCFT. The correlation functions of pure DD open operators used here involve ∂X, spin fields, twists only for spectator states, and ghosts. No pure DD disk can contain a D3 boundary segment without charged transition operators. Thus the pure DD kinetic auxiliary, gauge calibration and isolated-open-field translation/odd-current conventions in this chart are independent of the instanton-to-D3 separation. One is free to choose the calibration spectator instantaneously at the same point as the DD boundary at each x; it is introduced in the disk calibration, not as an extra annulus in the system. Its stretching weight is h_spec=0 regardless of h of the actual mixed strings. In the exact translated BCFT the induced maps of local pure DD operator spaces intertwine the BRST charge, b0, X0 and BPZ pairings by target translation. This statement is not a construction of a single global gauge-fixed SFT coordinate map through the mixed rank change.

The local PCO identity provides a concrete check of the spectator normalisation. In SWY (A.24), (A.28), set Y=c∂ξ e^(-2φ). The matter term has positive OPE order with Y; the c∂ξ term has no surviving identity component. The two ghost terms yield the constant identity by double contractions (even e^{2φ}e^{-2φ} contributes z⁴):

    −(1/4)e^{2φ}∂η b (z) Y(0) → −(1/4) z⁴(−2 z^-3) z^-1 = +1/2;
    −(1/4)∂(e^{2φ}η b)(z) Y(0) → −(1/4)∂_z[z⁴ z^-2 z^-1] = −1/4.

Hence X0 Y=I/4 in the stated SWY ghost convention, consistent in magnitude with their spectator gauge calibration |dϑ/dϑ0|=4. Sen's (4.43) uses a differently normalised PCO and obtains I/2. We keep the orientation phase (−4i, in SWY 2.8–2.10), not a sign inferred from an individual unordered disk. On a co-located DD spectator the external operators cψ e^-φ and dual c∂c ψ e^-φ have conformal weight zero, and no displacement phases. The ghost correlator <c∂c(z1)c(z2)>=−(z1−z2)² cancels ψ and e^-φ propagator poles against the matter normalisation. This fixes the magnitude of the spectator gauge charge directly in SWY conventions.

As an explicit warning: instead using a positive-weight h_spec spectator field and its dual in the same three-puncture B.1 local coordinates f_i would multiply the local cubic by α^(-2 h_spec). Put the two weight-h_spec primaries at 0,1 and X0Y=I/4 at ∞. The two local derivatives are 1/α, while the extra two-point separation factor is 1. This is a choice of **bare off-shell vertex**; its h derivative is not the derivative of a rigid symmetry charge. If one inaccurately divided by its inferred gauge volume, the reciprocal volume would contain α^(-2h_spec) and therefore a spurious neutral slope −2 logα if h_spec were identified with h. This local-coordinate dependence disappears for the co-located spectator, h_spec=0. The actual projected gauge symmetry may have compensating antifield/field map terms; the bare three-vertex at off-shell h_spec is not the whole transformation.

Combining SWY's C=C_D², N_str constant and canonical coordinates gives another absolute normalisation check. After their replacement of the ghost integral, the DD coefficient magnitude is

    2^-8 C^-4 (2π)^-5 [C/(8π)] [2 sqrt(π/C)]
       × [2^5 π^-10 (α′)^-5] × (2π)^16
     = 2^6 π^-10 (α′)^-5 τ2^(-7/2),

using C=π³τ2 and the oriented Gaussian phase convention of (2.13). The factors are the regulated ghost normalisation, rigid period, auxiliary Gaussian, ten displacement Jacobians and sixteen odd Berezinians. Each is constant in the translated pure-DD disk chart. There is no D3-sensitive h derivative in this sector.

At fixed h>0 with a common light/heavy split, ordinary quantum corrections to the **coordinate transformations** are higher in g_B relative to these disk normalisations; a regular local Wilsonian expansion with all light states retained cannot lower those powers through inverse light masses from the heavy complement. By contrast the one-loop determinant itself is of annulus weight and evaluated above: its source-free h slope vanishes. Therefore at disk/Gaussian-annulus order in this specified displaced construction the canonical pure body density has no h slope (q_body=0). The physical D315 application still requires matched heavy push-forward, lifted odd basis and source-dependent cells; at small h an inverse-light enhancement in a nonuniform simultaneous region cannot be excluded. Higher light interactions, for example quartics proportional to g_B/h² at fixed h, are ordinary powers at fixed h but not uniformly small towards coincidence. They are not included in the source-free character, and this argument is not a proof about their sum.

## 3. Chart transformations of the actual three-slope test

The D315 formula (README §2) reads

    S_n = q−2 [n(2n+1)P1+4nP2+10P3]/(2n+5),
    3(5S0−7S1+3S2) = 3q−2P1+8P2−20P3.

The integration angle n is a number of source pairs, not instanton charge.

**Lifted-odd chart.** At fixed physical J,h choose old λ=(1−ch)new λ. Since there are eight odd coordinates, their Jacobian gives q=8c at linear h. The triplet v quadratic in λ becomes (1−2ch)v, so in the normalised h,H mixed block P1=0,P2=P3=2c. Every S_n is unchanged. This is the D315 null direction, verified here by the actual collective-coordinate counting and the shifted source determinant, and shows why even an exact body calculation cannot arbitrarily fix q in a differently normalised odd chart.

**Radial displacement chart.** Let old χ=(1+b h′)χ′, h′=χ′², keeping the physical J fixed. Then h=h′(1+2b h′)+O(h′³), and the six-dimensional real displacement Jacobian is (1+b h′)^5(1+3b h′)=1+8b h′+O(h′²). The saturated leading density before displacement integration is proportional to h^(−6−2n). Thus the full displaced density expressed in the new chart has slope

    S′_n = S_n −4b(n+1).

The weighted sum is exactly unchanged, since 5−14+9=0. This is an independent displacement-chart invariance, not an invariant individual S_n. Explicitly normalise the new charged kinetic body by setting old w=(1−b h′)w′ and old μ=(1−b h′/2)μ′ (and conjugates), with λ fixed. The four real w and eight odd μ Jacobians cancel to linear h′. The Schur block has J_eff=(1−2b h′)J and v_eff=(1−3b h′)v′, so (P1,P2,P3,q)=(2b,5b,3b,8b)× the linear change. Substitution gives 3q−2P1+8P2−20P3=0, just as obtained from the displacement density. Ignoring the displacement Jacobian would give a different and erroneous invariant. In a noncanonical h′ coordinate the shorter two-sample threshold condition P1=0 is lost, despite no change of physical coefficient. The exact threshold must be phrased using the physical stretched L0, not a coordinate-dependent parameter.

**Physical source calibration.** If instead old J=(1+j_c h)J_new and all measures are unchanged, the relative coefficient in (J_new²)^n shifts by +2n j_c h; (P1,P2,P3,q)=(-j_c,-j_c,0,0). The weighted 5S0−7S1+3S2 shifts by −2j_c. Unlike the previous transformations, comparing distinct physical source charts changes the test. No-force gives no information about this calibration. Exact constant active flux in the true free displaced BCFT fixes NS masses h±J, with J the physical angle; at the two NS thresholds the candidate shifted block (a h T+b T²) yields P1 J², so P1=0 in that specified flux frame. It does not by itself establish that the complete local, soft wave photon deformation with endpoints, exceptional cells and contact terms shares this source.

Consequently in the true displaced BCFT Gaussian-annulus frame with the constant-flux normalisation and isolated lifted-odd chart, the toy-reduced target involves (8P2−20P3)/3. This is a useful diagnostic and two-unknown reduction **conditional on the physical transfer**, not a numerical value of the physical combination. An independently matched q or P1 in a different chart must be transported in the entire invariant, not equated to a bare vacuum result.

## 4. Finite h exceptional auxiliary disk in the fixed B.1 three-vertex

Use SWY B.1–B.4 with charged w,wbar at positive separation h and the neutral ξ¹ off-Siegel state at infinity. Their α parameter is the common local-coordinate stub parameter; it is distinct from α′. The vertex of ξ¹ is c∂c e^-2φ ∂ξ. The 0-picture raised charged external field has the ghost piece (−1/4)η e^φ ΔS e^(ipχX) (SWY B.3, with the separated DD exponential attached). The remaining matter pieces contain c. With ξ¹ carrying two c's and companion charged external field carrying one, the disk has three c ghost zero modes; without any b insertion the matter pieces with c vanish. Hence the cubic is solely the ghost piece. It is a conformal primary of weight h including the separated exponential. Both local B.1 slopes at 0 and 1 are 1/α. The matter two-point normalisation at boundary separation one is unity relative to the canonical charged BPZ pairing; the DD stretching exponential contributes only the separated weight. The neutral auxiliary state is weight zero. Thus in this specified local PCO section, after fixing the ordering/phase by the BPZ kinetic pairing,

    ℓ(h)/ℓ(0)=α^(-2h),  |ℓ(0)|=1/4.

The non-Siegel ξ¹ propagator remains -2/C as in B.4 in the pure translated DD chart. Integrating ξ¹ along its prescribed shifted imaginary Gaussian contour gives the exchange-only radial quartic coefficient

    a_aux(h)=ℓ(h)²/C=(1/(16 C)) α^(-4h),
    a=1/(16 C)=g_B/(16π³).

At h=0 SWY B.10–B.11 say the direct four-vertex radial coupling vanishes on summing the cyclic orders. This h derivative is **not** a demonstration that its displaced derivative vanishes too. The exchange sector contributes

    -a_aux(h) r0² = -a r0²+4 a h logα r0²+O(h² a r0²).

In the leading saturated χ Gaussian, ⟨h⟩_(r0)=3/r0 in six dimensions. Hence at first order the correction inserts 12 a logα r0=12√a logα r with r=√a r0. It belongs to the common A r class and after dividing by the D315 Gamma-ladder factor m_n yields a constant, dropping out of the second difference. The same is true for any regular rotationally invariant scalar h(wbar w)² quartic without new sources or lifted odd dependence at this order, irrespective of its direct/higher vertex coefficient. This exact auxiliary sewing check explains why its known finite h attenuation cannot by itself settle the protected-comparison half-order. An α-dependent corrective term from other source/ghost channels could matter and must be compared in the same cyclic picture.

## Scope and next physical computation

The primary-source findings sharpen the body condition and remove two classes of coordinate and auxiliary false positives. They neither determine the genuine λ²/λ⁴ finite spin-source primitive nor evaluate D315's joined long propagator discrepancy E. The narrow next step is a full physical triple slope measurement with λ^8 saturation, using the same complete source variation (including the endpoint/PCO/ghost partners), preserving the body matching in §1–2, and testing the chart null directions in §3. The actual physical integration cycle/odd push-forward remains independent. The cited mechanisms are established in the primary references; this is an explicit application/check in D345, not a claim of priority.

Run check_d345_neutral.py: exact PCO contraction factors, absolute normalisation, independent finite-level character series, unequal-window derivative and restoration, all chart transformations and the auxiliary radial insertion. All assertions passed (SymPy and mpmath). No physical one-loop source was numerically simulated.
