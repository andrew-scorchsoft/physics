# D386 — independent pure auxiliary source audit and actual lower-frame caveat

1 January 2027. This supplements SOURCE-CENSUS and EULER-ANNULUS. The conclusions are restricted physical checks in the stated gauge and subtraction, not a proof of the full E or independent novelty claim.

## 1. Exact exceptional normalization and common chart

The primary formulas are [Agmon et al. 2205.00609v1](https://arxiv.org/pdf/2205.00609v1), (2.43–47), (2.56), (2.62), (2.64–65), (6.4–10), (A.28),(A.35), and [SWY 2602.21281v1](https://arxiv.org/pdf/2602.21281v1) (2.4),(2.6),(2.9–10),(2.14), Appendix B.2 and B.4.

In the Agmon conventions y=1/g_B,

    C_A=4π³ y, g_c=4π^(5/2) α′²/y, κ²=64π⁷ α′⁴/y²,
    N=g_c² C_A=πκ² y.

The single exceptional state in (6.4) is e^(−2φ)∂ξ c∂c. Its coupling to the real NSNS dilaton is 2√2 g_c C_A, obtained from trace e=2√2 and the one closed PCO's ghost term in (6.5); it has no real axion coupling. The source covectors of the holomorphic and antiholomorphic external states V=(a+id)/√2, U=(a−id)/√2 are therefore

    V_κ,V=2i g_c C_A,     V_κ,U=−2i g_c C_A.

Multiplication by the actual exceptional inverse P_A=1/(2C_A) gives VV=−2N, UV=+2N. This independently recovers (6.9) and the opposite sign inferred in SOURCE-CENSUS. It is a genuine auxiliary exchange, not a pole in a removed translation zero mode.

SWY (2.4) has precisely the same ghost-state ray ξ¹β_(−1/2)c₀c₁|e^(−φ)〉. Its coordinate is excluded by Siegel gauge and retained algebraically in (2.6),(2.9–10) with action −C_S ξ²/4, inverse P_S=−2/C_S (B.4); there is no such auxiliary in the stretched NS sector (2.14). In their conventions C_S=C_A/4, g_s=4g_c, so g_s C_S=g_c C_A. The two inverse kinetic coefficients are related by the Gaussian change of variable ξ_S=4iκ_A, up to sign: −C_S ξ_S²/4=C_A κ_A². Under that change the covector is V_S=V_A/(4i), and both same- and opposite-chirality contractions are unchanged. This is an exact Gaussian reparametrization comparing the two kinetic normalizations; it is not by itself an all-vertex phase map between the two choices of string field coordinates/state cocycles.

The actual mixed SWY cubic disk (B.2) sources the *same* ξ¹ by J_w=−R/4 in the D346 conventions. Accordingly the algebraic integral is

    Z[J]/Z[0] = exp(−J²/C_S), J=J_w+J_scalar.

The scalar covector cannot be integrated a second time as an independent exceptional mode: its mixed term is −2J_w J_scalar/C_S. For a one-sided pure disk PCO choice J_scalar has magnitude O(g_s C_S), making this cross O(g_sR); relative to the nonzero pure holomorphic disk O(y) it is O(R/y)=O(√g_B) on the rescaled light saddle. This is a real half-order bookkeeping issue if one uses Agmon's one-sided source together with a symmetric mixed contact from another choice.

However the existing D346/SOFT-CONTACT explicitly computes and cancels precisely the regular single-source change. With A=c∂c e^(−2φ)∂ξ, SWY BRST Q_B A=−cη/2. For X₀ on a germ f(w)=aw+bw²+..., the pure coefficient changes by b/(2a²) in the stripped units of that calculation; the sew changes by R b/(4C_S a²). Its complement has the opposite variation from {Q,H}=1−P on the actual contractible pair and the closed on-shell mixed current. Thus the enhanced single-source cross cannot be inferred as a physical residue from unmatched gauges. This transfers the Agmon cancellation only in a common phase/vertical/subtraction prescription; it does **not** compute the complete two-scalar mixed disk or a loop-corrected auxiliary source. D346 itself distinguishes PCO-germ changes from a full base plumbing-coordinate and finite hard-subtraction transport.

## 2. Closed endpoint and order of limits

The pure ordinary opposite-chiral amplitude is −2N from Agmon (2.56),(2.65) and mutual physical screens (A=B=0), with mixed components equal. The common divergent open strip integral cancels before the limit. To see what is not determined by that cancellation, keep both angular endpoints ε and 1−δ finite and define r(u)=(1−u)/(1+u), z the invariant in the source's string units. The first term J of (2.64) minus I of (2.56) is exactly

    J−I = r(ε)^z−r(1−δ)^z.

The last term in (2.64) is 4N times the total derivative of

    G_z(u)=u(1+u)^(z−2)/(1−u)^z

in mutual physical screens. At fixed compact cuts, taking z→0 first gives J−I→0 but a nonzero DD derivative 4N ΔG_0. Consequently the ordinary opposite-chiral disk tends to 2N ΔG_0→+N/2 when removing cuts *after* this soft limit. By contrast the analytically continued uncut source calculation supplies −2N. The missing −5N/2 is an explicit finite upper-end prescription difference, not a physical independent counterterm or a contradiction of the on-shell amplitude. The lower-open endpoint term vanishes uniformly for z near zero, but the upper closed endpoint cannot be discarded at fixed compact cuts. Agmon's continuation of the separate terms reaches the upper endpoint in different half-planes (Re z>0 for J−I and Re z<0 for G_z); the resulting analytic amplitude is what their matched Sen-gauge calculation uses. The exceptional +2N cancels that actual analytic amplitude, not an arbitrary untransported compact disk contact.

## 3. Physical lower relative frames: exact phase mismatch test

Use EULER-ANNULUS §§2–4. The prescribed boundary primitive of the corrected NSNS ghost-dilaton in a local-coordinate frame a=∂_w h|₀ has a term −d arg a/(2π) and its nonlinear connection term +A/(2πi). On changing only the local phase a→exp(iβ)a, a disk coordinate germ transports b→exp(2iβ)b and its W primitive (b/a²) is invariant. The χ_b primitive changes by −dβ/(2π), as follows also from the ghost-number current primitive and the corresponding Schiffer b₀ insertion. The bulk form is unchanged. This remains a finite shift when the disk is small: no positive sewing-parameter power suppresses it.

In a lower open-collision disk uniformized by z=q u (q>0 a real sewing scale), the ordinary translating mark local coordinate u=u₀(θ)+a₀w with u₀=e^(iθ) gives a=q a₀ constant in θ and zero phase primitive. The lower disk considered in D385/DISK-EXCEPTIONAL uses translating linear sections. A radial semicircle collar framing instead uses u=u₀(1+a₀w), so a=q a₀ e^(iθ) and the rotation contributes −1/2 on θ=0→π. The inverse orientation contributes +1/2. This is exactly the magnitude of an open puncture's half-frame term in the bordered Euler relative integral, independent of q. It is not a further physical edge residue with sign to add by hand: moving between these two lifts must transport the non-level-matched primitive and gluing/vertical chains. In a common chart the corresponding endpoint terms must be opposite. A local W or ordinary soft lower-chart zero alone therefore does not establish that the annulus-relative Euler number was realized microscopically; the phase connection of the lower chart must be tracked.

The lower D385 disk has only one real modulus, so its isolated χ insertion is a zero-form, not the one-form used for the annulus relative lift. The semicircle phase test above is explicitly the annulus-side relative frame comparison; matching it to the actual lower cell must include the sewn antighost/ghost insertions that account for the form-degree difference. It is not an independent isolated disk χ amplitude.

The real open proper-time stub controls q but does not fix the complex local phase of the closed mark on that chart. In particular one cannot infer the semicircle frame from the positivity of the stub or the fact that the isolated pure ξ contact cancels. Closed complex plumbing similarly carries the angular phase and b₀⁻/level-matching insertion; a Ramond seam additionally requires its actual X₀ inverse. EULER-ANNULUS proves the e=1 regular relative fiber in the prescribed frame. The first unreconciled local datum is the phase/vertical primitive of the actual lower source chart relative to that frame, ±1/2 per open semicircle in this explicit comparison; the physical difference may be zero once all lifts and corners are matched. Neither this comparison nor the auxiliary Gaussian calculation proves an integrated physical seam residual.

Independent exact algebra and endpoint/frame checks: check_auxiliary_source_match.py.
