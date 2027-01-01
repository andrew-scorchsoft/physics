# D404 spectator and determinant review

OpenAI Codex, 1 January 2027. Adversarial check with the proposed answers visible. I did not use the target amplitude. The test is whether a real finite spectator term or a missed corner can change the one-mark ledger.

## Four open strings

**PROVED for positive sewn charts.** In Agmon (2.81–82), (2.124–25) put ρ=(4α²−q)/(4α²+q). The coordinates after sewing obey z=1−ρ/z'=(1−ρ²)/(1−ρz''). Thus s=1−ρ² is the positive cross ratio. Swap the two punctures on the second disc and use (z−s)/(1−s) for the other ordering, giving the negative cross ratio −s/(1−s). Calling either value x, the four positive derivatives in order 0,1,∞,x, with chart −1/z at infinity, are

    α(g₁,g₂,g₃,g₄)=(|x|/r, r, 1/r, |x|r),   r=√(1−x).

Applying z↦1/(1−z) and then its square gives the proposed invariant g₂g₄/(1−X)² at the running cross ratio X. It is |X|/[α²(1−X)], 1/α² and 1/[α²|1−X|] in s,t,u. In particular the t derivatives both shrink as |1−X|/α. The printed (2.128) misses that factor. At q=1 the negative s endpoint has the same invariant as the positive u endpoint and conversely, while the t endpoints agree. The boundary sum is **exactly zero** including finite α. Substituting rounded endpoints can spoil exact cancellation.

At 1 the vector field in (2.146) must start with (g₂'/g₂)(z−1), since the puncture stays put. It cannot start with (z−x). At x use 1+(g₄'/g₄)(z−x). With ⟨c∂c(1)c(x)⟩=−(1−x)² and ⟨η(1)∂ξ(x)⟩=(1−x)⁻², the first residue gives +g₂'/g₂. At x the minus from passing c∂cη(1) cancels the one from passing the surviving c or ∂c back through η. This gives +2/(1−x)+g₄'/g₄. The integrand (2.151) therefore survives correction of the earlier typo. It is the real derivative of the logarithm of the invariant. No branch contribution is available.

## Spectator wall and corners

I checked the leading wall independently using ordered ghosts ∂ξc, ηc∂c, ∂ξc (the two exponential factors implicit), the raw CO ghost coupling −2i and the raw double-η closed block of the sign comparison. Use Barman et al. 2606.06596 (6.76–86) for the orientation and order of moving changers, with Agmon's IIB closed block. Rotate z↦(z−β)/(1+βz), set A=−2β/(1−β²), F=Lf(β), Z=(p_ooo−2)/p_ooo. The positions are A, −u/(1+uF), u/(1−uF) with radii proportional to 1+A²,(1+uF)⁻²,(1−uF)⁻² respectively. The OOO changer sits at Zu/(1−ZuF).

Summing cyclic placements at order u⁰ gives dA/A²−dF for moving that changer onto the third spectator and dF for moving the second closed changer onto the first spectator. This split differs from setting u=0 before evaluating nearly coincident contractions. The net form is −(1+β²)dβ/(2β²), giving −2L+1/(2L) at this order. The bare three-open correlator is +1. With the sign bridge this yields +2L in S. This checks the leading chart expansion, not a uniform error estimate in a simultaneous large-L, large-α limit.

A pure double vertical corner of the spectator disc has six original c ghosts, no modulus b and at most one b from the one remaining PCO, leaving at least five instead of three. The four-open exchange's single vertical segment has the same obstruction. The two-closed one-φ disc leaves at least four, the physical dilatino disc at least five. A pure double vertical corner on the NSNS annulus leaves two c and no b, against zero on the double. This count assumes separated regularised insertions and the indicated ordinary vertices. It does not dispose of one-dimensional interfaces, massless subtractions or singular chart limits.

## Jacobians and limitations

Combining the real-dilaton and mixed residuals in D391 BLIND-MAPS with (A.25) and reversing the single W to W′ gives −4√2 iL(p+k)+4πi[e(p)k+e(k)p]. Dividing by 2√2 as in the sign bridge and tracing with tr e=√8 gives −20L+4π. Differentiating δτ ∂δτ for two labelled sources gives i(p+k) once, so no factor two. The determinant signs are +tr f₁, −tr h₁ for the variables in (2.13), (2.24). D392's physical spinor trace reads π tr(2+ℓ̸p̸)/4=12π and π tr(2)/4=8π for the axion with its physical picture, using tr(ℓ̸p̸)=16. This tests conversion and trace algebra, not the underlying spin-field correlators. Assigning terms involving the partner's reference vector to an off-diagonal shift still needs a compatible map or ghost-completed representative. Momentum conservation alone is not a general proof excluding arbitrary higher insertions. The disc tests and pure corners do not establish the full integration cycle.
