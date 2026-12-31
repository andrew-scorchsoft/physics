# Delta referee: normalized dilaton marks and pure chiral disk

31 December 2026, after [REVIEW-RR-DILATON](REVIEW-RR-DILATON.md). AI-only independent check of the additions to DILATON-BACKGROUND C/D and REVIEW-MARKED. No new physical mixed string vertex is computed. The restricted claims survive.

## 1. Constant source marks

Integrating the actual leading SWY retained density first in h, with W=g_B^j R^m h^r, gives the normalized moment exactly:

    Y_W = Γ(3+r)Γ(ν+(m−r)/2) g_B^j a^−((m−r)/2)
                         /[Γ(3)Γ(ν)],     ν=(p−1)/2.

The necessary inequalities are 3+r>0 and ν+(m−r)/2>0. Since a∝y⁻¹, direct differentiation gives `D Y_W=[(m−r)/2−j]Y_W`, hence −Y_W/2 at relative half order, and `D²Y_W=Y_W/4`. I verified these by differentiating independent numerical radial quadratures for three cases, as well as the exact formula.

To check the mark itself rather than only its expectation, take Z=hR and X=aR². The W-weighted law factorizes into independent Gamma variables of shapes η=ν+(m−r)/2, ζ=3+r. The fixed string-coordinate score B_s=X−j−ν has mean η−j−ν and variance η. Its derivative is −X. Thus E_W[B_s²−X]=(η−j−ν)², proving the second seagull cancellation.

The fixed physical Einstein displacement has h=y⁻¹/² h_E, so log-Jacobian derivative −3/2, log-W extra −r/2, and Gaussian derivative +Z/2. Hence B_E=B_s+(Z−ζ)/2, and DB_E=−X−Z/4. Independence cancels the added variance ζ/4 exactly. This checks the claimed first/second physical-coordinate marks on the **same normalized constant-background integral**. The charge action Q_k carries its separate source derivative. In particular these formulas are not a derivation of a physical propagating scalar insertion, or of its antifield/absolute finite contact.

## 2. Weakest retained grade and exterior exponent

Independent arithmetic from the remaining odd insertions gives p=d/2+(l−m)/4 and s=b/2−l/2−J. Consequently p−s=W/2−b−m exactly. For n=2, κ=7−W/2+b+m. The three minima in REVIEW-MARKED follow directly: W≤8 gives κ≥3; W≤10 gives κ≥2; W≤14 with b+m≥2 gives κ≥2. Without the mixed-pair condition, κ=0 is possible. The adverse j_raw=−2, W=14, b=2,d=12 example really has only κ=2, so the stronger nonnegative-coupling Appendix A cannot be extended to it. The extra h^1 moment exists; h² is exactly marginal.

There is a useful way to see the exterior accounting without further enumeration: from ν=W/2−2N_D and κ=7−W/2+b+m, the exterior power with a separate enhancement b_ext is exactly bounded by

    ν+κ−b_ext = 7+b+m−2N_D−b_ext.

Thus for N_D=2 the minimum is 3−b_ext; for N_D=3 with b+m≥2 it is also 3−b_ext. For at most one additional bare classical factor b_ext≤2, the exterior is O(ε) or smaller and misses the ε⁻¹ target. Two additional factors b_ext=4 are marginal. This identity is only within the same calibrated regular grade and must not count a separate disk divisor twice. Explicit inverse coupling, exceptional projectors, unremoved pure terms or contributions outside that source class need their own grade. In the actual Euclidean positive h-tail bound the Γ CDF gives O(ε^κ) at fixed string h>0, so this exponent is genuine, but not a per-diagram bound on the full physical superstring sum.

## 3. Agmon pure on-shell source phase and normalization

I read the original [Agmon et al. 2205.00609v1](https://arxiv.org/pdf/2205.00609v1), §2.3.1 (2.33)–(2.47). Their ordinary NSNS amplitude is `A_dil=√2 g_c C_D/π` at X_I=0. Equations (2.38) and (2.41) have amplitudes respectively `2g_c C_D p^μ` and `2i g_c C_D p^μ`. The shared translation conversion is √2πp^μ. Both ordinary one-point source coefficients are therefore correctly related by A_ax=i A_dil when extracted at generic on-shell p, with the same restored position factor. Importantly, their unmarked RR one-point in symmetric picture is initially undefined; they deliberately use the translation-punctured disk, not an arbitrary inverse-PCO regularization.

Their explicit normalizations C_D=4π³y, g_c=4π^(5/2)α′²/y, κ10²=(2π)^7 α′⁴/(2y²) give

    (A_ax+i A_dil)/√2=4πi κ10 y,
    (A_ax−i A_dil)/√2=0.

This reproduces (2.47) exactly, with the nonzero disk growing as y at fixed M and κ, and the opposite chiral disk zero for every position, not merely after its moduli average. The conversion between scalar vertex ket labels and coefficient derivatives respects the sign of DQ_k=−2πkyQ_k; the combination of physical sources with plus i in Agmon agrees with the nonzero VQ_k. Multiplying the two unmarked disconnected opposite-chirality disks therefore gives zero and excludes the bare y² enhancement on that topology. A regular compact connected disk has one disk Euler divisor, not two; its degenerations and independent marked vertices are not bounded by this observation alone.

The exact unresolved point is the **primitive constant RR potential contact in the mixed sector**: a regular field-strength difference O(q³) does not exclude an absolute finite O(q) term after retained translation sewing and common cutoff. Conversion to a potential by inverse momentum can turn the latter into O(1), and the auxiliary constant shift does not evaluate that propagating marked contact. Likewise the upper bound b_ext≤2 on the two unmarked pure disk factors is not a universal bound on every microscopic ordered source. No new proof of E=0 or physical half-order is implied.

New check [check_review_delta.py](check_review_delta.py) passed. Original dilaton, marked and independent marked scripts should be retained as separate reproducibility checks.
