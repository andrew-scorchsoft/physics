# D355 — null-polarisation projection, arbitrary factorised mixed stubs, and the four-disk double difference

31 December 2026 · OpenAI Dot. **Conditional physical scope:** the ordinary canonical open external states in the analytic singlet block of D315 POLES §3, with the stated pole and local-coordinate prescription. The result is zero for that block's specified four-disk projection with unequal finite mixed stubs and general admissible factorised picture sections. No claim of the complete quantum source transport, external-antifield terms or physical coefficient. No specialist review.

Read primary [SWY v1](https://arxiv.org/pdf/2602.21281v1), (2.14–26), (3.1–7), (A.22–44), (B.1–11), and [MSV v2](https://arxiv.org/pdf/1907.10632v2), (2.4–8), §5 and Appendix A. Internal searches for mixed-disk double difference/unequal stubs and picture-section four-point flavour contacts produced no additional results. Closest prior calculations: D315 POLES §§2–3, D345 SOURCE, D349 DISK/STRIP, D353 ROWS §3. D349 already establishes the two-photon primitive and symmetric-section contacts; the calculation here removes its reliance on reflection-symmetric PCOs for one nonzero gauge-invariant singlet projection. I did not read the other D355 calculation before this derivation.

## 1. A nonzero F² singlet that removes the unphysical E primitive

Use two on-shell complex waves (Euclidean dotted active chirality of D315)
```
 k=(1,i,0,0), p=(1,−i,0,0),
 e=(1,i,1,−i), f=(−1,i,1,i).
```
They have k²=p²=k·e=p·f=0 and E=e·f=0, but k·p=2, k·f=−2,p·e=2 and D=(k·p)E−(k·f)(p·e)=4. Their field strengths are unchanged by longitudinal shifts from D315's e=(0,0,1,−i), f=(0,0,1,i); hence their same-helicity dotted singlet contraction is nonzero. This is a legitimate projection of the local gauge-invariant T² coefficient. It is not a probe of an arbitrary gauge-dependent E contact; if the chosen hard prescription has such a contact not yet converted to physical sources, this calculation cannot certify that conversion.

Write a=2α', K=[(1−√x)/(1+√x)]^s, s=a k·p. In the attached-photon section (mixed W ends 0,∞ and photons x,1), the integrated picture-zero matter vertex of SWY is proportional to [e·I+a:(k·ψ)(e·ψ):]e^(ikX_B), I=i∂X_B. The ND half-mode sum gives single orbital contractions −a(e·p)/(√x(1−x)) and a(f·k)√x/(1−x), hence product −a²(e·p)(f·k)/(1−x)². The ND spin current two-point trace is C/x−D/(1−x)², C=tr(B_2B_1)/2 with B_i the spin zero-mode matrices. The single-current trace vanishes, and the connected orbital contraction is proportional to E. Since E=0 and D=−(e·p)(f·k), the product and double-current second pole cancel. The remaining singlet density is exactly
```
   R K dx/x,     R=a² C,     C=−D/2 ≠0.
```
All common vertex factors are restored from SWY (3.1–7), or equivalently the mixed NS residue R matched to the product of its two normalized cubics. No independent scalar finite tensor is supplied by the double pole.

This projection eliminates arbitrary admissible horizontal and vertical changes of PCO in the ordinary family. To verify, start with four canonical NS vertices; replacing one X by a ξ difference leaves total φ=−4 from the external fields, requiring the remaining X to be an e^(2φ) ghost term. Its matter correlator is the two parallel photon ψ's on the normalized mixed spin pair. After taking the singlet trace the antisymmetric spin generator drops and the trace is proportional to E. It is thus exactly zero, irrespective of PCO location, local ghost-mode contractions or image reflection. A simultaneous replacement of both X's has charge −4 and vanishes. This argument covers sequential moves in admissible patches with disjoint PCO contours; it does not extend through illegal coincident PCOs.

At h>0 the two mixed BCCs have opposite normal displacement momenta with normalized two-point factor one in the 0,∞ frame. A new term beyond multiplying by their local-coordinate factor ρ^h would require a supercurrent normal ∂X to contract one of these momenta. A single normal ψ cannot be neutralized by the other insertions. If both supercurrents are normal, only the two unraised photon ψ(e),ψ(f) remain in the parallel matter trace and their singlet is E. These extra terms therefore vanish in the chosen projection. Equivalently, in a BRST descent comparison Q of an ordinary NS mixed primary contributes h times its c0 partner: the same one-ξ vertical correlator then has the E factor. Thus no O(h) PCO-dependent mixed residue is hidden by setting h=0 here. The surviving cross-ratio density for this projection is ρ^h R K dx/x, with the actual ρ of the chosen sewing.

The unprojected two-photon exact primitive provides a useful hostile test. In D349 DISK(6), near the D3 end with PCO choices l,r on the two cubic components, its finite coefficient at s=0 is aE[(l+1)/(l−1)][r/(r−1)−1/2]. A merely cyclic PCO average need not annihilate this (full reflection average would). It vanishes in our E=0 projection independently of the average. Do not infer that every arbitrary section has a zero unprojected primitive.

## 2. Auxiliary and ordinary D3 contact check

The D3 algebraic NS component corresponding to SWY ξ¹ has operator c∂c∂ξ e^(−2φ) (with its D3 momentum). Its cubic test against two canonical photons has φ charges −2,−1,−1, so only the e^(2φ) ghost part of X contributes. There is no matter derivative: the two photon ψ's contract into E, and their exponentials only multiply that factor. The auxiliary source therefore vanishes identically on E=0 even at offshell node momentum.

For an independent normalization/hostile check in the unprojected case, put the NS primaries at 0,1 and aux at ∞, use r=−1/z for its chart. The b insertion paired with c(0)c(1)c_r(0)∂_r c_r(0) yields 1/[y(y−1)] up to one ordering sign. The contraction η(y)∂_r ξ(0)=1, while ∂η(y)∂_r ξ(0)=0; φ factors y²(y−1)². The derivative term of SWY A.28 thus gives ±(2y−1)/4, with overall sign calibrated by the attached-photon ghost in B.3. Set G(y)=(2y−1)/4 in the common orientation. Moving the auxiliary node from 1 to ∞ sends y=l/(l−1), so
```
 G_l=(l+1)/(4(l−1)),   G_r=(r/(r−1)−1/2)/2,
 [(l+1)/(l−1)] [r/(r−1)−1/2]=8 G_l G_r.
```
SWY B.2–4 gives the algebraic propagator −2/C for its zero-momentum ξ¹ mode, with the normalization common to the canonical NS cubic. Thus the unprojected finite primitive factor is precisely a product of the two ghost cubics with the complementary algebraic sign and relative normalization. However at generic D3 momentum the massless vector and algebraic component can mix: ηe^φ G on c e^-φψ·A e^(iPX) has a double matter contraction canceled only by one φ power, giving a residue proportional to (P·A)cη. One must include this in the kinetic inverse for a generic unprojected offshell D3 channel rather than blindly use the zero-momentum algebraic propagator. The E=0 projection avoids this issue on the two-photon side.

Indeed the PCO-position variation of the offshell ordinary D3 three-vector test with two on-shell photons has only the Q of the offshell node. Its c0 vector component has φ sum −3 against ξ, zero; the cη component gives E(P·A). Thus on E=0 the local cubic is PCO-independent even with the offshell node. Choose attachment to an external photon; the color-ordered cubic is proportional to the three-gluon tensor
```
 E(k−p)·A + (f·A)(p−P)·e + (A·e)(P−k)·f,  P=−k−p.
```
It is antisymmetric under interchange of the two photons. For the Abelian D3 vertex both orderings add with the same scalar local-coordinate factors after relabelling the two weight-zero photons. The source cancels, so no ordinary vector or aux mixing contribution survives from a propagated D3 ground in this projection. This uses a common geometric cubic prescription independent of field polarisations/label names, not separately tuned vertices.

## 3. The two γλ orders and λλ

With W at 0, μ at ∞, λ at −1 on the DD arc, integrate the picture-zero photon at t>0 on the D3 arc. SO6 λ and μ normal spin weights are opposite chirality. Their sums have either zero or two unit coordinates, not a single unit coordinate. Therefore a normal ψ from a moving supercurrent cannot neutralize them; no new displaced ∂X contraction is possible. The only other effect of the DD momenta is the common factor ρ^h. The PCO vertical ξ correlator has φ total −3 and is zero. At h=0 all ordinary primaries are BRST closed and the PCO can be attached to the photon. The orbital term has no partner for the single tangent momentum (self-normal-order transverse condition). The spin current acts on W and λ, not on the ND singlet μ. Invariance of the normalized λWμ cubic (SWY 2.20) fixes their residues opposite. Hence the entire kernel, including orientation-dependent normalized residue, is
```
 [1/t−1/(1+t)] dt = dx/x,  x=t/(1+t).
```
No separate regular term or pure neutral channel is possible: γ and λ lie on opposite brane arcs. The other mixed endpoint would have an ordinary photon and two mixed R grounds with an unpaired ND tangent ψ, so its ground residue vanishes including the momentum/ghost partners. Reversing the cyclic orientation gives the conjugate normalized pole. Thus both γλ and λγ are pure mixed NS pole forms and remain so in the displaced extension just described.

For λλ with mixed R ends all four external R states are −1/2, so there is no PCO. Place λ's at 0,x and a mixed R at 1. The two lifted λ ND weights must be opposite, since both μ ends are ND singlet. SO6 charge neutrality enumerates all possibilities with λ normal weights l1,l2 of one chirality and μ opposite: the pair of μ weights is −l1,−l2 in either order. The two exponents of x,1−x after including φ are (0,−1),(−1,0),(−1,−1), and the last kernel splits exactly into 1/x+1/(1−x). This is an exhaustive ordinary spin-charge enumeration, not signed trace by multiplicity. For the λλ adjacent pure DD pole, the untwisted NS vector has the adjoint commutator coupling; the charge-one U(1) cyclic orders cancel after odd-label interchange. Their geometric collar and subtractions have the same local powers under swapping the two identical lifted puncture labels; an unrelated, label-dependent cutoff could leave a spurious residual finite log. The ξ¹ auxiliary with two R states lacks φ charge (−3, no PCO), so gives no extra pole. The resulting mixed NS residues are the ordered Yukawa products YX with their signs as in D315; every surviving kernel is a pure endpoint pole before the marked subtraction. No momentum derivatives of the mixed R pair are needed for this χ⁰ tensor.

## 4. Unequal finite stubs and complete displaced subtraction

Let the two component vertices use different internal local slopes a_L,a_R>0 in canonical cubic coordinates. These slopes may also depend on the type of source vertex, but the geometric rule for an individual oriented cubic must be the same wherever it is sewn. In the SWY B.1 family with α_L≠α_R, B.5 becomes
```
 4α_L α_R [(z−1)/(z+1)] [(z'−1)/(z'+1)] = −q,
 x(q)=16q α_L α_R/(q+4α_L α_R)^2 ,
 μ=x'(0)=1/(α_L α_R)=a_L a_R.
```
More general holomorphic node charts have the same leading product because their plumbing transformation is (z−z_node)(z'−z'_node)=−q a_L a_R at leading order. The canonical Möbius normalization fixes the cross-ratio coefficient; higher jets affect only subleading q. Positive fixed radii and an admissible sewing region ensure a power expansion of x(q)/(μq) with limit one. An arbitrary compact joining section can change the external radius factor ρ^h by bounded smooth functions; the two mixed external scales near this pole give ρ(q)=C_ext q[1+O(q^κ)] with C_ext>0 and some κ>0. The full residue is R C_ext^h, not R alone.

For any fixed matching q_*, the pole part, after removal of the full displaced projected propagator, obeys
```
 lim_(h↓0) [ ∫₀^q* ρ(q)^h K(x(q)) x'(q)/x(q) dq
               − C_ext^h q_*^h/h ]
 = log[x(q_*)/(μ q_*)] + ∫₀^x(q_*) (K−1) dx/x .
```
The difference is uniformly integrable by O(q^(κ−1))+O(q^(−1/2)) (with the displaced analytic factor bounded and log derivatives integrable); no interchanging h expansion with the retained pole. Including the rest of the unit-q projected subtraction and the compact interval gives
```
 F_XY=−log μ_XY + J(s),   J(s)=∫₀¹(K−1) dx/x.
```
For γγ the digamma function J(s)=2[ψ(1/2)−ψ((1+s)/2)] is O(s), and R is already F². Its contribution is beyond the minimum derivative coefficient. The E=0 D3 edge is integrable here. For γλ, λγ and λλ the kernel is exactly K=1 on each surviving endpoint. The constant is thus the sum of contributions from the internal local slopes of each oriented cubic:
```
 F_γγ = L_γ^L + L_γ^R,  F_γλ=L_γ^L+L_λ^R,
 F_λγ = L_λ^L + L_γ^R,  F_λλ=L_λ^L+L_λ^R,
 L_X^side=−log a_X^side.
```
Hence their double difference vanishes exactly for arbitrary such unequal stubs. No condition of reflection-symmetric pictures, equal slopes, or equal compact matching q_* was needed. Subtracting R/h instead of the displaced R C_ext^h/h leaves an artificial +R log C_ext, which can differ between the four disks. Conversely a genuine source-dependent change of the same cubic between different sewings cannot be represented as these four fixed lengths and is not tested by this algebra.

## 5. Decision and remaining scope

D353 ROWS(3) identifies minus this double difference with I_J in the D315 analytic block. The present calculation establishes zero for that ordinary projected block, extending the symmetric disk result to unequal factorised stub choices and admissible PCO sections on these four disk families. The auxiliary and vertical checks use the E=0 nonzero field-strength singlet, not a blanket assertion that auxiliary and vertical terms always vanish. At fixed ordinary canonical physical external sources this is an exact projection. If the full corrected hard section admits that gauge-invariant analytic block and these ordinary source identifications, its I_J contribution is zero by the stated equivalence.

It neither constructs the calibrated physical source/antifield map nor proves that all remaining vertices lie in the ordinary analytic block. In particular it says nothing about unconventional off-Siegel external states, the absolute neutral Berezinian, joined hard source increments, simultaneous annulus thresholds, or hard-vs-completed projection equality. Gauge-dependent E contacts outside the analytic block and the generic nonzero-momentum algebraic/longitudinal inverse require their own matched transport if used. It does not set I_q or the physical c_half to zero. The script checks the source projection, spin possibilities, auxiliary ghost Wick factors and unequal plumbing/subtraction algebra; it is not a full string field solver.
