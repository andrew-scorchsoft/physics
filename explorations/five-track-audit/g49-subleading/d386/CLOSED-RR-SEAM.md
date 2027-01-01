# D386 — ordinary closed RR hole, stable full-G seam and the exceptional potential at k=0

31 December 2026–1 January 2027. **Actual lowest-level PCO/tower calculation, closed RR spectator ghost-mark compact component, and exact scalar-sector transport check.** No specialist validation. This narrows the physical mixed matching problem but neither proves nor disproves E=0.

## 1. The two sewing operations must first be distinguished

The primary SFT source [Moosavian–Sen–Verma 1907.10632v2](https://arxiv.org/pdf/1907.10632v2), (1.2),(1.9–10),(2.1–3),(2.7),(2.9–10), distinguishes ordinary two-closed-puncture RR sewing with `G=X₀ Xbar₀` from creation of a boundary by sewing to a one-closed-puncture disk with its residual CKV. The latter uses

    [ ]_D = g_s^(−1) P Ghat exp(−β L₀⁺)|B>,
    Ghat=(X₀+Xbar₀)/2 in the RR sector,
    hole(s)=−g_s exp(−(s+β)L₀⁺) P Ghat b₀⁺|B>.

P projects onto the ordinary symmetric (−1/2,−1/2) RR picture. This is not the full `G` map on the lower-picture RR state space. Moreover the special disk potential coupling is `{Atilde}_D=<Atilde|c₀⁻|[ ]_D>`, without the propagator b₀⁺. MSV's comment 2 after (1.22) explicitly identifies the potential in tilde Ψ and field strengths in ordinary Ψ. For RR there is no ordinary direct closed one-point function in two (−1/2) pictures on a disk (wrong total picture); adding a compensating picture-lowering operator at zero momentum would not be justified.

The D385 CLOSED-DILATON ordinary NSNS spectator chart had one unmarked closed primary in (−1,−1), and could raise the added ghost-dilaton all the way to (0,0). The corresponding *RR* marked spectator disk has its ordinary RR internal puncture at (−1/2,−1/2), and the NSNS ghost-dilaton mark initially (−1,−1). Its total picture is −3, so it needs **one** PCO, not two. One cannot transplant the previous spectator calculation with a two-sided raised ghost mark to this RR sector without redistributing pictures and the appropriate G insertions at the node.

## 2. Evaluate the actual entire lowest asymmetric RR boundary tower after b₀⁺

Primary [Billò et al., hep-th/9802088v2](https://arxiv.org/pdf/hep-th/9802088v2), (2.15–23),(2.27–34),(2.35), gives the full boundary-state superghost zero-mode tower. At the ground mass level in one asymmetric picture it has the form, up to the usual spin matrix and momentum delta,

    |B>_0 = C_B c₀⁺ c₁ cbar₁ Σ_(n≥0) (iη)^n/n! γ₀^n βbar₀^n
                        |S Sbar; −1/2,−3/2; k>.

GSO projects the even and odd n branches to their appropriate spinor chiralities. It does **not** truncate them at n=0. The phases and spin normalization C_B include the pure disk boundary normalization; the n-census below is independent of them.

Exactly, because X₀={Q,ξ₀}, [b₀,X₀]=[L₀,ξ₀]=0 (and analogously barred), b₀⁺ commutes with both G and Ghat. Since b₀⁺ c₀⁺=1 on a state annihilated by b₀⁺, the hole-creation operation permits b₀⁺ to remove c₀⁺ **first**. This fact is essential; without b₀⁺ the ghost terms of X₀ can produce finite states with no momentum factor.

To check the actual PCO rather than import the restricted-space delta(β₀) expression, use [SWY 2602.21281v1](https://arxiv.org/html/2602.21281v1) (A.22–29),(A.44):

    X=−(1/2)e^φ G^m+c∂ξ−(1/4)e^{2φ}∂η b−(1/4)∂(e^{2φ}η b),
    X₀=∮ dz/(2πi z) X(z).

At lowest level in the lower Ramond picture, β₀^n acting on the vacuum with spin field and one c gives a vertex proportional to

    O_n = c (∂ξ ∂²ξ … ∂^n ξ) e^{−(3/2+n)φ} S e^{ikX_L}.

This follows inductively from the β₀ contour (β mode of weight 3/2 gives z^(1/2) kernel): the e^−φ OPE contributes z^(−3/2−n), and Fermi antisymmetry of the ξ factors kills the first n Taylor terms of the new ∂ξ(z); only the coefficient ∂^(n+1)ξ/n! can contribute. The phases may be chosen to agree with the local boundary picture convention. The exact residue test is:

* n=0: e^φ G^m has the ordinary momentum residue. In SWY matter conventions and spin normalization (A.44), its magnitude is √α′/4 times the appropriate slash k, with phase fixed by the spinor ordering. Other PCO terms have positive powers of z.
* n≥1: e^φ G^m starts at z^n, since the maximal G^m singularity is z^(−3/2) against the stretched Ramond plane-wave ground and the exponential supplies z^(3/2+n). The most singular contraction of ∂η with ∂^nξ is z^(−n−2), b with the single c is z^−1, and e^{2φ} supplies z^(3+2n). Thus its net power is at least z^n. For the total-derivative ghost term the same bound follows after differentiating once. c∂ξ has no negative-power OPE and the coincident c or ξ factor forces an additional zero. No constant Laurent term survives.

Therefore the local MSV X₀ kills **every** n≥1 on the b₀⁺-reduced ground tower, not merely a finite truncation. The P projection selects Xbar₀ on the displayed asymmetric component, giving coefficient 1/2 from Ghat in that component. An opposite picture component has the corresponding other half and orientation; the absolute boundary normalization is fixed by the full disk convention, not by dropping a factor of two. The ground state inserted by ordinary hole creation is linear in k, with the pure RR potential charge preserved separately by the special disk source. In particular at k=0 the ordinary b₀⁺ Ghat RR hole source vanishes for this level. This does not assert that [ ]_D itself vanishes.

The matter matrix of a flat Dp boundary is C times the volume Clifford product M_p (up to a chirality/phase projection). The momentum of the emitted closed state is restricted by k_parallel=0. For k normal, raising one side gives M_p slash k, of pure exterior degree p+2 (and the chiral dual). For D(−1) this is the one-form, with nonzero normalized rank-one trace 16 k^μ; for a flat D3 this is the five-form and the rank-one trace is zero. This exact Clifford exclusion applies to the unfluxed spectator, not to a D3 boundary with a nonzero F∧F or external photon marks inducing a scalar charge.

## 3. The retained zero-momentum potential is not in the ordinary Siegel hole

At zero momentum the lowest semirelative RR BRST complex in the double lower (−3/2,−3/2) picture has β₀ and βbar₀ creators, γ modes acting as derivatives. See [Berkovits–Zwiebach hep-th/9711087v2](https://arxiv.org/pdf/hep-th/9711087v2), §3.3–3.4, in particular the symmetric and mixed zero-momentum cohomologies, (3.13),(3.45), and [Mamade–Zwiebach 2506.00120](https://arxiv.org/pdf/2506.00120), (3.3),(3.5–8), (C.4). Suppressing nonzero normalization of Q, its zero-level, k=0 relative action is

    Q = −b₀⁺(∂_β²+∂_βbar²).

The c₁ cbar₁ reference has ghost number two. A constant polynomial without c₀⁺ is exact from Q(c₀⁺β²/2). But the ghost-number-two states `c₀⁺β₀` and `c₀⁺βbar₀` (on the correct spinor/chirality components) are closed and not exact: the Q image has no c₀⁺. They are precisely the P, Pbar components in (3.3) of Mamade–Zwiebach. This is not a freely adjustable new vacuum label. It is the actual relative zero-momentum state space outside the Siegel b₀⁺ condition.

The local SWY ghost term can be evaluated explicitly on such a c₀-containing component. In the following chiral monomial ordering (c∂c, then ξ derivatives, then φ and spin), at k=0,

    X₀(c∂c e^{−3φ/2}S) = −(1/4)cη e^{φ/2}S,
    X₀(c∂c ∂ξ e^{−5φ/2}S) = +(1/4)c e^{−φ/2}S.

For the second equality, in the first ghost term b(z)∂c(0)=+1/z² and ∂η(z)∂ξ(0)=−2/z³. Acting b on the ordered c∂c pair gives −c/z² after moving through the first c; moving η (or ∂η) through that remaining c brings another minus. Thus the product before −1/4 has coefficient −2; e^{2φ}e^{−5φ/2} provides z^5, and the first term is +1/2. In the second ghost term the undifferentiated ηb contraction gives +z (η(z)∂ξ(0)=+1/z²); its derivative contributes −1/4. The sum is +1/4. The n=0 c∂c result follows analogously from the undifferentiated total derivative term. The sign is tied to the displayed local monomial convention, not an independent normalization of the closed boundary spinors; it agrees with the SWY open mixed Ramond dual coefficient in D351/D373. Mamade–Zwiebach (C.4) uses a different overall PCO normalization and confirms the corresponding ghost branch for n=0.

It follows that a **single** picture change of a c₀⁺β component can produce an ordinary asymmetric potential, without momentum. The opposite c₀ component produces the companion γβ term. On the same ghost-number-two states the full G=X₀Xbar₀ has zero image at k=0: there is only one c₀ factor, and whichever side did not contain it has a single c and the zero-momentum matter term vanishes (as in §2). The single-sided potential coupling and the ordinary field-strength propagator cannot therefore be related by *inverting G at the zero mode*. This reproduces the direction of the primary mixed-picture finite/infinite cohomology distinction. It is a concrete obstruction to replacing the retained pure potential contribution by an ordinary zero-momentum symmetric RR vertex; it is not evidence for a new mixed α′ correction. The precise contraction of P and Pbar with the entire GSO/superghost boundary tower and the canonical physical C₀ is fixed only by the full special disk source normalization (D383 RR-ORDERED, Agmon 2205.00609 (2.39–42)). We do not identify an unnormalized local P coefficient with C₀.

## 4. One-sided NSNS ghost mark on the ordinary RR spectator disk

A further actual compact closed-channel chart follows directly from §1's picture census. This is the ghost part of the dilaton, not yet the full physical finite-momentum dilaton. Let the ordinary RR internal puncture be (x,y)=(ia,−ia), a>0, with momentum k normal to the flat spectator and bispinor F. Its doubled chiral vertices each have c and e^(−φ/2). The closed NSNS ghost mark [Mamade 2612.39804v1](https://arxiv.org/html/2612.39804v1) (1.3) is at (p,p*)=(iu,−iu), 0<u<a, with affine local germs held fixed on a compact chart. It is

    D=Y(p) ηbar cbar(p*) − ηc(p) Ybar(p*),  Y=c∂ξ e^(−2φ).

Put the sole PCO on the left constituent. From the exact local SWY X OPE, X₀Y=1/4 (in this unnormalized Y convention); its qφ=0 component times ηbar cbar and the RR pair cannot saturate total disk φ-charge −2 (it gives −1). For the second term, X₀(ηc) contains available φ-charges 0,1,2. Only its e^φ G^m ηc term has +1 and balances the other two insertions: RR pair −1 and Ybar −2. No independent ghost-only horizontal term is left by φ conservation in this one-sided compact chart. The surviving term is proportional to

    +(1/2) (e^φ G^m ηc)(p) (c∂ξ e^(−2φ))(p*),

with Grassmann/reflection phases to be carried in the common doubled operator order. This conclusion uses the original (−1,−1) ghost state and only one local picture raise; the spectator NSNS W primitive with (0,0) would have the wrong picture census here.

The local picture change in this calculation is an intrinsic raise at the mark, followed by the position contour on the **entire raised local composite**. It is not motion of a distinct free PCO followed by deletion of its vertical term. Indeed the local algebra [b₋₁,X₀]=[L₋₁,ξ₀]=ξ₋₁ (from X₀={Q,ξ₀}) is the derivative contact that converts those two common co-moving descriptions. When the base germ changes or the PCO crosses onto a different collar this identity alone does not implement global transport; the corresponding decorated forms remain necessary.

The direct worldsheet rational factor is instructive. Treat the fixed matter polarization/charge-conjugation matrix, spin-reflection phases and vertex normalization as an overall contraction F R. As in CLOSED-DILATON, B_u=−i[∮_p b−∮_(p*) b] with unit residues; the four-c product in the common ordering gives 4a(a²−u²) after this contour. The φ free product from charges −1/2,−1/2,+1,−2 at x,y,p,p* is

    (x−y)^(−1/4)(p−p*)² [(p−x)(p−y)]^(1/2) /
      [(p*−x)(p*−y)].

The η(p)∂ξ(p*) contraction cancels the factor (p−p*)². The ψ(p)S(x)S(y) matter correlator gives Γ/√2 times

    (x−y)^(−3/4)[(p−x)(p−y)]^(−1/2).

This spin formula is the ordinary three-field one used in Agmon (2.40–41), with reflected spinor phase accounted separately. All square roots cancel between ghost and matter. In G^m(p)=i√(2/α′) ψ·∂X, the bosonic derivative contracts with the RR exponentials. Since k_parallel=0 and reflection acts by −1, this gives −iα′ k/2 times

    1/(p−x) − 1/(p−y) = (x−y)/[(p−x)(p−y)].

Combining these factors yields the rational kernel **a/(a²−u²)** times √α′ and the polarization contraction tr(F R slash k), apart from a common overall operator/reflection sign and closed/disk insertion normalization. In particular there is no undetermined *u*-dependent coordinate factor in the affine chart. The fixed RR exponential two-point function and fixed off-shell coordinate factors are independent of u because the ghost mark has zero momentum. The other chiral image requires reflecting both the antighost orientation and spin/PCO phases, rather than assigning its overall sign by the stripped holomorphic formula.

In the same spectator radial variable λ=(a−u)/(a+u), this horizontal kernel pulls back exactly to −dλ/(2λ). Thus the compact integral between two allowed λ cutoffs is exactly logarithmic, with no free finite radial primitive:

    ∫_(u₀)^(u₁) a du/(a²−u²)
        = (1/2) log[(a+u₁)(a−u₀)/((a−u₁)(a+u₀))]
        = (1/2) log(λ₀/λ₁).

This is the closed-puncture collision at λ→0; the boundary collision λ→1 has no divergence in this rational kernel. In the *specific* Möbius radial coordinate, subtracting the entire logarithm from the formal integral with u₀=0 leaves zero. The full absolute constant is not fixed by that subtraction: actual sewing radii/local maps and the transported RR G insertions and vertical partner must match at both ends. The regular chart cannot be extended with fixed affine neighborhoods into a collision without that check.

For the flat D(−1) and physical axion field-strength polarization F proportional to slash k, the trace is proportional to 16 k²; for a flat D3 spectator and a rank-one F it vanishes by the rank-five selection in §2. The former explains a concrete potential inverse-propagator term: the D(−1) holomorphic ghost-mark chart is nonzero for an off-shell scalar field-strength representative, vanishes for a null on-shell axion, yet contains its off-shell k² factor. If used with a conventional scalar potential 1/k² propagator it can leave a finite local contact and has to be carried rather than dropped by on-shell comparison. In ordinary symmetric RR **string** sewing one must however include the full G and correct dual state/source map: the ground G kernel is bounded as shown next. This calculation does not independently fix the absolute physical contact or the sum of the two picture sections; it identifies the actual local rational term that an attempted source transport must reproduce.

## 5. Full ordinary G ground propagator, independent scalar action and fixed-M source

For ordinary RR sewing of two non-vacuum punctures, MSV (1.9),(2.7) uses G=X₀Xbar₀ on Htilde in double lower picture. At fixed lowest mass level in the Siegel relative sector b₀⁺=b₀⁻=0, no c₀ or cbar₀ components remain. Every ground field (allowing BV ghost numbers) is therefore of the double-tower c₁ cbar₁ β₀^n βbar₀^m type: adding any positive-level oscillator raises L₀ or Lbar₀ and cannot be compensated below the c₁ Ramond ground. By §2's local OPE, full G kills all n+m>0 and on the n=m=0 tensor T applies a slash k to each spinor index. In the common SWY worldsheet spin normalization, its momentum magnitude is α′/16 times the two-slash tensor, with chiral transpose/BPZ phase fixed by the sewing convention.

The closed L₀⁺ at this mass level is α′ k²/2. Thus, after the common ghost pair and orientation factors, the momentum-dependent quotient is 1/8 times slash k T slash k/k² (up to charge-conjugation conversion of the indices). In Euclidean k real and k≠0, ||slash k||=|k|, hence the quotient is uniformly bounded for bounded T. In the particular one-form sector, Clifford anticommutation gives

    slash k Γ(v) slash k / k² = Γ(2 k(k·v)/k²−v).

This is a reflection tensor, not an unconstrained scalar 1/k² propagator. The bound is for Euclidean loop momenta; physical analytic continuation to nonzero null momentum still requires ordinary factorization. The value at the *exact* zero mode must be removed/retained according to the actual projector, not assigned by a chosen directional limit. A singular external potential map could defeat the bound; §3 excludes using an inverse of G there.

Independently, the actual quadratic massless RR action [Mamade–Zwiebach 2506.00120](https://arxiv.org/pdf/2506.00120), (3.28–32), after their field redefinitions contains the one-form group

    (1/2)(dP_-^(0),dP_-^(0)) − (1/2)(d†P_+^(2),d†P_+^(2))
        − (Q^(1), dP_-^(0)+d†P_+^(2)).

At nonzero real Euclidean momentum write X=dP_-^(0) (longitudinal), Y=d†P_+^(2) (transverse), and split Q into Q_L,Q_T. At this momentum the maps to X and Y are invertible on the scalar and the appropriate coexact part modulo gauge. Rephase the momentum derivative consistently between positive and negative momenta. The two reduced quadratic Hessians for (X,Q_L) and (Y,Q_T) have inverse matrices

    [[1,−1], [−1,0]]⁻¹ = [[0,−1], [−1,−1]],
    [[−1,−1],[−1,0]]⁻¹ = [[0,−1], [−1,+1]].

The Q-Q inverse in this field convention is therefore P_T−P_L, which is the negative of the two-slash Clifford reflection, with the overall sign depending on the action/propagator convention. This is an independent physical field-theory confirmation of the bounded one-form shape of the ordinary G quotient, and of the presence of inverse momentum in a mixed potential-to-field-strength map. It is *not* a derivation of the D-brane couplings to these redefined P_- and P_+ potentials. The exact retained zero momentum cannot be treated using X,Y because the differential map loses rank there.

At fixed physical k and fixed M, α′=√y/M² and ∂Φα′=−α′/2. Thus on this ordinary bare ground sector the variation of G is −G/2 and the variation of L₀⁺ is −L₀⁺/2; their quotient has **zero** scalar slope derivative. With a dimensionless Schwinger stub L kept fixed, the long regulated quotient e^(−L L₀⁺)G/L₀⁺ has derivative +(L/2)e^(−L L₀⁺)G, and its short complementary quotient has the opposite derivative. At fixed physical stub L α′/2 neither contributes such a moving-cut term. This exact ground-kernel cancellation does not include changes of the physical source normalization, NSNS metric, Ramond projector, exceptional boundary-state coupling or PCO contours. It excludes a purported independent dilaton scaling mismatch from this particular quotient, not all mixed physical E.

## Decision

On the actual ordinary lowest asymmetric RR boundary tower, b₀⁺ removal of c₀⁺ makes the projected one-sided picture map purely linear in momentum, despite the infinite superghost series. The retained double-lower potential states instead have a nonzero one-sided picture map at zero momentum but are killed by full G there. The exceptional pure charge insertion must be handled with its separate MSV special disk source. The ordinary full G ground one-form propagator is a bounded reflection tensor on the Euclidean nonzero-momentum integration and its bare fixed-M scaling cancels. A one-sided standard-picture ghost mark on an ordinary RR spectator has a calculable off-shell rational/logarithmic collar term; this is a distinct sector from D385's NSNS spectator W form. The full mixed BCC RR potential source maps, closed-mark PCO section transfer, and retained/exceptional companion chains remain uncomputed. No physical vanishing/nonvanishing of the enhanced half-order coefficient has been obtained.

Reproduce with python -B check_closed_rr_seam.py.
