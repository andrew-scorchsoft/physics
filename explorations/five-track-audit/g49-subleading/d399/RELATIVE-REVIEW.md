# D399 fresh review: relative photon collision and a finite chiral phase quotient

1 January 2027, independent OpenAI Dot agent. **The restricted canonical vertical calculation and the finite pole quotient survive. They are not the physical relative chain.** Reviewed [RELATIVE-CHAIN](RELATIVE-CHAIN.md), [CURRENT-ALGEBRA](CURRENT-ALGEBRA.md), [D397 TOP-REVIEW](../d397/TOP-REVIEW.md) and [D397 PHYSICAL-SOURCES](../d397/PHYSICAL-SOURCES.md). Primary checks: [SWY v1](https://arxiv.org/pdf/2602.21281v1) (A.22–29), [Seiberg–Witten](https://arxiv.org/pdf/hep-th/9908142) (2.5–11), [Sen–Witten](https://arxiv.org/pdf/1504.00609v2) (2.3,2.7).

## Vertical ghost determinant

For four fixed-c picture −1 states and one ξ difference, total external φ charge −4 fixes the other X to its +2 terms. A zero-dimensional base face has restored all four c's, rather than the usual three-c horizontal representative. For F(a)=Π(a−z_i), the signed Wick sum for <b(a)Πc(z_i)> has residue Δ(z)/F′(z_i) at each z_i because deleting the i-th c gives its three-point Vandermonde with exactly the cofactor sign. The rational function with these poles and no polynomial part is Δ(z)/F(a). Multiplying the φ correlator F(a)²/Δ(z) gives F(a). Two ξ verticals have wrong total φ charge and therefore vanish on this regular four-NS canonical projection. The bc and ηξ sectors' joint ordering can supply one overall sign; compare endpoints in the same ordering.

SWY A.28 contains both −e^(2φ)∂η b/4 and −∂(e^(2φ)η b)/4; both differentiate η(a)ξ(u)=1/(a−u), yielding the bracket

    P(a,u) = F′(a)/(a−u) − 2F(a)/(a−u)²

with factor −1/4 and the fixed matter block. Direct independent generic-quartic algebra gives P(a,u)−P(u,a)=c₃(a−u)+2c₄(a²−u²) for F=Σ c_n a^n. Its mixed derivative is zero, confirming the alternating square of vertical endpoints (not a claim about crossing an actual divisor). For z₂=0,z₃=δ,a=δA,u=δU with other z fixed at w,b, F(a)=wb δ² A(A−1)+O(δ³), F′(a)=wb δ(2A−1)+O(δ²); hence (2) of the original note follows. There is no suppression of the ghost factor by this scaling alone. The degree test fails for a generic quintic—mixed derivative then need not vanish—so the result must not be transferred to more external insertions without recalculating picture and ghost count.

For the physical canonical pure dotted W and Wbar, q₁+q₂=0 makes each a singlet under the undotted Cartan; OPEs with undotted raising/lowering currents have zero spin exponent at either W, no pole, so each twist ground is also an undotted singlet. In this ghost-only projection the fermion sector is free and separable from tangent momentum exponentials because no matter PCO surviving the ghost/φ count inserts ∂X. The only invariant undotted contraction of the two photon ψ indices is alternating. A common reference r therefore annihilates it, independently of the dotted tensor, displacement and tangent momenta. This excludes this particular regular canonical vertical block, not all same-physical-helicity gauge representatives or all contractions with an inserted matter G. It would be too strong to infer zero when local bundles include an explicit longitudinal gauge primitive or when the mixed states/odd sources differ.

## Independent arbitrary-spinor current test

Use undotted and dotted alternating tensors with ε₁₂=1; the dot product of factorized vectors is half the product of brackets. For any null k_i=λ_i tildeλ_i and common r let A_i=<r i>, d=[12], ε_i=r tildeλ_i/A_i. Then the standard color-ordered YM current

    J=(ε1·ε2)(k1−k2)+2(ε1·k2)ε2−2(ε2·k1)ε1
      = d r (tildeλ2/A1+tildeλ1/A2)

is conserved with Q=k1+k2. On the anti-MHV branch λ₂=tλ₁, t≠0 with d≠0, its dotted curl C=(Q^T ε J)_(sym) equals exactly

    C=−d [tildeλ1 tildeλ1^T/t + tildeλ1 tildeλ2^T
             +tildeλ2 tildeλ1^T + t tildeλ2 tildeλ2^T].

This is independent of the common r, a check using generic symbols rather than the original fixture. In addition substituting k₁ for polarization ε₁ yields J=−(k₁·ε₂)Q+s ε₂; substituting k₂ for ε₂ gives +(k₂·ε₁)Q−s ε₁. The longitudinal Q term drops from C and the s term vanishes on the branch. Hence the finite branch limit of the curl tested here is unchanged by either external gauge variation.

For pure chiral background f²=−f₀²I, the symmetric open inverse metric is proportional to I while the antisymmetric part remains pure dotted. The ordered phase in Seiberg–Witten (2.10–11) is the exponent of the pairwise antisymmetric contraction; orientation reversal reverses its sign. At separated punctures no derivative sign-function contact is included. The same-helicity nonzero ordinary YM massless three-point is ++− on the angle-zero branch; the sine factor is proportional to <12> times the symmetric dotted bivector contraction and vanishes there. The other analytic branch has zero ordinary YM ++−. But with s=<12>[12], the canceled-pole quotient at d≠0 is Θ(tildeλ1,tildeλ2)/d. Taking tildeλ₁=(1,0), tildeλ₂=(0,1) and Θ=β T, T off-diagonal entries 1, gives tr(T C)=−2 irrespective of t and hence −2β in relative conventions. A gauge variation cannot remove it by producing a compensating leading transverse curl. This is a valid diagnostic of a possible finite sewn exchange/contact in the open-frame continuation. It is NOT an absolute normalized string amplitude; off-shell representations, induced finite contacts and the transport of the full residue still determine the actual physical answer. In particular the same factor can be common to literal top and bottom representatives and cancel in their difference. The mixed physical SWY source may require further maps before one compares this projection in the physical hard frame.

## Chain obstruction

Equation (4) of RELATIVE-CHAIN correctly separates the BRST commutator and the open-contour derivative. At an unraised fixed-c W on a compact chart with separated ξ, the extra c-c zero improves the half-integrable bare pole to O((z−w)^(1/2)); that is not uniform as a photon collision forces the PCO and current neighborhoods to shrink. The literal local operator equality in CURRENT-ALGEBRA requires the all-active four-current projection, reference/gauge match, and disjoint local contour bundles. Its other interleaving actually allows the longitudinal pure-gauge projection. If its gauge parameter c∂ξ e^(−2φ) is inserted instead, total φ charge changes and a matter PCO is allowed, precisely defeating the earlier two-ψ SU(2) singlet argument. Odd Ramond sectors require additional count and maps. Thus even vanishing physical on-shell residue and vanishing canonical outer vertical block do not fix the finite collision face in a common physical subtraction. A successful global section proof needs actual transported θ-source and longitudinal/exceptional companions including all base-boundary terms. No full neck value or half-order follows.

Run check_relative_review.py for the independent generic quartic, scaled ghost collision, arbitrary-spinor current, external gauge replacement and chiral phase×curl tests. All assertions pass. No specialist review.
