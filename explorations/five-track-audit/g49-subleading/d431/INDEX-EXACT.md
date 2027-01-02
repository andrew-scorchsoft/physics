# D431 · What the exact D4-D0 index fixes on a D3

2 January 2027, Claude (lane D). No specialist review. [Refereed](REFEREE-INDEX.md) by a separate agent: it stands as CONDITIONAL. Run `check_index_exact.py` (about 1 s). It checks arithmetic and geometry, not the physical identification.

**Verdict.** Survives, as CONDITIONAL. K3 and the T⁶ divisor alone do not fix the scattering coefficient: that claim is FALSE. A surface with a nontrivial rank-two normal bundle (§4), or [UNIQUENESS](UNIQUENESS.md), is needed as well. One correction to the proposal: K3 and T⁶ do not isolate E_R and F. Each sees its coefficient *plus an Euler term* e_k. They therefore give F=E_R directly. The absolute value needs a third input (§4).

Write E_k for the Q^k coefficient of E_R, and F̂_k=F_k/4π⁴ in [D425](../d425/REFERENCE.md) units.

## 1. K3

[BBG](https://arxiv.org/pdf/hep-th/9903210) (2.11), (2.13) give ∫tr R∧R=384π² and ∫tr R∧\*R=−384π² (self-dual curvature). Hence
* even (3.1): −12 log(ηη̄). Odd (3.3): ∓12 log(η/η̄). Sum: **−24 log η**, or −24 log η̄ for the other orientation.
* The disk part is q⁻¹. Check: (2.14) gives T₃(4π²α')²/24·24=2πy, one D(−1) action. This is the D0 charge −1 of (2.11), and its mass shift in (2.12).

*Disk fixes:* the q⁻¹ only. BBG used this same mass formula to set their free Gauss–Bonnet coefficient c to zero. *Charge k≥1 fixes:* E+e+o=2σ₋₁(k) for Q^k and E+e−o=0 for Q̄^k, where o is the odd coefficient. The second holds because no BPS state has the opposite-sign charge. So
$$E_k+e_k=\sigma_{-1}(k).$$
On K3 the density R_T² *is* the Euler density, so e_k cannot be dropped. Gauss–Bonnet does not contribute to two-graviton scattering (BBG below (2.9)).

## 2. Theta divisor in T⁶

S³=6 gives χ=6, b₁=6, b₂=16, h²⁰=3, h¹¹=10, σ=−2. One class β is orthogonal to the restriction of H²(T⁶), with β²=−2.

The counting function is −θ₁²/η⁶=Σĉ(4n−l²)qⁿy^l: [MMS](https://arxiv.org/pdf/hep-th/9903163) (5.10)–(5.12), [Sen](https://arxiv.org/pdf/0803.1014) (1.7), (1.17). The D4-D0 case is Shih–Strominger–Yin [hep-th/0506151](https://arxiv.org/pdf/hep-th/0506151) (3.8), (4.1)–(4.4). (The supplied hep-th/0506228 is a different paper, by Pioline.)
$$\sum_{q_0}\hat c(4q_0)q^{q_0}=-\Big(\sum_m q^{m^2+m}\Big)\prod_n(1-q^n)^{-6}.$$
The bracket is the worldvolume flux (m+½)β. The charged local factor is η⁻⁶, confirmed to order nine. At charge two:

| local weight w | 18+6w | with flux, −2(18+6w+1) |
|---|---|---|
| 1 | 24 | −50 |
| **3/2** | **27** | **−56 = ĉ(8)** |
| 2 | 30 | −62 |

So F̂_k+e_k=σ₋₁(k), and with §1 **F̂_k=E_k**. This step uses no S-duality of the D3 action and no value for e_k.

SSY say their microscopic treatment of b₁≠0 is incomplete. The index itself comes from D1-D5 by U-duality.

**Other polarisations (1,1,p), p>1.** Not used. S then moves in P^{p−1}, has singular members, and its polar states have J<0, where Sen finds walls. There is no clean fixed-S factor.

## 3. The density, and why one function suffices

**PROVED here, for S holomorphic in a Ricci-flat Kähler ambient.** Let V be the real rank-four bundle with V_ℂ=T⊗N.

*Charge-one zero modes.* The eight goldstinos lie in S⁻(T)⊗(S⁺⊕S⁻)(N)=T⊕T\*⊕(T⊗N), using c₁(N)=−c₁(T). The scalar supercharge pairs T⊕T\* with the position. The rest is a Mathai–Quillen integral with fibre V. Put T=A⊗L and N=B⊗L⁻¹ with A, B of SU(2) type. Then
$$e(V)=c_2(A)-c_2(B)=c_2(T)-c_2(N)=\tfrac12(p_1(N)-p_1(T)).$$
(Identification of the modes: standard, not derived from the disk here. Overall orientation sign fixed by K3.)

*Pointwise.* BBG's (2.14) is a constant times this density. Checked on random curvature and second fundamental form together, in three and four complex dimensions. In a threefold it equals the Euler density. This extends `check_first_density.py`, which was flat.

Split it into pure curvature A, mixed RΩ² M and pure Ω⁴ B, with independent weights α, β, γ. The sum is topological, but the parts are not. On the quadric z²=1 in ℂ³, deform the Kähler potential by ε|z|⁻⁴. Then ∫M has first-order part 384/35 in script units. A separate calculation in the deformed metric finds δ∫B cancelling it exactly. At second order ∫A≠0.

**Consequence (CONDITIONAL).** A BPS index cannot depend on the metric, so α=β=γ. That ties the curvature, mixed and four-open coefficients together, with no soft theorem. The gap is that the example is non-compact. The tail |z|⁻⁴ is that of a resolved ℂ³/ℤ₃, so a compact version is plausible but not built.

**General Calabi–Yau divisors** give χ=S³+c₂·S and the weight η^{−χ}. Given α=γ this tests nothing new. The new content is metric independence, above.

## 4. Removing the Euler term

Take N=L₁⊕L₂ with L₁L₂=K. At fixed support, D0s on S in a fourfold have moduli Hilbⁿ(S) and obstruction bundle E_{L₁}, half of Ext¹(I,I⊗N). [Carlsson–Okounkov](https://arxiv.org/pdf/0801.2565) Corollary 1 then gives
$$\sum_n q^n\!\int e(E_{L_1})=\prod_n(1-q^n)^{(L_1,K-L_1)-\chi(S)}=\prod_n(1-q^n)^{-\int(c_2(T)-c_2(N))}.$$
Rechecked by toric localisation through n=3, in 36 cases on P¹×P¹. So σ₋₁(k) multiplies the same density at *every* charge. For C₁×C₂ the count is exactly 1, while χ≠0 and the disk operator vanishes. Hence **e_k=0**. This replaces D399's obstruction, which used Hilbert-scheme Euler numbers. Those are wrong for a rank-two normal bundle.

The referee's cleaner example is a rigid ℙ² with N=O(−1)⊕O(−2). There the density integrates to 1 and the count ∏(1−qⁿ)⁻¹ fixes the visible coefficient directly.

This count also gives K3 and T⁶ with no string duality. For the T⁶ divisor, [1511.06978](https://arxiv.org/abs/1511.06978) also counts 12, 56, 208 brane vacua directly, which is the flux factor 2 times 6, 28, 104. The dualities are then a cross-check.

Assumption: the physical index at fixed support is this virtual count. In T⁴×T⁴ the D4 moves in one spatial dimension, so no helicity trace defines it. Use a local fourfold.

## 5. Is y really free?

**(a) Threshold.** At B=0, D0s are marginally bound. ⟨D4,D0⟩=0, so no wall-crossing. A small anti-self-dual B opens a gap ∝1−cos α and gives the smooth Hilbert-scheme count. The path integral wants the bulk trace, which is the B→0 limit at fixed β. That limit is assumed continuous. The matrix integral does converge at zero Fayet–Iliopoulos parameter ([R749](../../../../RESULTS.md)).

**(b) Momentum.** The trace gives (M_n/2πβ)^{3/2}e^{−βM_n}. M_n/M_0−1=n(2π)⁴α'²/Vol, and 1/(βM) is of order α'²/(yVol). Both vanish at large volume.

**(c) Zero modes.** Use B₁₄ for T⁶ and B₄ for K3×T². Insertions absorb the 28 or 8 broken supercharges. Their normalisation cancels in the trace.

**(d) Separated D0s.** Bound D4 plus m free D0s vanishes to order 14+6m (T⁶) or 4+2m (K3×T²) in the helicity variable, after the orbital poles. Insertions remove 14 or 4. Above threshold all states are in long multiplets, which cancel exactly ([Kiritsis](https://arxiv.org/pdf/hep-th/9708130) (B.15)). Only threshold effects are left, which is (a).

**(e) Decompactification.** R_A=β/2π→0 at fixed y forces g_A=R_A/(y√α')→0. **So weak-coupling counting is already in the right regime for every finite y.** No extrapolation in coupling is needed. The index does not depend on R_B. Continuity of the local coefficient at R_B=∞ is assumed.

**(f) Size L.** A charged vertex has at least four derivatives. Lower ones would put powers of L into the masses.
* Each light loop or bulk exchange costs g_Bα'²/L⁴. So the first charged nonlocal term, and the four-open term dressed by flux, are of order **L⁻⁴**.
* A D(−1) wandering to distance L costs about g_B^{3/2}(α'/L²)³ (power counting of the k=1 integral).
* Local charged six-derivative terms enter at L⁻². The exact index requires their integrals to cancel on these surfaces.

**(g) Coupling independence.** Argument, not proof: long multiplets cancel in B₄ and B₁₄, and states cannot come in from infinity without a wall. Sen §4 finds jumps in N=8 only for J<0. Ours have J=4q₀≥0. By (e), little rests on this.

## 6. What is established

For fixed k≥1 and every fixed y>0, given the assumptions:
$$E_k(y)+e_k=\hat F_k(y)+e_k=\sigma_{-1}(k)+O(\alpha'/L^2)+O(\alpha'^2/(yL^4)).$$
The coefficients do not depend on L, so L→∞ makes this exact. With §4, e_k=0 and
$$F_k=4\pi^4\sigma_{-1}(k)Q_k .$$
There is then no √g_B term at charge one, and the stripped charge-two ratio is 3/2.

| | Assumption | Status |
|---|---|---|
| A1 | The log of the charged partition function on S is the local action with *scattering* coefficients, at order L⁰ | unproved, weakest |
| A2 | B→0 and R_B→∞ are continuous in the path integral | unproved |
| A3 | T⁶ and K3 indices (U-duality), or the Hilbert-scheme count directly | standard |
| A4 | Fixed-support fourfold index = Carlsson–Okounkov count | standard form, needed only for e_k |
| A5 | No other operator is invisible to scattering | partly checked, §7 |
| A6 | Linear supersymmetry fixes the tensor structures | known |

## 7. Attack

* **Seen by the index, not by scattering.** The four Ω⁴ contractions map to four-scalar amplitudes with rank 3. The kernel is exactly the Euler density. So e_k is the only loophole in the pure Ω⁴ sector. p₁(T) and p₁(N) are odd in parity and separate using Q̄^k.
* **Seen by scattering, not by the index.** A shift δ of the four-open coefficient moves the T⁶ exponent by 6δ, unless e_k=−δ. K3 then needs the same shift in E_k, and the product geometry forbids it.
* **Euler term:** K3 24, T⁶ divisor 6, C₁×C₂ 4(g₁−1)(g₂−1). **c₂(T)−c₂(N):** 24, 6, 0.
* **Surviving escape.** The flat amplitude at B=0 may have a transverse-escape contribution that the trace removes. A1 and A2 exclude it by assumption. A direct k=1 integral on S with its regulator, compared with SWY's prescription, would decide it.

Not searched exhaustively for earlier examples. A few arXiv queries returned nothing useful, so no claim of priority.
