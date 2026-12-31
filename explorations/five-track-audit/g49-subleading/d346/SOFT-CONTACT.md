# D346 second pass — DD auxiliary contact: exact BRST pair and arbitrary local PCO contour jet

31 December 2026. Independent native Dot follow-up. D314 SOFT-CONTACT and D315 CELL already constructed a symmetric disk section and a Möbius family comparison. The new calculation below identifies the actual BRST image of the off-Siegel auxiliary, relates its PCO-jet change to the same vertical operation on its ghost-number-two partner, and fixes the relative complementary sign by a contractible-pair identity, including the physical retained-state residue. This is a local tree result; it is not proof of the full quantum modulus identity.

## 1. The actual SWY zero-level BRST pair

Use [SWY v1](https://arxiv.org/abs/2602.21281), (2.4–9), Appendix A.25–30 and B.2–3, with NS sewing operator G=1. Denote the auxiliary state by A=c∂c e^(−2φ)∂ξ (SWY ξ¹), to distinguish it from the worldsheet ghost ξ. At zero momentum A has weight zero and is a primary: c∂c transforms homogeneously since c²=0, e^(−2φ) has weight 0, and ∂ξ has weight 1. Its BRST image B=Q_B A is

    B=−(1/2)cη.                                                     (1)

Derivation in exactly SWY's A.25 current: the only singular term is −(1/4)b e^(2φ)η∂η. Contract b with ∂c in c∂c (crossing the first c gives −c/u²), ∂η with ∂ξ (−2/u³) and the exponentials (u⁴). This gives −cη/(2u). The contraction with η instead of ∂η is non-singular after the four powers from the exponential. The matter supercurrent has no matter insertion and cannot produce the pole. The conformal terms act on c∂c times the weight-one primary e^(-2φ)∂ξ and have no surviving ghost residue. More explicitly: the reparametrization variation of c is c∂c, and the variation of a matter/superghost weight-one primary under cT is c∂U+∂c U; both terms are killed by the existing c∂c, as is its own variation. This confirms the coefficient is not inferred from the action. It is consistent with the SWY quadratic −C_D (ξ¹)²/4 and algebraic inverse −2/C_D. B also has weight zero; nilpotence gives Q_B B=0. This two-state pair is contractible and is not part of the physical retained cohomology.

The full coincident NS ghost-number-one zero-level list in SWY's small Hilbert space is the c₁ψ physical DD states and A; the c₁β and c₁γ modes have ghost numbers zero and two respectively (the latter is B, up to normalization). The physical x are BRST closed; the rigid phase generator is not an extra propagating bosonic source. The ghost-number-two duals of the x's belong to the retained physical module. Ramond states cannot appear in this even tree channel. This counting is for coincident DD, not a general statement about arbitrary off-shell or Ramond modules.

## 2. Explicit general PCO jet and BRST descent

For two closed halves at z,t, open auxiliary x, strip common matter and normalization. The known D314 Wick result is

    G(y)=〈closed(z,t) X(y) A(x)〉_stripped
        =(z+t−2x)/4−(x−z)(x−t)/[2(y−x)].

Using (1), the independent zero-form vertical contraction is

    V(y)=〈closed(z,t) B(x) ξ(y)〉_stripped
        =−(1/2)(z−t)(z−x)(t−x) (z−t)^(-1) (y−x)^(-1)
        =−(x−z)(x−t)/[2(y−x)].

Here the factors are precisely the three-c Vandermonde, φ contraction and ξ–η contraction. Fixing the external ordering fixes the displayed sign relative to G; only a common matter/reflection factor was suppressed. Thus for any two placements away from collisions

    G(y₂)−G(y₁)=V(y₂)−V(y₁),                                       (2)

including arbitrary weighted real sections of total weight one. This also follows by moving Q_B in {Q_B, ξ(y₂)−ξ(y₁)} from the PCO variation to A, through the two physical BRST-closed closed halves with the combined ordering. No inverse picture change is used. The additive constant in G is not a vertical primitive and cancels in the difference.

Now replace the local contour y=x+a u by any regular real-analytic germ y=x+a u+b u²+d u³+... with a≠0 and use X₀=(2πi)^(-1)∮du/u X(y(u)). Its finite coefficient changes by

    ΔG=(x−z)(x−t)b/(2a²)=ΔV.                                         (3)

All higher jets drop out, because the pole is simple. At z=i,t=−i,x=0 this gives b/(2a²). In SWY B.2 the ordered auxiliary source j=−(W̄W)/4. Its contraction with the inverse −2/C_D is +W̄W/(2C_D). The change of the sew in common matter units is therefore +W̄W b/(4 C_D a²) at the symmetric closed positions. This is nominal sqrt(g), not automatically negligible. Equation (2) holds even before expansion in the jet and does not use the Möbius uniformization of the plumbing from D315. One can implement the contour as a weighted PCO section or work with admissible separated points and then the same finite contour average. It is not a prescription to move a PCO across an excised puncture without a vertical chain.

## 3. Complement sign and what is actually retained

Write Q A=B, Q B=0 and use the actual inverse of the auxiliary quadratic block. In the algebraic pair define H B=A, H A=0, extending H to zero on the retained light module P. This is the inverse kinetic contraction with indices raised by the SWY BPZ metric (the latter gives the numerical −2/C_D for two A-endpoint covectors). Thus {Q,H}=1−P on this displayed zero-level pair plus retained module. Massive states have the usual b₀/L₀ homotopy. Let R be the sewn current from the three-open disk with both on-shell mixed NS W states; Q R=0 follows by moving the BRST contour to the two external vertices and the BRST-closed PCO. The cubic surface has zero ordinary moduli. Denote the PCO change zero-form functional on the pure side by v; by (2), the change in that pure vertex on the pair is vQ. At the interface, the variation of the sew is

    δS_sew = v Q H R = v (1−P) R.

The oriented vertical contribution to the complementary chain is −vR when the two chains share the endpoint and have opposite induced boundary orientation. Therefore

    δS_sew + δS_comp = −v P R.                                       (4)

Equation (4) is the same sign as MSV's differential-form BRST descent (arXiv:1907.10632v2, §2, the equation defining dΩ from sum of Q insertions) and fixes the relative sign without choosing another absolute disk cocycle. At finite gluing walls one must integrate the vertical segment rather than discard it. The algebra is just the boundary of the same glued chain, not an independent switch of sign. In the auxiliary component (3) the terms are exactly equal and opposite for arbitrary b/a², since P annihilates A and B. This supplies a BRST origin for the D315 matched Möbius finite difference. An explicitly asymmetric PCO contour thus cannot shift the local constant by a bare +W̄W b/(4 C_D a²) if the complementary term is included.

What of P R? At coincident W the pure DD physical translation currents from the two W disk vanish: the ND vector has (2,2) quantum numbers while W̄W has (1,1)+(1,3), and the transverse displacement carries SO(6) vector while the mixed pair is SO(6) singlet. Equivalently derivative of h W̄W at χ=0 is zero. The rigid FP directions in SWY are not propagating ghost-number-one physical states, and B is exact already. Hence for this particular coincident DD current no physical retained ghost-number-two dual is sourced, so P R=0 in the NS physical sector. Ramond exchange is absent in the bosonic scalar/WW channel. At h>0 the W BRST defects and displacement current must be retained; (4) then also contains a contribution from H Q R. It is not correct to use Q R=0 there.

At the D3 arc with the closed soft momentum nonzero, D345 JOINED supplies the pure scalar and photon two-point tests. In the symmetric physical cell the tangential vector coupling vanishes at all parallel virtuality; the transverse conversion is absent at coincidence on the W side. If one works in ordinary Siegel gauge for the propagating D3 states at generic momentum, the regulator and pole cancellation must be included, and the D345 fixed-cut O(q) exclusion suffices in the regular local class. This is not a classification of every exceptional D3 state in an arbitrary non-Siegel gauge.

**Coordinate vs PCO changes.** Equations (2)–(4) explicitly cover arbitrary analytic coordinate germs **in X₀** and changes of the PCO lift at fixed base sewing. The A and B states themselves are primary, so their coordinate jets do not change the auxiliary propagator or contraction. A simultaneous change of the actual plumbing coordinate alters the complement's base cell and may alter the constant term of a power subtraction. For on-shell external states the additional stress tensor insertion is {Q_B,b(v)} and gives the ordinary moduli component of the same descent identity. This is a reason to transport the full base and PCO chain together, not to identify an arbitrary coordinate jet with a Möbius uniformization. The above explicit contraction does not compute the power-subtraction shift for arbitrary conformal welding; D315 computed it for the named Möbius family only. In the regular common tree prescription the section-independent auxiliary part is fixed, but an independent subtraction change is not a homotopy and could leave a finite term.

## 4. RR and consequences

In the ordinary physical axion picture RR field strength F₁=iq C₀ supplies a momentum factor. On 1-RR/2-W disk there is one PCO, whose replacement by ξ has wrong φ charge; on pure RR/A there is no PCO and the total φ charge is −3 with no way to contract ∂ξ. Thus the special auxiliary contact discussed above is NSNS, not an unpaired RR twin. This is independent of the local contour change. MSV v2 §1 explicitly distinguishes the RR potential in the complementary closed field and its separate disk one-point. The latter maintains the fixed charge phase and is not reconstructed by dropping the field strength. D314 and D345 show no ordinary physical one-open D3 RR residue. No quantum proof of the equality of an ordered RR soft limit to the constant complementary potential follows.

The **regular local coincident NSNS/WW auxiliary PCO-jet ambiguity** is eliminated by (1)–(4) under the same sewn projection. The previously computed symmetric section then has zero constant under such matched PCO changes, and the D314 analyticity/Gamma bound carries this isolated source past half order at fixed stubs. This is one concrete part of the D346 soft transfer defect T_H, not a proof T_H=0. In particular the full background modulus derivative generator (ghost-dilaton and source antifields), a globally compatible projected BV measure with all hard insertions, uniformity at exceptional thresholds and the actual finite contact contributions not related by this deformation remain open. One should not count the previously computed Möbius jet or this BRST explanation as two independent physical zeroes.

Reproduce with `python check_d346_soft_contact.py` (SymPy): current residue coefficient, exact vertical primitive equality, arbitrary germ, weighted placements, the contractible-pair homotopy and explicit unmatched retained-state control. It is a verified local algebraic Ward/contraction test, not a new high-point SFT numerical amplitude. No specialist review or outreach.
