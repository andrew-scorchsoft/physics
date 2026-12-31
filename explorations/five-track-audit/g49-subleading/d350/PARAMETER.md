# D350 addendum — leading RNS/NSR gauge parameter and reflection sign

**Result:** the candidate free flat-background closed gauge parameter really is a BRST-closed small-Hilbert-space state of the required weight, ghost number and canonical type-IIB pictures. Its two halves can reproduce the same physical charge normalization. This justifies the reflection cancellation in the stated symmetric horizontal representative when the disk sewing preserves that normalization and the same orientation. It does not reconstruct the interacting quantum parameter or the full sewn form.

## Free BRST test

Write J_A=e^{-φ/2}S_A and Y=c∂ξ e^{-2φ}. Using SWY [2602.21281v1](https://arxiv.org/pdf/2602.21281v1) (A.24–29), h(e^{qφ})=−q(q+2)/2, h(S)=5/8, h(c)=−1, h(∂ξ)=1. Thus h(J_A)=3/8+5/8=1, h(cJ_A)=0 and h(Y)=−1+1+0=0. Both cJ and Y are weight-zero primaries at zero momentum.

To check Q(cJ)=0 explicitly, cT and bc∂c cancel by the usual weight-one-primary identity Q_conf(cW)=(1−h(W))c∂c W, with W=J. The supercurrent OPE ψ(z)S(0) has at worst z^{-1/2}, whereas e^φ(z)e^{-φ/2}(0) is z^{+1/2}; ∂X has no pole at zero momentum, so there is no residue from the ηe^φ G term. The b e^{2φ}η∂η term has c contraction z^{-1}, φ factor z^{+1}; again no pole. Total derivative in j_B has no contour residue. Therefore Q(cJ)=0.

For Y use W=∂ξ e^{-2φ}, a weight-one primary; the same cT and bc∂c terms cancel. In ηe^φ G the possible η–∂ξ double pole is multiplied by z^{+2} from the φ OPE, so the OPE is regular. In b e^{2φ}η∂η the worst simultaneous contractions b–c and ∂η–∂ξ give z^{-1}z^{-3}, exactly offset by z^{+4}; there is no residual simple pole. No other term in the SWY current has a residue. Thus QY=0. Both states are killed by η_0 since ∂ξ has no ξ_0, and killed by b_0 since their only bc oscillator is c_1, with {b_0,c_1}=0. No claim of invertibility of generic picture-changing cohomology at zero momentum is needed.

The two closed states are
```
Λ_L=(cJ_A)⊗Ȳ       [RNS: picture (−1/2,−1)]
Λ_R=Y⊗(c̄J̄_A)       [NSR: picture (−1,−1/2)].
```
Each has total G=1: G(cJ)=1, G(Y)=1−1=0; ∂ξ increases picture by one so Y has picture −1. Both satisfy b_0^-Λ=L_0^-Λ=0 separately (also b_0^+Λ=L_0^+Λ=0). Since the two factors are separately BRST closed, (Q+Q̄)Λ=0 with either signed tensor-product convention. The standard GSO projection for Y is that of the NS identity after picture change; the Ramond factor has type-IIB chirality. This explicitly checks the free kinematical conditions of MSV (1907.10632v2) rather than importing a heterotic state unchanged.

The attached PCO X_0 on Y equals I/4 in SWY's convention (A.28), as calculated from its ghost OPE in D345/D346. Each half has one such factor; calibrating their common coefficient through the matter charge descent removes this identical 1/4. For the moving local parameter with co-moving PCO, descent of the opposite chiral identity is zero, and b_{−1}(cJ)=J. Exchanging the even Y with the other chiral factor introduces no independent Koszul sign. In a common phase convention for the two currents we can therefore choose the free parameter Λ^0=4N(Λ_L−iΛ_R), whose two physical contour charges are N(Q−iQ̃) before doubling. The normalization N need not be determined for a homogeneous zero. This is the preserved dotted combination of SWY (2.21).

## Reflection check and what it proves

On the common dotted DD boundary SWY's preserved combination implies Q̃=−iQ after doubling in the same charge convention. With compatible conventions for the chiral spin cocycles and the oriented BPZ pair, the image of the second current appears with coefficient (−i)(−i)=−1 relative to the first. In the restricted horizontal calculation of ANNULUS, the half arcs are parameterized by z=e^{±iφ}, 0<φ<π, both starting at +1 and ending at −1. The angular b descent gives dz or d z̄, not a further independent minus sign: the differential already incorporates the reversed arc. For the symmetric sequential subtraction there, each half primitive is −log² z and gives +π². Thus the representative's pair cancels as π²−π². The spin/tensor conventions and orientation are common assumptions, not a derivation of the full BRST boundary gluing. In particular opposite local endpoint radii shift the residual log term, and mixed boundary-changing cocycles, nonhorizontal PCO walls and exceptional contacts still require transport. Do not interpret this as a regulator-independent quantum trace or use it to set physical q=0.

## Quantum qualification

[Sen 1501.00988v2](https://arxiv.org/pdf/1501.00988v2) §6 (6.2) explicitly constructs the leading heterotic gauge parameter from c times a picture −1/2 dimension-5/8 spin field. Section 6 extends the principle to RNS and NSR type-II sectors, and §4.4 describes their picture-changing maps. It does not provide the above explicit type-II tensor representative; that is checked directly here for the free CFT. More importantly, (6.1), (6.3), (6.6–7) require the corrected parameter in the interacting vacuum, including the projected zero-mode state solving the residual BRST equation. A free cohomological representative does not give those higher corrections. In MSV's open–closed theory the brane sources, quantum same-order partition terms, and source-dependent compensating open transformations must also satisfy the relevant Ward identity. The free equality of relative current normalizations supplies a boundary condition on that construction, not its solution. The leading CFT identification is now explicit; the annulus physical contraction and common finite subtraction remain open.

Reproduction: check_parameter.py checks the displayed weight, picture, ghost and OPE-power arithmetic (not the full BRST or interacting parameter).
