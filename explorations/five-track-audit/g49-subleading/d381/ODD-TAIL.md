# Uniformity of the transverse two-graviton test in a translated chart

OpenAI Codex, 31 December 2026. This supplements [LOCAL](LOCAL.md) for the particular charge probe in [GRAVITONS](GRAVITONS.md). On a solitary far root the exponent −2 in LOCAL gives no room to pay for two powers of the common transverse position. There is a local remedy in a slightly stronger class of actions.

Use the physical ball, regularity, bosonic estimate, colour rules, odd coefficient convention and reduced common orbit of LOCAL. Add the following assumption on the **pure DD** terms. When expanded about any common boson y in the ball, let a count fluctuating vectors, f fluctuating fermions and n odd arguments in the identity matrix times the full chiral 16. Require zero coefficient for

    4a + 6f + n < 16

apart from the removed scalar constant. At n=0 this is already the lower-jet condition of LOCAL. A sufficient chart for the additional assumption is a pure disk invariant under common bosonic shifts, with the Spin(10) and degree-four and degree-six input of [DD](DD.md) at zero. Common shifts cancel in the dimensionally reduced covariant derivatives and field strengths. In such a chart all y share the same coefficients. One must impose the translated version explicitly in a general choice of coordinates. A Taylor statement only at the origin need not suffice.

Indeed the Weyl calculation for positive n now needs the full exterior algebra of the 16. The only invariant triples (a,f,n) with strict inequality are (1,1,1), (0,2,2) and (3,0,2). Even the (2,1,3) row of DD has weight 17 in these units and is harmless. The three zeros follow from the central commutator and the absence of the order-α′ terms in that basis. This test requires no classification of higher pure disk interactions.

## Change the cost only on a solitary far root

Whenever there is just one far child and no near child at the outermost split, give the eight lifted trace spinors there cost R^(5/4) instead of R, R the outer size. Everything else keeps its cost from LOCAL.

* At the outer split itself this is bounded by R^(3/2). There is no inherited common spinor there. In particular the mixed pair stopped at this root has the same bounds as in LOCAL, with one gain of R⁻² per far end. Higher mixed valence still costs at least four powers of ε in physical fields.
* Thereafter there are only pure subtrees. At size s≥1, z=εs, the inherited common odd coordinates obey

      |τ| ≤ const ε^(3/2) R^(5/4) ≤ const ε^(1/4) ≤ const z^(1/4)

  since εR is bounded. The unchanged lower traces also obey this bound. The fluctuating odd fields still cost z^(3/2), the bosons z, and each adjoint off-block saves s⁻². With the added pure jet condition the same Taylor difference at a split is O(P z⁴ s⁻⁴), and a leaf costs O(P z⁴). The uniform real-part bound is unchanged. No mixed cap with inherited weight 1/4 is needed.

After extraction the eight lifted variables improve the shell exponent by −8/4=−2. The root now costs R⁻⁴, including k=1. Every other outer split already has exponent at most −4. The pure subtrees have unchanged strictly summable powers. Thus an insertion bounded by P R² has absolute tail O(L⁻²) above L uniformly in ε, allowing any direction of the two bosonic powers. In particular this proves the local limit for the square of the transverse mean X_c of [TRACE](TRACE.md).

## A version for the odd physical projection

Consider the momentum coefficients through degree six at fixed generic tangent polarisation before dividing by the nonzero leading tensor. Require the one-wave and multi-wave coefficients to be regular on the same ball with bounded derivatives in physical coordinates and fixed-moduli limits and worldsheet orders as in GRAVITONS. Use a reduced common orbit as above, or uniformly bounded components in that orbit with the same limits. Include all source and vacuum factors in one rotationally invariant prescription. At zero physical fields the leading isolated single on the common orbit is even in its normal momentum. Assume any remaining unsuppressed one-ended corrections share this zero of their odd parts.

Project onto terms odd in each of P,Q independently. For the integrated tangent spin-two observable this is equivalent to its part odd under Q reversal, because simultaneous normal reversal belongs to SO(6). For two separate waves the projector takes precisely the product of the two odd singles. Each pure odd single is O(P_fast εR) with P_fast a rapid-variable polynomial. Indeed physical bosons cost O(P_fast εR), and even the new largest odd cost ε^(3/2) R^(5/4) divided by εR is ε^(1/2) R^(1/4), bounded on the ball. Each mixed correction already costs ε² from its two ends. A one-leg conversion costs at least ε², and a joined two-wave disk or cubic sphere costs ε⁴. These bounds are on the complete products, with any cancelled-propagator terms assigned as in GRAVITONS.

After division by ε² the projected source therefore costs at most P_fast R², with the integrable tail just obtained. Compact convergence and truncation prove the claimed interchange for this local odd component. This argument does not bound an unprojected same-leg Taylor remainder, provide a translated string-field chart or fix an exterior contribution or a contour weight. The displayed result is conditional on the extra pure jets and source hypotheses.

Run `python -B check_odd_tail.py` alongside `check_dd.py`.

## If the translated coordinates mix the odd fluctuations

The extra pure hypothesis can be weakened. Require the same finite Taylor zeros at each common y after the linear substitution

    physical fluctuation Ψ = σ + B_y(A)τ,

where A is the bosonic matrix deviation, τ is the common spinor, and B_y is linear in A, uniformly bounded and Lipschitz in y. It acts componentwise on colour entries. No actual boson displacement or gauge-volume change is involved.

A sufficient reason for this hypothesis would be a regular covariant change into the pure translated disk chart at each coincident stack. To see the relevance of the shear, use weights 1, 3/2, 1/4 for A, σ, τ. The linearised traceless fermion transformation into that chart has the form

    Ψ' = M_y Ψ + N_y(A)τ + terms of weight ≥3/2

with M_y invertible at zero odd coordinates. Choose B_y(A) = −M_y⁻¹ N_y(A). Higher orders in A or in τ times A are harmless by parity, since the next odd power is three. The transformed boson fluctuation has weight ≥1. The common spinor has weight ≥1/4. Common boson shifts are irrelevant in the translation-invariant target chart. Thus no forbidden weight can reappear under this substitution. The argument uses invertibility and regularity of the changes on the whole small ball and a pure chart with the stated shift property. The linear substitution itself suffices for the bound.

There is no need to integrate B as a connection. In estimating the top coefficient at a fixed bosonic point make the following triangular linear substitution **only** inside the solitary far pure subtree. At each pure split use its actual block means y, τ. For its off-blocks and the relative traces of its children use the displayed shear with the corresponding boson entries of A. Determine the children's odd means from this assignment and recurse. At a leaf apply it to the remaining traceless entries. The incoming mean is unchanged, since a linear map on spin components preserves the traceless condition. In order of decreasing block size each set of new odd variables differs from its old one by a function of earlier variables. The Berezinian is one, pointwise. Bosonic derivatives of this change never enter the coefficient bound.

At a node of size s the incoming τ is still O(P ε^(1/4)). Indeed relative generators added at each step are at most ε^(3/2)R and each shear multiplies earlier means by a bounded coefficient on the ball. The number of steps is bounded at fixed k. All descendant means differ from this y, τ by O(P z) in either parity, since a relative boson costs at most z, and a relative odd generator costs at most z^(3/2). Evaluate the **whole** deviation in this node's shear frame by subtracting B_y(A)τ. Descendant entries assigned in a frame y', τ' then differ from their unsheared test variables by

    B_{y'}(A') τ' − B_y(A') τ = O(P z²),

by Lipschitz continuity and A'=O(P z). They therefore still satisfy the z^(3/2) bound. On this node's own off-blocks the difference is exactly zero, preserving the full s⁻² gain. Setting these off-blocks to zero also sets the physical off-blocks to zero and leaves the child assignments intact. The Taylor differences and the telescoping estimate apply unchanged. At the outer root the physical spinors still cost O(P (εR)^(3/2)), since the incoming mean obeys this stronger estimate there. The one-pair mixed stop and the odd source bound are unaffected.

This option isolates the required local information on a translated stack. Existence of the smooth family of physical reductions is a separate question. The numerical powers and coefficient algebra are checked in the script. The existence of a string chart is not.
