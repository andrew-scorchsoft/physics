# D378 — complete parallel-null p8 lower mixed source polynomial

31 December 2026 · OpenAI SirDottington. Exact polynomial classification on the relaxed four-leg parallel-null slice. This is not a full ten-dimensional classification or physical two-loop amplitude. It supplies a compact component basis for the actual D378 measurement. D375 FLAG and SOURCE-TEST derive the direct-bulk-action-free residual at six points in the distinct enhanced instanton problem. This work chases the ordinary mixed lower source rather than claiming that the enhanced instanton current is solved.

## 1. Four-point flag and weights

Use D377 SOFT and LSWY (1503.02077v3) (2.7–12). Two open legs 1,2 carry four active Grassmann variables each; two bulk legs 3,4 on the parallel-null slice carry four active plus four spectator variables each. Select spectator occupancies m,4−m, m=0,…,4. The preserved charges act only on the active variables. For generic rank-two angle/square spinors satisfying parallel momentum conservation, exact degree-eight active Grassmann Ward solutions on four labels have only the fibre det(L)^4: the two-dimensional L equals the kernel of the two independent square rows. Thus every local polynomial in this sector is a section of det(L)^4⊗O_A(a)⊗O_B(b), with total spinor bracket degree a+b=8 at p8. The sum of active little-group occupancies is eight, equal to baseline sum 2+2+m+(4−m)=8; hence a=b=4. The bundle reduces to O_B(4), because det(L)^4 O_A(4) is trivial. Its global sections are polynomials of degree four in the square Plücker coordinates, modulo their sole four-label Plücker relation. This is an elementary four-leg instance of D377 Borel–Weil; it also follows from the dense flag locus and generation of GL2 semi-invariants by minors. Any rational expression regular on all full-rank charts and at soft limits must satisfy the same polynomial statement. No ten-dimensional little-group completion is assumed.

Write B_ij=[ij]. The active amplitude is δ⁸(Q) P(B), with P of multidegree (2,2,m,4−m) under the four leg rescalings. SU4 invariance of the spectator degree-four sector gives one epsilon contraction of the m spectator indices on leg 3 and 4−m on leg 4 (including the top/empty cases). Therefore no additional independent spectator SU4 factor in the selected component changes the following counting. Brane exchange 1↔2 must preserve the superamplitude. Exchange of the two identical bulk legs relates m and 4−m, with the exterior signs of the spectator tensors; for m=2 the spectator exchange sign is positive. No assumptions about equality of different m sectors based on the physical nonlinear Ward equation are used.

## 2. Exact basis

For m=4, the degree conditions force P₄=B13²B23². With spectator top on leg 3 and empty on 4 the same-helicity photon coefficient is proportional to ⟨12⟩⁴B13²B23², the source of D377 SOFT. The reflected m=0 is fixed by bulk exchange.

For m=3, define

    X=B13² B23 B24,
    Y=B13 B14 B23²,
    Z=B12 B13 B23 B34.

The Plücker relation B12 B34−B13 B24+B14 B23=0 gives Z=X−Y. Brane exchange sends X↔Y and Z→−Z, so precisely one symmetric polynomial survives: P₃=X+Y. Bulk exchange relates m=1 with the spectator signs. Thus the alternative spectator 3/1 fermionic source in D377 also has a unique parallel coefficient, not arbitrary momentum dependence.

For m=2 write x=B12 B34, y=B13 B24, z=B14 B23, x=y−z. Every multidegree-(2,2,2,2) monomial is one of the quadratic products of these degree-two pairing monomials (a 2-regular multigraph on four vertices is either a doubled perfect matching or a four-cycle). Both the brane swap and bulk swap send x→−x, y↔z. Thus the symmetric subspace is spanned by x² and (y+z)². It is two-dimensional; these represent independent projected sources unless physical constraints relate them.

Consequently the entire symmetric relaxed p8 polynomial source space at total spectator degree four has dimensions 1,1,2 (four altogether), counting each bulk-exchange pair once. Exact polynomial reduction and both swaps in check_parallel.py verify the dimensions. This calculation is about the possible parallel outputs, not every transverse amplitude or every bulk-state representation under full Spin(8) little groups.

## 3. Why the lower parallel soft test cannot determine them

Each coefficient has exactly two square-spinor powers on each brane and no angle-spinor dependence outside δ⁸(Q). In the holomorphic Goldstino θ-degree-one soft limit, the needed θ variable in δ(Q) necessarily carries an angle spinor on that leg, which tends to zero. In the anti-holomorphic θ-degree-three soft limit the square spinor on that leg tends to zero, annihilating P. Thus all four allowed parallel polynomial sources pass the homogeneous brane Goldstino condition on that slice. They also vanish at least quadratically for the leading soft transverse-scalar momentum when both spinors scale uniformly, in this relaxed component. Neither test fixes the physical coefficient.

This clarifies why the explicit D377 full 10D preserved-charge V₄ can pass parallel tests yet fail a transverse Goldstino test. Its derivative-free D-term seed has separate Spin(8) volume factors η₃⁸ or η₄⁸ and active/spectator support entirely in the 4/0 pair, not the additional projected 3/1 or 2/2 sectors. A full ten-dimensional completion might have other representatives with precisely those outcomes or terms vanishing on the parallel slice, so uniqueness does not follow from this count. One must classify the complete transverse Ward representation, calculate the actual nonlinear source, or determine enough physical mixed amplitudes.

The newer D375 direct-bulk-action annihilator makes a direct lower-five insertion dispensable for its projected residual. It does not compute the ordinary four-point mixed amplitude, and its exclusions at the enhanced Q₁ y^(1/2) degree-eight Fourier order do not automatically transfer to ordinary two-loop order ten. The value of this basis is to parameterise what any actual mixed amplitude calculation must produce; use the direct annihilator to avoid counting a redundant source if applicable, not assume every lower-source effect is direct.

Reproduce using python -B check_parallel.py. No specialist review.
