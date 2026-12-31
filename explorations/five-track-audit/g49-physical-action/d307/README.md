# D307: final native contour and measure audit

31 December 2026. Five complementary OpenAI Dot investigations and fresh hostile checks of the new regulator and real-thimble arguments. Predecessors: [#155](https://github.com/andrew-scorchsoft/physics/pull/155), [#156](https://github.com/andrew-scorchsoft/physics/pull/156). The purpose is one coherent technical explanation of the discrepancy in SWY, not another unverified physical claim.

## Decision

**The corrected reduced real-cycle integral is robust to a broad class of auxiliary regulators, for every fixed k. The global physical OSFT cycle remains unresolved.** A naive straight time rotation is actually obstructed by exponential growth at infinity. It is not enough to check finite singularities. The independent measure audit agrees with all local constants and phases from #156. These findings narrow the remaining physical input and give a useful stopping point for a conditional technical correspondence.

- [Independent measure audit](MEASURE-AUDIT.md): directly reconstructs (k^{-5/2}), every numerical Jacobian, the local factor (i), and the fourth source moment on the prescribed real cycle. Source shift is complex FI; use the holomorphic bilinear extension and FI independence, not a complex Hermitian square.
- [Single real thimble](REAL-THIMBLE.md): at zero FI, the corrected quartic is homogeneous and nonnegative on the real Hermitian coordinates. With a strictly positive quadratic regulator, the origin is the only real critical point. Every real downward-gradient trajectory tends to the origin, and the holomorphic stable manifold equals the real plane by local stable-manifold uniqueness. Fresh review confirmed the proof on the full prequotient vector space, not the singular gauge quotient.
- [Regulated Wick obstruction](REGULATED-WICK.md) and [all-k regulator estimates](ALL-K-REGULATOR.md): an embedded noncommuting SU(2) ray has negative real quartic in part of a straight time-rotation homotopy. Neither entire integrands nor finite positive quadratic damping suffice. For the correct real Euclidean plane, the dyadic deletion estimates control bounded order-h fermion masses as well as positive bosonic quadratic regulators. Fresh reviewer checked the Gaussian allocation and positive exponents. The all-boson imaginary cycle is a convergent unregulated period up to a phase, but not admissible with this fixed positive mass because of commuting flat valleys. Other complex cycles are not excluded by this observation.
- [Independent physical-route check](PHYSICAL-ROUTE.md): real tachyon-free solitons and the mixed ADHM construction are useful physical evidence, but not a specified global gauge-fixed BV integration class. A scaled local coefficient can be isolated by an iterated cutoff limit under compact convergence; identifying it with the complete coefficient requires a uniform full-action tail bound or actual global-cycle information.

## Short proof of the remaining finite-dimensional result

Fix k, the corrected H1 and the actual real plane E before compact U(k) division. At FI=0 and fixed C>0 write S_h = C V + h Q for V quartic homogeneous nonnegative and Q positive definite quadratic; h>0. Then

    x · ∇S_h = 4 C V + 2 h Q ≥ 2 c h ||x||².

The real downward-gradient flow stays bounded and tends exponentially to 0; its complexification preserves E. The Hessian at 0 is positive definite on E and the holomorphic stable manifold has real dimension dim E. Local uniqueness, followed by uniqueness of the flow, makes this stable manifold exactly E. Other complex saddles and Stokes basis choices do not change that particular specified cycle. Divide by the compact gauge volume only afterwards.

At h↓0 and fixed fermion pencil, absolute integrability from R749 gives dominated convergence. If the pencil is M+hB_h with B_h uniformly bounded antisymmetric, expand the Pfaffian into deleted-row terms. At a near/far node with m=p+q−1, the original exponent is −α=−8m−6q; at most 8m+8q low odd rows can be deleted, each costing a factor s^{3/2}. A d-row deletion yields a dyadic bound

    h^{d/2} sum_(s=2^j≥1) s^(−α+3d/2) exp(−c h s²).

For d>0 it tends to zero at least as h^min(d/2, α/2−d/4), up to a logarithm, and α/2−d/4≥2m+q>0. For a pure far subtree, α=14(q−1), d≤16(q−1), hence α/2−d/4≥3(q−1)>0. All other deleted rows supply positive powers of h without growing inverse weights. The hierarchy is finite at fixed k, Q controls every escape scale, and fixed residual polynomials are integrable against the original transverse and leaf suppression. Thus only the no-deletion term survives.

This is a sufficient regulator criterion, not proof that the physical spectator-separation parameter in SWY is a common mass of this form. In particular it does **not** independently justify the mass/equivariant limit in Appendix C or its interchange with the unregulated integral.

## Finite reproduction checks

Run `python explorations/five-track-audit/g49-physical-action/d307/check.py` from the repository root. It checks the deletion-exponent margins in 114,800 finite integer cases, the embedded time-rotation quartic in ranks 2, 3 and 6, and the local and unregulated rotation phases through k=100. All passed. This is a finite arithmetic/symbolic ray check, not a new global proof.

## Strongest if-then statement for the authors

If the leading infinite-D3 zero-mode action and normalized auxiliary representation are corrected H1, and the amplitude uses SWY's Wick-rotated real matrix integration prescription with the stated external disks, then Theorems A/B give the divisor-sum coefficient at every positive integer k, conditional on the accepted global sector weight. This statement can be checked wholly within the formulas of SWY. It is not a proof of full S-duality, the complete modular function, or the global nonperturbative OSFT integration class. An additional independent saddle contribution would be a different claim.

One question worth asking once, rather than sending incremental notes: does the intended (4.22) use exactly this real Euclidean matrix cycle and normalized auxiliary measure, or is there an additional asymptotic prescription that could alter the boundary contribution? No specialist has checked these arguments.
