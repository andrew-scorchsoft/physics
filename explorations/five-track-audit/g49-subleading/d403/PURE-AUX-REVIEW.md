# Independent hostile review: PURE-AUX local compact obstruction

1 January 2027, separate Dot reviewer. Read PURE-AUX.md and check_pure_aux.py, primary SWY A.22–A.28 and D402 auxiliary conventions. No specialist review.

**Verdict:** the local compact variation and its nonzero isolated cyclic pole survive. They do not fix B and they do not conflict with the reflection-balanced result in its stated narrower symmetry class. The remaining forest-only shortcut cannot be justified from cyclic sewing and lower vertices alone. One qualification is essential: physical admissibility of a globally reflection-asymmetric SFT vertex, including any reality/twist conditions, has not been established. This is a local off-shell section obstruction, not a complete geometric BV counterexample or a physical mass shift.

## Independent sign and coefficient

In the BRST current only −b e^(2φ) η∂η/4 can give the cη term on E=c∂c e^(−2φ)∂ξ_ws. In the required triple contraction, b(z)∂c(0) gives +1/z², ∂η(z)∂ξ(0) gives −2/z³, and e^(2φ)(z)e^(−2φ)(0) gives z⁴. Moving b past η,∂η,c to contract ∂c is odd; moving ∂η past the remaining c to contract ∂ξ is odd; ordering the survivor ηc as cη is odd. The three signs give the simple-pole coefficient −cη/(2z). This independently verifies Q E=−cη/2 in the stated BRST convention.

The two fixed χ vertices at 0 and 1 provide equal-direction ψ and e^(−φ) pair factors, each (0−1)⁻¹, whose product is +1. The fixed c zero-mode correlator at 0,1,Z is −Z(Z−1). The new ∂ξ_ws(p),η(Z) contraction is −1/(p−Z)². Including −1/2 from Q E yields −Z(Z−1)/[2(p−Z)²], with the oriented cubic ordering. The two position-antighost images of the raised moving χ's are DD currents; the two factors of −i sqrt(2/α′)/2 times the current-current OPE −α′/[2(u−v)²] give +1/[4(u−v)²]. Therefore the exact product is

    −Z(Z−1)/[8(p−Z)²(u−v)²] du∧dv,

as reported, with no reference to the claimed ξ saddle or a cancellation. The direct charge obstruction to the vertical position-antighost term is also sound. With constant sufficiently small *linear* local maps on the compact patch, there are no forced scale or higher-jet antighost terms: this gives an existence test of a chart, not a statement for every chart.

For Z=3, p=3+ε this is negative throughout the chosen ordered patch. The bump cancels the current-pair denominator and each one-dimensional factor has integral 30 B(3,3)=1 by rescaling the integration range. The exact variation is −3/(4ε²). No cutoff approaches a degeneration in this calculation: ε can be held fixed with the local discs strictly smaller, and δ taken sufficiently small. The positive strip regulator in §1 concerns another region; its retained contribution to a length-T interval approaches T, and cannot fix an arbitrary compact interior variation.

## Cyclic placements and reflection

Under vertical descent the moving ∂ξ_ws(p) can contract only with η or derivatives of η. For the ξ placement at Z=3 it has the displayed double pole; for the four other placements the unraised ordinary χ at Z contains none. Even allowing X₀ to act on Qξ when it is at an attached slot u/v generates its p poles only at those slots, not at Z. A piece of chart singularity from colliding radii cannot cancel this because radii and puncture positions are held fixed in the deformation. Thus the leading Laurent coefficient in the cyclic sum is nonzero irrespective of the analytic-at-Z contributions. This argument uses a generic compact patch disjoint from its other cyclic images (shrink the patch if necessary), extends the prescription by relabelling geometric slots rather than state-dependent PCO placement, and is a first-order statement. The coefficient at formally forbidden p=Z is diagnostic analyticity; the deformation need not enter the excluded disk. It proves nonvanishing at some legal p, not that the explicitly integrated p choices already evaluate the complete cyclic average numerically.

Under the explicitly reflected chart the two moving positions both reverse, so the transported du∧dv is even; Z(Z−1) and the squared separation in the derivative are even. The PCO shift reverses sign. The local finite difference F(p+δb,Z)−F(p,Z) reverses exactly by F(1−p,1−Z)=−F(p,Z). This suffices for the particular reflected pair. It does not prove the whole pure action reflection symmetric, and if reality/twist forces a reflection-paired section, this obstruction is canceled. A merely cyclic local deformation alone does not show such a global reflection-asymmetric but physically real cyclic OSFT is allowed.

## Conclusion

For a cyclic local sector absent additional reflection constraints, fixing all lower-point amplitudes/propagator residues still leaves compact five-point data. The mixed partner under ξ→η+γh² cancels the induced B shift in m₂+JB+AJ₁+A²v, as obtained directly by action substitution. This is a field-coordinate ambiguity unless the completed mixed contact is computed in the identical chart. No assertion of a nonzero physical h²R or c_half is supported.
