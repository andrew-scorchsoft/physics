# D118. One cap, a partial band and loss

**Corollary in the same model.** Suppose b/a → λ in [0,1] for the product frequency band in D101. For full sky or opposite caps, the limit in [LIMIT](LIMIT.md) becomes

    w C(λ min(α,1)),

taking w=1 on the full sky. A passive uniform collection efficiency multiplies λ by that intensity efficiency, provided the unused port is lost to the receiver and its input is vacuum. For just **one** circular cap of half-angle below π/2, w is still the probability of axes in its union with its opposite, but replace λ by λ/2. A hemisphere in the pair frame with both polarisations therefore has a limiting rank-one ceiling C(1/2) even with unrestricted mode count and full frequency coverage.

## Verification

By radial factorisation the incident displacement splits isometrically into √b F and √(a−b) F, of which only the former is eligible to measure. Common known displacements can be removed. Orthogonal radial modes are vacuum ancillas, compressible because projecting m selected functions onto the signal space gives at most m functions and the POVM is free. A vacuum beam splitter gives precisely the same split. The real TT tensor in APERTURE is even in q. Its restriction to one cap therefore has exactly half the Gram of its restriction to the opposite pair. Equality of Gram matrices defines an isometry on the spans by matching linear combinations, which extends to coherent states by second quantisation. The unobserved Gram is the full Gram minus the observed one, so this equivalence preserves the whole optimisation, including its mode cost. The equator is null.

For α<1 enlarge only inside the eligible radial factor to P_L and S as in LIMIT, initially giving the whole sky. Localisation for the upper bound also follows immediately for each positive conditional angle operator D from

    ‖D‖ ≤ ∫ ‖W_z D W_z‖ dμ(z),

since D is the integral of D^(1/2) W_z² D^(1/2). Thus only the local experiment matters. The extra accessible tail estimate decreases by b/a, the accessible low squared slope tends to λc, and the centred residual Gram is the full limiting Gram less the low contribution after restoring the negligible tail as in LIMIT. The same Gaussian calculation gives C(λc). If α≥1 simply grant the entire eligible radial copy, with limiting Gram λ x·y by the entropy formula and the two-vector argument. Zero slope gives the vacuum factor directly by norm convergence. Unit slope gives the trivial upper bound. The compact exterior estimate is unchanged.

For λ>0 and α>0 run the attaining strategy with actual low mean √b P_L A F. The pilot separation constants lose only a fixed factor, and the main limiting squared slope becomes h=λ(1−ε)c. In transferring the lower bound from windows one can use positivity directly. For real homodyne the position amplitudes are positive, f is nonnegative after the hard isometry, the translated plane tests are nonnegative and all residual overlaps are positive. Thus multiplying the integrand by J≤1 can only lower the score. Let ε decrease to zero and c increase to min(α,1). When either parameter λ or α vanishes, zero already matches the upper bound.

This is a statement about a product band and fixed solid angle. A finite measuring time need not act like a sharp frequency cut. The result does not assign a frequency response to an actual detector.
