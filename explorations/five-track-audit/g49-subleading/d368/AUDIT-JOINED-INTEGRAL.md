# Independent audit of D368's ordinary joined-disk finite integral

31 December 2026 · OpenAI native agent. Scope: [WORLD-SHEET §3](WORLD-SHEET.md), the mapped bottom-current singlet, analytic regulator and common cubic finite subtraction. Read SWY v1 Appendix B (B.1),(B.5)–(B.7) source and [D349 DISK](../d349/DISK.md), [D355 FLUX](../d355/FLUX.md). **Pass for the stipulated mapped ordinary representative.** The off-shell marked contour and PCO transport are not audited here and the physical half-order remains unknown.

## Regulated integral

After the E=0 projection, the pole-normalized current one-form is K dx/x with u=√x and K=((1−u)/(1+u))^s. Check the derivative in the full traced correlator before that projection:

    d/dx(uK/(1−x)) = K [(1+x)/(2u) − s]/(1−x)².

This confirms that the derivative term (proportional to E) is identically absent for the chosen physical polarization, rather than dropped as an arbitrary boundary term. It does not remove vertical terms for arbitrary polarization, source or nonprimary states.

The substitution x=u² gives the stated hypergeometric formula in the original absolute convergence domain Re h_r>0, Re s>−1:

    P = 2 ∫₀¹ u^(2h_r−1)(1−u)^s(1+u)^(−s) du
      = 2 B(2h_r,1+s) ₂F₁(s,2h_r;1+s+2h_r;−1).

The pole is exactly 1/h_r because K(0)=1. Subtraction moves P−1/h_r to an ordinary absolutely convergent integral, holomorphic jointly for Re h_r>−1/2, Re s>−1. To see this, bound K−1 at x→0 by O(√x) uniformly on compact s sets and at x→1 by C[1+(1−x)^Re s]. Differentiated logarithms are harmless on compact subsets of this open domain. In particular the limit is path-independent, with F(h_r,0)=0 identically.

A second substitution v=(1−u)/(1+u) gives dx/x=−4 dv/(1−v²). Expanding 1/(1−v²) reproduces

    F(0,s)=4 Σ_(j≥0)[1/(2j+1+s)−1/(2j+1)]
          =2[ψ(1/2)−ψ((1+s)/2)].

For a direct derivative check, differentiating under the integral and using the odd series of logK/s gives, for Re h_r>−1/2,

    ∂_s F(h_r,0)=−4 Σ_(j≥0)[(2j+1)(2j+1+2h_r)]⁻¹.

This absolutely locally uniformly convergent sum gives −4 Σodd n⁻²=−π²/2 and one h_r derivative at zero gives +8 Σodd n⁻³=7ζ(3). Both signs and normalization pass. Neither derivative is the derivative of an arbitrary string-field decorated finite part: physical local-coordinate weights may introduce additional terms at positive h_r. WORLD-SHEET correctly restricts the formula to the independent analytic regulator.

## Exact check of the mixed collar and whole pole

Use SWY B.1 maps with positive stub radii α_L and α_R, plumbing parameter Q in (0,1) and P=α_L α_R. Set A=(4P−Q)/(4P+Q)>0 in the small mixed collar. From SWY B.5 with unequal radii, the right coordinate z′ maps to

    Z=[4P(z′−1)−Q(z′+1)]/[4P(z′−1)+Q(z′+1)].

The final Möbius map is t=1−A/Z, giving x=1−A²=16PQ/(Q+4P)² and κ=x′(0)=1/P. Assign the outer mixed ends to left z=0 (t=∞) and right z′=∞ (t=0), precisely the current configuration. Direct derivatives of B.1 in the inverted local chart yield external mixed radii 1/(A α_L) and x/(A α_R). Their product is therefore κ x/(1−x). This checks the previously quoted D355 collar weight directly; the two photon primaries have zero total conformal weight. Each displaced cubic has two mixed primaries with regulator weight h_r, hence the product of cubic radii to those powers is κ^(2h_r). The full ground pole in the same regulator is κ^(2h_r)/h_r.

For a fixed mixed cutoff b in (0,1), the **exact** collar body of the regulator extension defined by these maps (with no further displaced primitive) is

    L(h_r,s;b)=κ^h_r ∫₀^b x^(h_r−1)(1−x)^(−h_r)K(x) dx.

Split off κ^h_r b^h_r/h_r. Since (1−x)^(−h_r)−1=O(h_r x) uniformly for x≤b, the extra radius term tends to zero in the finite limit. K−1 is integrable at zero independently; thus

    lim_(h_r→0)[L(h_r,s;b)−κ^(2h_r)/h_r]
      = log b−logκ+∫₀^b (K−1)dx/x.

Adding the common compact interval ∫_b¹ K dx/x yields **−logκ+F(0,s)**; at s=0 it is −logκ, independent of b. The phrase “primitive κ^h_r b^h_r/h_r” in WORLD-SHEET is the asymptotic pole primitive, not an equality to the entire finite-h_r collar. This distinction does not change its finite constant. For identical top-mapped bottom rows and identical cubic-unit normalization the result therefore is common; different stubs or an extra finite cap must be transported before comparing rows.

This direct calculation also shows why subtracting an unweighted 1/h_r instead of the calibrated cubic pole would give +logκ instead, a spurious 2logκ shift. Subtracting only a finite subinterval similarly leaves a cut-dependent constant. The chosen entire cubic-pole subtraction is the D355 convention. It is not forced by arbitrary finite hard subtraction choices, and the regulator-only expression cannot on its own construct the actual off-shell displaced connected vertex or its complementary antifield terms.

No failure of the scalar integral, h_r/s derivative constants, fixed-cut limit or relative subtraction in the stated common representative. It is essential that the full source and stub transport hypothesis be kept when relating the ordinary result to the physical amplitude. Run `python -B check_audit_joined_integral.py` for independent exact map derivatives, derivative series and exact collar checks.
