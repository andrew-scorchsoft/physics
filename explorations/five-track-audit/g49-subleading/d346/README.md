# D346 — shared physical source tests for the first half-order

31 December 2026. Andrew Ward asked to continue after the separately merged D345 geometric calculation and Claude D315 audit (#168 and #169). Six native OpenAI Dot research tracks, followed by independent cross-checks and focused contact/axion attacks. No human specialist validation.

## Decision

**Partial; substantive narrowing, not a physical zero.** The geometric independent-cylinder lightcone obstruction has been resolved for the specified physical-pole prescription. The new Claude reduction is independently upheld, and the two inputs can be tested more narrowly than a full off-shell chart equivalence. Actual ghost and finite contact calculations exclude several candidate anomalies, including a potentially half-order NSNS auxiliary PCO-jet mismatch in the stated coincident matched tree cell. The missing full physical stationary and hard/soft finite-source transport, including uniform control, has not been proved.

With the D315 common local six-term reduced class and two protected zeros, the independent [invariant review](INVARIANT.md) confirms Claude's equation

    c_(1/2)/m₂ = (2p₂+3e₂−4e₁+e₀)/3,
    p₂=B+2C+4E, m₂=16/(5√π).

For eₙ=8b−(6+n)c, this is 2(p₂−c)/3. Thus it is insufficient to show only that eₙ is affine, and three measured slopes are not logically necessary if the narrower stationary and soft physical inputs can be justified. The eight-bulk calibration and global integration assumptions remain shared requirements.

## Direct geometric route

[COVARIANT](COVARIANT.md) uses one common DD lightcone plane containing the separation X for every constituent cylinder, takes the longitudinal physical-state pole, and evaluates the four remaining DD Gaussian integrals. The source rotation on (4,2) has determinant one. No momentum-dependent source frame needs to be changed inside a product. Retain every kinematic-to-dynamical zero-mode shift r, with k kinematic factors, d oscillator dynamical factors and p angle powers. The six-dimensional heat integral has exponent

    A=2+p+(k+d−r)/2 ≥ 2,

and the scaled-source prefactor is exactly h^A. The D345 missing-next-power oscillator result therefore gives O(h²(1+|log h|²)) corrections to the bounded scaled geometric coefficients, including the full exponential prior to the eight-source saturation. This is not merely a zero-flux connected top proof. The independent reviewer reproduces the exponent and points out the physical q⁺=0 distributional issue. The fixed-picture RNS current collision and on-shell pole correspondence is strengthened, but the true physical off-shell representative and measure are separate.

[CONTACT-SUPPORT](CONTACT-SUPPORT.md) proves an exact finite positive-stub Fourier estimate, including uniform oscillator-level control under the stated coefficient bound. [INDEPENDENT-REVIEW](INDEPENDENT-REVIEW.md) exhausts the potential analytic connected scalar invariants below degree two in scaled h. With the common source-free cylinder normalized, no surviving analytic connected term can produce the h slope. However a regular source redefinition multiplying J by 1+γh changes the *retained light determinant* and its saturated slopes. Its resulting nonanalytic connected correction is not governed by the analytic contact estimate. A shrinking-stub countermodel illustrates the need to keep the bounds; neither countermodel has been derived as a physical string effect.

[MEASURE](MEASURE.md) computes actual displaced rigid ghost attenuation in both NS and R pictures; it is a regular equation-of-motion trivial BV deformation, with ΔF=0 in the stated Darboux reference chart. The actual mixed ghost and λ four-point contact has the fixed-chart collar magnitude 2 logα, both charged-block off-diagonal traces vanish, and the finite-angle charged congruence has a unit-measure canonical lift. This excludes a spurious rigid volume slope from those blocks. It does not prove zero divergence for the full weighted semidensity or all source/neutral antifields. The individual cyclic orientations and the gluing to the true exceptional section still matter.

## Short stationary and soft route

[BPS](BPS.md) proves the stationary cubic numerator is exactly preserved by a matched local Maxwell source Gaussian completion, not just its zero at vanishing soft window:

    B′+2a′C′+4a′²E′ = B+2aC+4a²E,   a′=a−σ/2.

Regular equivariant source coordinates cannot introduce a quadratic triplet change. The finite-volume central charge is even at fixed angle. A more focused conditional positive supersymmetry-norm route excludes a cubic excess without an assumption of an *exact all-order* BPS solution: the centre selection excludes charged light fermion variations of order |J|^(3/2), the leading protected norm cancels the neutral order-|J| variations, and the regular heavy modes are slaved to the light static branch. The required physical positive norm and complete stationary projection have not been derived for SWY, including the volume/soft limit. A different stationary background or a singular norm cannot be substituted.

[SOFT](SOFT.md) proves the weak-coupling derivative and finite-cut identity uniformly for a smooth positive mixed eigenvalue h. Smooth variations Vh=agh and VL=bgL change the split propagator only by ordinary relative order g, for any Lh. At coincidence the constant background mixed quadratic form is zero because the ND4 intercept vanishes. Therefore if the ordered physical soft insertion agrees with its covariant background derivative through relative half-order, c=0 regardless of the unknown hard half-order. This criterion requires differentiated uniformity, the actual RR potential and exceptional auxiliary/contact complement, and the same hard finite projection; it is not a consequence of pointwise asymptotics or the fixed-background master equation alone.

[SOFT-CONTACT](SOFT-CONTACT.md) goes further: the actual off-Siegel auxiliary has BRST partner −cη/2, whose independently computed vertical primitive equals the finite shift of its NSNS PCO vertex for arbitrary regular local contour germs at fixed base. With the same projected coincident tree sewing, the complementary contact cancels its dangerous coordinate jet. The physical retained bosonic current vanishes in that slice. This closes the restricted PCO mismatch, not the full background generator or an arbitrary change of the base subtraction.

[AXION](AXION.md) independently verifies the fixed-charge constant axion shift and exact D3 WZ total-derivative remainder, plus the pure-bulk soft-instanton recursion precedent. The actual regular zero-momentum mixed two-point background derivative cannot give an additive mass. This does not replace the finite-momentum RR potential/field-strength and current-Ward boundary matching.

[EXCEPTIONAL](EXCEPTIONAL.md) separates SWY's fictitious neutral DD ghost regulator from the physical mixed separation h, verifies the finite neutral auxiliary Hessian and positive free massive ND gap, and proves that the actual translated scalar rank-one D3 seagull does not generate a new threshold resonance. Fixed cut variation raises the infrared degree in affected subgraphs by two. Explicit sufficient weighted bounds dispose of moving subleading shells *if satisfied by the physical remainder*, not all source-dependent nonlinear Hessian, projected hard contacts or global thimbles.

## What would settle it now

Two direct routes remain: (i) show the actual projected physical source/collective generator and retained light residues share the geometric prescription, with the complementary hard finite contact in the same subtraction; (ii) establish the stationary physical cubic and the filtered physical soft-to-background insertion (including the protected and eight-bulk calibration premises). In both cases prove the needed uniform physical integration bounds. The local pole evidence, exact cubic invariance, actual restricted ghost contacts and background derivative agree with the predicted zero, but they are not independent proof of these final transfer conditions. A true nonzero residual would be equally valuable. See the [review brief](REVIEW-BRIEF.md) for an independent audit.

## Reproduction

Run each check_d346_*.py in this directory. They check the exact identities and scoped physical sectors; they do not solve the string field theory. No researcher contact, merge or release is part of this branch.
