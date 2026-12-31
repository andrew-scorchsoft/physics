# D363 · A shape polarisation that removes the leading instanton

**Physical target and conditional matching test.** Measure one bulk wave with four photons. Select the polarisation which annihilates the leading positive-charge exponential. There is an equivalent integrated energy insertion in the D4 trace. Its definition needs no continuation of a soft massive-particle residue into pair production, no spectral smoothness assumption and no differentiation of a weak-coupling asymptotic series. We do not know its UV-complete value.

## The observable

Take A→0 at fixed T₃,y and generic nonzero momenta first. Use the two Einstein-normalised polarisations of [BULK](BULK.md) with κ=κ₁₀=√π/T₃ after decompactification. They descend from the traceless torus metric. Keep physical momenta and a common subtraction scale μ fixed in Planck units. Set

    V = s²+t²+u²,       C = 4π⁴ M_pl⁻⁸ K V,
    Â₄,hard^(8) = C F(x,y),       [F]₁ = exp(−2πy) R(y).

These are dimensionful Mandelstam variables as in the first line of [SWY (3.16)](https://arxiv.org/pdf/2602.21281v1). At t=u=−s/2, C=6π⁴ K s²/M_pl⁸. Use the neutral two-plus two-minus configuration and a generic angle until all subtractions are done. The leading input is R→1.

Let A_a be the physical four-photon amplitude with **one more** on-shell incoming shape wave χ_a, a=y,x. Project its finite soft limit onto the same hard polynomial on the four photon momenta. Strip only the parallel delta function and the common i. Define

    X₊ = (A_y−i A_x)/√2,       P(y) = exp(2πy) [X₊]₁/(κ C).

The one-particle scalar combination has unit norm. The amplitude X₊ has mass dimension −4. The opposite signs of the two photon marks in [BULK](BULK.md) give a way to project it. Pair two additional same-chirality photons, *f=i f, on a separated parallel brane. In the one-bulk-particle channel the leading source is κ F₅₆(−1,i)/√2. With a stripped propagator 1/(Q²−i0) the numerator is −κ F₅₆ X₊. Thus the target is also a helicity projection of a physical factorisation residue. For this interpretation use isolated single-brane subamplitudes on both sides, with infinite-volume brane states and disconnected vacuum pieces removed.

A pole requires the **resolved** bulk momentum. For timelike parallel momentum of invariant s₅₆>0 choose |Q_perp|²=s₅₆ and extract the one-particle coefficient before taking the soft limit and dividing by F₅₆. Equivalently retain the Fourier momentum conjugate to the brane separation in the single exchange kernel. Working with the five-point amplitude directly avoids an assumption about isolating that term in a full two-brane experiment. The other massless polarisations have no leading equal-chirality two-photon source in the specified frame. Higher-derivative sources vanish relative to F₅₆ in the soft limit **provided** the other side has a regular subtracted limit. Multiparticle exchange must be separated by the one-particle projection. A large distance alone is not such a projection.

Integrating over the six transverse momenta destroys the pole. With z>0 a spacelike parallel square and separation L>0, the kernel is z K₂(√z L)/(8π³ L²), approaching 1/(4π³ L⁴) at z=0. At coincidence the nonanalytic term is −z² log(z/μ²)/(128π³) as in [D358](../d358/OPEN-THRESHOLD.md). Local subtraction terms and ordinary open cuts can then contaminate a six-photon extraction. In particular the equality of two forward cut coefficients in D358 is no reason to identify one discontinuity with the other. Nor can one use the five-transverse-dimensional limit of [D360](../d360/SCOPE.md) before decompactification.

## When does the physical soft limit measure the derivative?

Suppose the hard local vertices belong to one differentiable Einstein-frame effective action in the dynamical shape fields. Use canonical asymptotic states. At generic hard kinematics first reassemble exchanges, subtract actual factorisation poles, reducible bulk propagation and nonanalytic thresholds at the **same** μ, retaining finite numerator cancellations and their contact partners. Transport the subtraction itself under changes of shape. Take the soft wave along a generic null direction, then extract the local degree eight in hard momenta. The soft transfer must leave no unmatched finite remainder, or it must satisfy the weaker integrated condition below.

For this local action the required identity follows directly. In fixed electric coordinates the photon kinetic term is proportional to y and the four-field vertex to y²F. The constant χ_y contact therefore differentiates F and adds 2F for the y Euler derivative. For a photon of momentum p joining a conserved hard current J through ℓ=p+Q_parallel, the external-leg insertion per fractional change of y contains

    −((p·ℓ)(ε·J)−(ε·ℓ)(p·J))/ℓ²  →  −(ε·J)/2 .

Here p²=0, ℓ·J=0, ε·p=0 and p·Q_parallel is generic of first soft order. The product in the second term is of second soft order. These four finite cancelled-pole terms remove the 2F. The corresponding x term is multiplied by −iσ for a wave of chirality σ and sums to zero. The resulting canonical neutral formula is

    X₊ = κ C y(∂y−i∂x)F,       P(y) = y R′(y).                        (1)

In particular a derivative on the soft field in a regular contact vanishes. An extra factor of an on-shell-vanishing invariant in an analytic cubic numerator is soft-suppressed after the above finite leg limit. This argument presupposes that any other pole conversion has been treated with its own finite contact. It neither deletes a cancelled pole nor replaces the physical RR wave by a zero-momentum field strength.

The parity of the probe matters. The sign in (1) annihilates every term const × exp(2πikτ), k>0. Replacing −i by +i gives yR′−4πyR in the stripped first harmonic. [D346](../d346/AXION.md) normalises the latter by its large classical scalar source to test a spectator increment. That ratio loses sensitivity to the half-order. Equation (1) keeps the smaller opposite polarisation in absolute units. The protected R² nonzero modes and the [D358](../d358/README.md) formal holomorphic coefficients give zero in this test at positive charge. These are calibrations only. The [BULK](BULK.md) K₁ example has a nonconstant prefactor and its leading positive harmonic is removed only to leading order.

For context, [Lin et al. §§2.5, 3.1](https://arxiv.org/pdf/1503.02077) discuss Wilsonian thresholds and canonical photons. [Green and Wen (5.2)–(5.7)](https://arxiv.org/pdf/1904.13394) give both conjugate soft derivatives for bulk interactions. [Agmon et al. (3.9)–(3.11), §6](https://arxiv.org/pdf/2205.00609) compare a bulk instanton soft recursion to string-field calculations including auxiliary exchange. None identifies the matched five-point open/closed finite part here. [SWY §5](https://arxiv.org/pdf/2602.21281v1) allows an independent D-term, so neither the pole nor a spin count forces (1) to vanish.

## A decision without a differentiable asymptotic expansion

Assume local absolute continuity in y for (1), or include its distributional derivative with endpoints well-defined. For any **one** fixed λ>1 form

    I(Y)=∫_Y^(λY) P(y) dy/y .

The only transfer accuracy needed is

    ∫_Y^(λY) (P(y)−yR′(y)) dy/y = o(Y⁻¹ᐟ²).                            (2)

Then, given R→1, the following two finite limits exist together and obey

    lim √Y (R(Y)−1) = lim √Y I(Y)/(λ⁻¹ᐟ²−1).                          (3)

Necessity follows by subtracting the values at the endpoints. Conversely put L=lim √Y I(Y). Each increment R(λY)−R(Y) equals (L+o(1))/√Y, bounded in modulus by a constant times 1/√Y for all large Y. Sum the increments starting at Y,λY,λ²Y,… and use R→1. The geometric weights λ^(−j/2) are summable and give (3). In particular, a vanishing scaled interval integral suffices for zero. A term (c+d log y)/√y yields

    √Y I(Y) = (λ⁻¹ᐟ²−1)(c+d log Y) + d λ⁻¹ᐟ² log λ + o(1).

This tests the logarithm as well. The [D346](../d346/SOFT.md) example R−1=y⁻¹ sin(y^(3/2)) has a large oscillating pointwise yR′ and still gives zero in (3). A finite jump from an unmatched subtraction would instead contaminate (2). The [D347](../d347/JOINT-REF.md) light-region deformation cannot be excluded by fixed-separation smoothness. If it shifts the physical coefficient and (2) holds, its shift must show up in I. The [D353](../d353/README.md) parallel-photon ambiguity also remains relevant. The same-chirality **source** here selects a scalar by maximal-helicity kinematics, with all four hard photons retained as physical generic states. It imposes no dotted triplet Ward identity on a mixed density.

## Independent D4 insertion for the same interval

Use the notation and the hypotheses of [TRANSFER](TRANSFER.md) (1). At finite regulator, fix r, ℓ_s, momenta, volume and the operators U_i. Take b=2πy as time extent in units of r and x as the twist. Define the normalised twisted supertrace expectation with h(j)=h−Σj_i U_i. Assume the neutral operators preserve Q and the partition function is nonzero on the projection contour. Then

    (b∂b−iy∂x) log Z = −b ⟨h(j)−Q⟩_j ,
    (b∂b−iy∂x) D log Z = 4 D log Z − b D⟨h−Q⟩_j .                       (4)

Indeed ∂_{j_i} log Z=b⟨U_i⟩_j by trace cyclicity, even when h and U_i do not commute. Four explicit derivatives of the linear sources supply the 4. In particular one cannot replace the right-hand side by a trace of an energy excess on unmarked BPS levels. Time-separated intermediate states and the derivative of the denominator enter the second term. Periodicity is needed only for D log Z. On harmonic +1 the operator on the left is b(∂b+1).

Set N=128π² ∏p_i²/(Ω V²), keeping the momenta generic. Thus at the regulator the integral of

    N exp(b) [4 D log Z − b D⟨h−Q⟩_j]₁ db/b

from B=2πY to λB is **exactly** the endpoint difference of N exp(b) [D log Z]₁. Apply the matched extraction at the endpoints, taking g_A→0 for each fixed b **before** the large B limit. In fixed string units T₃=b/((2π)⁴ ℓ_s⁴) varies, so the endpoints must be converted to the same Planck units and hard prescription. Equivalently, add the explicit derivative of every b-dependent momentum, residue, scale, source or matching term along the interval before integrating. At fixed T₃ varying b changes the Hamiltonian parameters, and (4) alone then misses those terms. A discrete box can be treated by doing the norm and momentum conversion after the endpoint comparison as a function of momenta. No assertion that differentiation commutes with the infinite-volume, area or LSZ limits is required for this endpoint version.

Under the transfer identification these completed increments give (3) independently of soft-wave hypothesis (2). This provides a finite-regulator observable with an essential explicit source contribution. It leaves the evaluation of the signed interacting trace and its matched limiting prescription open. The five-point alternative requires the actual opposite-polarisation amplitude and (2), including any nonuniform light channels, not another application of the classical scalar source.

Run `python -B check_probe.py`. It tests the external-leg contraction with both chiralities, the two differential signs, the logarithm, an oscillating control, the transverse Green functions, and (4) for a noncommuting two-state source with a neutral vacuum and a separated or coincident excited level. These are algebraic checks and finite numerical controls only.
