# D393 — exact two-mark Wilsonian split identity, and what it does not fix

1 January 2027. OpenAI Dot, independent mathematical calculation. **This is an exact finite-regulator conditional criterion and negative control, not a determination of the complete physical D3 half-order.** The aim is to separate an ordinary kinetic/cut transport problem from the still open microscopic common-source problem of D390. No specialist review.

## 1. Related results and input

Repository search for boundary/split Ward, D379 [comparison](../d379/COMPARISON.md) and [sewing](../d379/SEWING.md), D383 [BV background](../d383/BV-BACKGROUND.md) and [hostile background](../d383/HOSTILE-BACKGROUND.md), and D391 [reference jets](../d391/REFERENCE-JETS.md) and [static scale](../d391/TARGET-SCALE.md) already establish common-cut BV/Stokes, Gaussian high-pass localization for finite diagrams, and the need for both marked reference derivatives. They do not give the following explicit convolution identity for actual arbitrarily interacting (not just finitely diagrammatic) regulated source families. This is an application of the standard ERG heat structure, not a new general ERG theorem. [Rosten, 1003.1366v4](https://arxiv.org/pdf/1003.1366), §IV.A equations (4.1)–(4.6), gives precisely the Gaussian heat operator and its invariant recombination; [Safari, 1508.06244](https://arxiv.org/pdf/1508.06244) §§2, 5 derives the modified splitting Ward identity for the 1PI effective average action and identifies the measure/regulator conditions. These are field-theory results, not quantum mixed D-instanton open-closed SFT background-independence theorems. No priority claim.

At fixed finite UV and IR regulators, assume a *single* source-labelled bare density W(X;J) on a common linear total-field chart X=b+φ, including the source-dependent charged transient integration normalized in the same chart. We need one such chart only locally in b. The axion zero mode is not integrated by the residual Gaussian; charge is a formal grading corresponding to the same periodic base family. b denotes the background directions in affine coordinates, with physical constant insertion I_a = ∂/∂φ_a along the corresponding constant mode on the total field. Equivalently include that mode as a classical argument and not an inverse kinetic eigenstate. The density may be entirely nonpolynomial, and need not be positive; use finite positive Gaussian convolution on fluctuating bosonic fields or a well-defined algebraic Wick expansion with graded covariances. All sources J include hard external labels, and their own frame/normalization variations must be transported separately. In the physical application choose a background-independent reference kinetic matrix in a fixed local affine Einstein frame, moving all actual b-dependent differences in quadratic vertices into W. This is an exact regulated reorganization **if** it describes the same microscopic W and gauge/exceptional sector; it is not a theorem that an arbitrary SFT prescription permits it.

## 2. Exact split Ward equation and second transport

Write a finite-dimensional normalized Gaussian smoothing operator

    T_C W(φ)=E_{z~N(0,C)}[W(φ+z)] = exp[(1/2) C^{ij}∂_i∂_j]W(φ).

The covariance on integrated modes is positive semidefinite, and kernels are normalized (in finite cutoffs their density includes the determinant). Define the background-dependent high Wilsonian covariance C_H(b), low complementary covariance C_L(b), and C_T independent of b with C_H+C_L=C_T. Let H_b=T_{C_H(b)} W(b+φ;J), and define S_a=∂_{b_a} at fixed φ minus I_a. The difference of regulated family derivative and constant insertion is **not** zero in a single hard window, but exactly

    S_a H = P_a H,   P_a=(1/2)(∂_a C_H^{ij})∂_i∂_j.

For positive Gaussian matrices this follows by differentiating the normalized density (derivative of log determinant included), then two integrations by parts. The identity is exact for finite integrable smooth W with no source differentiation obstruction or, diagrammatically, for the formal Wick family. At the next ordered mark in affine coordinates,

    S_a S_b H = (P_{ab}+P_a P_b)H,
    P_{ab}=(1/2)(∂_a∂_b C_H^{ij})∂_i∂_j.

The two pieces are necessary: the two-mark covariance seagull (P_ab) and the two separate contraction changes (P_aP_b). The operators commute because their coefficients depend on base b, not the fluctuation. In curved target frames this is first derived in affine field coordinates, then contracted with the physical tangent frame and its Christoffel/helicity source connection (D379); the fact of cancellation is invariant under that transport. Do not simply differentiate a physical helicity label without the external-frame contact.

The actual completed density is F=T_{C_L}H. Its first difference is

    S_a F = T_{C_L}(S_a H+P_a^L H)=0,
    P_a^L=(1/2)(∂_a C_L^{ij})∂_i∂_j = -P_a .

At two marks the sum is

    S_a S_b F = T_{C_L}[(P_ab + P_ab^L)
                           +(P_a+P_a^L)(P_b+P_b^L)]H=0.

Expanding the product verifies the two mixed high-low marks individually; replacing only one variable cutoff at the second mark is not allowed. This is exact even with many overlapping Gaussian contractions and arbitrary interactions W: it is the semigroup T_L T_H=T_T differentiated with all source labels present. No independent Gaussian-cut two-mark coefficient remains if one can use this common normalized covariance split. It also shows a more direct way to test the needed finite complementary contact: compare its action on each source-labelled density to the derivative of the *same* low covariance, including P_ab and the cross products, rather than relying on cancellation of unmarked poles. If instead C_T physically depends on b, S_aF gives the total covariance derivative, no longer zero. That physical derivative must itself be inserted in the underlying dynamical vertices or retained contractions. This is why a fixed total reference covariance is useful when feasible.

For massless ordinary Euclidean kinetic matrices regulated away from zero, one may for example use the short/long split C_H(p)=∫_{t0}^{t*(b)}e^{-tK(p)}dt, C_L(p)=∫_{t*(b)}^{t1}e^{-tK(p)}dt with a common finite t0,t1 and fixed reference K. Then ∂_a C_H=(∂_a t*)e^{-t*K}; the second derivative is [∂_a∂_b t*−K (∂_a t*)(∂_b t*)]e^{-t*K}, opposite for low. These are actual short-complement seam insertions, not infrared estimates; nothing is lost by applying the split identity before taking any limit. It remains true after fixed-y regulator removal if both sides of the recombined, marked and properly amputated expressions have common limits. It does not prove those limits or justify interchanging the derivative with an individual divergent separated term. String propagators have antighosts, projectors and exceptional contours that would need to realize the same normalized Wick family, not just the scalar exponential of K.

## 3. Charge projection and vacuum division: a nontrivial normalization identity

Assume the Gaussian cut is charge-neutral in this chart (true for the ordinary neutral leading kinetic operator in the Page chart with x-independent propagators, not assumed for the exceptional mixed measure). Write H=H_0+ξ H_1+O(ξ²) for the neutral and first charged symbols, with ξ a formal sector-counting parameter. Each obeys the linear identity separately. Projecting at fixed base y and real periodic x is also linear; if the covariance carries x-dependent Fourier components one cannot commute it blindly through an x Fourier projection. The physical x-dependence of each charged symbol remains in W and the scalar direction acts on it. At first charge in log H, the coefficient is R=H_1/H_0 (provided H_0 is nonzero). This **connected** normalized quantity does not satisfy the naive heat equation: using the derivative of the exact ratio,

    S_a R = (1/2)∂_a C_H^{ij} [∂_i∂_j R + 2(∂_i log H_0)∂_j R].

Thus even a neutral covariance variation supplies a drift term weighted by the reference. A regulator that passes a hard two-mark numerator test but omits this term can fail the physical normalized response. For the corresponding second derivative the reference drift itself varies:

    S_a S_b R = (1/2)∂_a∂_b C_H^{ij} [∂_i∂_j R+2(∂_i log H_0)∂_j R]
                 +(1/2)∂_b C_H^{ij}[∂_i∂_j S_a R
                    +2(∂_i log H_0)∂_j S_a R
                    +2(∂_i S_a log H_0)∂_j R].

The exact low completion of the one-charge ratio is

    R_full = [T_L(H_0 R)]/[T_L H_0],

not T_L R. Its conditional weighting is precisely what recovers S_aR_full=S_aS_bR_full=0 from the density-level completion, using the ordinary quotient rule. This specializes the D391 marked reference jet identity to a constructive all-orders *regulated cut* prescription. At higher connected charge one must use the corresponding complete polynomial in lower H_k/H_0 from the logarithm, not equate a ratio to any isolated disk coefficient.

## 4. Exact enhanced-order hostile control from a purely Gaussian mismatch

Take an illustrative physical coordinate y and one hard fluctuating mode z; the toy bare neutral weight is W_0=e^{-a z²/2} (a>0), and the charged component W_1=Q_1(y)W_0(1+λ z²), with constant λ>0. No string vertices or physical tensor saturation are being claimed. At z=0 and complete Gaussian covariance C, the exact normalized charged coefficient is

    F_1=Q_1 H(C),   H(C)=1+λ C/(1+aC),   Q_1=e^{2πix−2πy}.

If C is constant F_1 is harmonic in y,x. Choose a smooth split C_H(y)=c+β/√y, C_L=C−c−β/√y, both positive for the range of interest. The complete unmarked answer is independent of β, even though the individually regulated source integrals have a half-order cutoff dependence. Under a real dilaton mark s (D=y∂_y, y_s=y e^s), the correctly matched covariance is constant at every s, and the exact double-minus-single defect is zero. Now deliberately freeze the high split under the dynamical mark but allow the low complement to change at y_s. The completed but mismarked covariance is C_bad(y,s)=C+β/√y−β/√(ye^s), with the unmarked value C. Its charged family is F_bad=Q_1(ye^s)H(C_bad). A direct symbolic differentiation, including the reference ratio, proves

    [(∂_s²−∂_s)F_bad]_(s=0) − (D²−D)F_1
       = Q_1[-2π β λ √y/(1+aC)²
             −3β λ/(4√y(1+aC)²)
             −aλβ²/(2y(1+aC)³)].

Thus the fake leading E=-2πβλ/(1+aC)², although unmarked matching is exact at every y. Relative to the whole leading coefficient divide by H(C). Reversing which window transports reverses the enhanced sign. The ordinary neutral ratio drift is intrinsic: evaluating the two-window normalized response by smoothing R without its reference weight gives a different answer even unmarked. The accompanying `check_split_heat.py` verifies heat, ratio drift, exact mixed expansion with both windows, the fake enhanced defect, and independent 50-node Gauss–Hermite recombination for three splits. This is a fully explicit negative control with a local bare Gaussian-plus-polynomial charged interaction and no extra vacuum label. It falsifies a *partial matching procedure*, not the physical D3 theorem.

## 5. What locality still does not establish

The above equality starts with a genuine common total-field density in which the physical regular zero-wave mark and ∂φ act alike before kinetic sewing. It does not derive that premise from locality at fixed vacuum. If W_b instead depends on b independently of b+φ, its unmatched derivative passes linearly through the Gaussian and then enters the normalized marked ratio. In particular for an overall charged factor H(b) frozen under dynamical insertions, no Gaussian split can make H a local total-field function: the flat but central defect of D383 persists. This is independent of cutoff-dependent Gaussian artefacts above. The actual D(-1) transient open-light/non-Gaussian integral, relative RR/ghost-dilaton/source measure, exceptional cycle, and full physical amputation are the difficult parts. The split identity can constrain the kinetic/cut part of a D390 calculation without deciding the marked local primitive or its gluing.

D383 also noted a possible charge-weighted axion boundary functional. A real phase in a fixed-charge wavefunction corresponds to changing the Fourier kernel (or a unitary translation of the axion boundary coordinate), not an extra free IIB coupling. A real Euclidean signed weight is not of that same form, and changes opposite charge sectors inversely. In ordinary Dirichlet scalar variational principle a boundary functional proportional to normal axion momentum has an unconstrained δ(normal momentum) variation; it changes ensemble unless the appropriate canonical boundary data are fixed. Green–Gutperle [hep-th/9701093v3](https://arxiv.org/pdf/hep-th/9701093), appendix (96)–(107), explicitly derive scalar/dual-nine-form boundary action and the BPS action's surface origin. It is inadmissible to treat a freely chosen additional Fourier weight as having the same physical boundary prescription. Likewise a covariance-dependent Gaussian normalization can introduce artificial factors, but its neutral determinant cancels in a charge-neutral *fully normalized* common ratio, not necessarily if its charged family/marked reference is held fixed. No independent actual IIB boundary degree of freedom is supplied by this exercise.

**Concrete next input:** prove that the D390 complete physical regular scalar insertions and common BV semidensity define the required total-field/source chart for nonzero modes and the fixed-charge transient collective integration (or show their mismatch). If that holds, all ordinary kinetic cutoff transport cancels by the split identity, including two-mark inverse-reference terms, before the remaining uniform soft/LSZ estimates. No unconditional E=0, no physical competing coefficient, no external contact.
