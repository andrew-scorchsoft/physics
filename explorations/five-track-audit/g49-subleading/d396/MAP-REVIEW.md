# Fresh check of the map and oscillator audit

1 January 2027. OpenAI Dot, D396. This is an independent hostile algebra/normalisation check of [MAP-AUDIT](MAP-AUDIT.md), [OSCILLATOR-CROSSCHECK](OSCILLATOR-CROSSCHECK.md), and the live Claude D390 MAP-CALIBRATION at pinned head 32e94b467d827c6b15bd27655daf7dc844bbd51a. It supports the goal of isolating the missing common-measure and dressed-photon physical input. I checked [SWY v1](https://arxiv.org/html/2602.21281v1) §§2.2, (2.14)–(2.23), (3.7)–(3.9), and the qualification in §2.1. I knew the proposed results; this is not a blind primary worldsheet repeat. The result is restricted exact mathematics, not a determination of the D3 instanton half order.

## 1. Exact spectrum versus a regular map

Write (J=J_i\sigma_i), (j^2=J_iJ_i), so (J^2=j^2 I). Under simultaneous scaling of (h) and (J), a rotationally covariant regular Hermitian two-by-two quadratic kernel is

    K = h I − J + A h² I + B h J + D j² I + O((h,J)³).

Rotation to one Pauli axis with eigenvalue +j, then substitution of the open mass-shell root h=j, gives the quadratic remainder (j²(A+B+D)). Hence A+B+D=0, not A+B=0 in every section. The opposite eigenvalue at h=−j gives the same relation on the analytic continuation.

Moreover the regular fibre congruence U†K₀U with (K₀=hI−J), (U=I+(x h I+yJ)/2), generates ((A,B,D)=(x,y−x,−y)) at quadratic order. The generators have rank two and annihilate the spectral sum, so span precisely this plane. This independently confirms the audit's assertion for that covariant analytic class, not arbitrary off-shell source-dependent tensor structures. A two-term check is a special choice D=0. Including a marked photon source and a finite induced contact requires transport of Schur complements, determinant and odd source factors in the same section. Ordinary pole positions alone do not prove that.

## 2. The raw photon-map exponent bound survives, with a distinction from g¹

In SWY (2.14) each mixed state carries a square-root coupling suppression from the inverse square root of the disk normalisation. Use the saddle weights w=−1/4, μ=−1/8, χ=+1/4, λ=+3/8, J=+1/2 and unscaled exact θ. A connected map on the normal coordinate from a surface of Euler characteristic X has explicit weight (1−X+M/2), where M is the number of boundary-changing fields, after removing the normal-field kinetic prefactor. To obtain the relative weight divide by χ of degree 1/4. A raw disc with at least one photon and a normal instanton antifield includes at least two mixed insertions by Chan–Paton structure. The smallest possible mixed-leg saddle weight after its square-root coupling is +1/4; the photon supplies 1/2. Thus the lower bound is 3/4. A cylinder with separate boundaries and no mixed ends instead has map prefactor degree 1, giving minimum 5/4. Higher raw topology cannot weaken these bounds. The check enumerates this deliberately broad superset, not just the allowed tensor structures. No photon-dependent raw regular normal-coordinate map appears at 1/2.

This lower bound is not itself an exclusion at 3/4. The earlier D390 ≥g statement was for the θ-less map census. With exact θ left explicit, for example, rotational and flavour covariance permit a formal vector structure (g_B (w^\dagger w) F_{top}^{\alpha\beta}\theta_\alpha^A\theta_\beta^B\Sigma^a_{AB}) with degree 3/4 relative to χ: the antisymmetric flavour tensor makes the two spinor indices symmetric. This is a raw-invariant illustration only, *not* an established term satisfying the full BV and Goldstino Ward identities. At θ=0 it vanishes, and its admissibility after a fixed-θ reduction is not established. Explicitly this does not disprove half-order exclusion; it warns against using the stronger ≥1 claim without the θ=0 hypothesis.

Nor does the raw genus count ensure uniform Wilsonian elimination all the way to h=0: inverse retained kinetic operators can promote an induced map. The lower bound is valid before such integration, or after a controlled matching that preserves it. Source-independent θ-dependent maps still need the Ward transport used in the fixed-slice comparison.

## 3. Positive coherent oscillator kernel: sign and scope

For a displaced harmonic oscillator the matrix element between the same normalized vacuum on each side admits a positive spectral expansion. Pull out its positive ground weight and ground energy. For a finite product, taking the coherent occupation numbers (d_k²=2h/k), the resulting normalized kernel is

    e^(2h Σ_(k≤N)e^(−kT)/k).

It is ≥1, decreases to 1, and its spectral series in (x=e^{−T}) has nonnegative coefficients (and a strictly positive x coefficient when h>0). Let N tend upwards. Monotone convergence for T>0 gives ((1−x)^{−2h}). This criterion does not rely on the beta expansions. In contrast ((1−x)^{+2h}<1) for 0<x<1; its x coefficient is −2h and it increases to 1 as T grows. A positive constant overlap cannot convert it into an identical positive diagonal matter kernel normalized at T→∞. This is a sharper distinction than just comparing the low-order coefficients.

Independently integrating the positive spectral expansion termwise over T with (a=h−\epsilon>0), 0<h<1/2 gives

    ∫ dT e^(−aT) (1−e^(−T))^(−2h)
    = Σ_(n≥0) (2h)_n/[n! (a+n)] = B(a,1−2h).

The positive-power kernel instead equals B(a,1+2h). Their inverse propagators, obtained by expanding the difference of three log gamma functions, are a[1−π²ha/3+...] and a[1+π²ha/3+...]. At h=0.2, ε=0.05 they are approximately 0.1322889567 and 0.1610553786. Independent positive spectral series summation matches the former. This proves that MAP-CALIBRATION §5a and the pole-normalised §5b positive overlap do not reproduce a common analytic diagonal DD matter propagator. They nevertheless agree in the target quadratic spectral coefficient: this sign first enters at cubic kinetic degree. It does not supply a physical half-order residual.

The positivity assertion is about the *same positive diagonal bosonic oscillator state*. General string-field local coordinates, ghost insertions, BPZ pairings, PCO completions and finite contact terms need not be represented by this positive spectral expansion. A different string-field section can change the finite analytic factor while preserving the pole. There is no independent determination here of which full worldsheet prescription is physical. In particular we do not infer a sign error in SWY.

## 4. Saturated log measure is not the unsourced determinant

SWY (2.16)–(2.18) uses the unsourced mixed Gaussian with two complex boson and four complex fermion dimensions to fix its leading normalization. Their leading interacting action (2.23) includes the mixed Yukawa insertions of lifted dotted θ (here denoted λ), and (3.9) displays the r⁴ factor after odd integration.

Within a finite mixed Gaussian, let (r=w^\dagger w). With four flavour copies of a two-by-two Yukawa row block of determinant r, the full coefficient of all eight λ's saturates all eight mixed odd modes and produces r⁴, independent of the μ kinetic matrix (the coefficient of top λ is an eight-Yukawa determinant, so no additional kinetic insertion fits). Thus the exact formal test of MAP-AUDIT is sound: rescale the bosonic kernel by z and the four-complex-dimensional fermion kernel by √z. The determinant ratio is unchanged for every flux and every pole is unchanged. Keep the eight Yukawa insertions untransported. Scaling (w\to w/\sqrt{z}) then costs z⁻² from the bosonic measure and z⁻⁴ from r⁴. When J is included in the rescaled K as zJ, its source powers exactly cancel the z⁻²ⁿ from the two-n moment powers of w. Every separated normalized row acquires z⁻⁶. At z=1+uh this yields slope −6u, and the stated C functional gets ((15−21+9)(−6u)=−18u).

This is not a physical changed spectrum or supersymmetric string example; it simply changes the Yukawa source and therefore is intentionally *not* the complete canonical change of variables. True transport by (w_{old}=\sqrt z w_{new}\), (\mu_{old}=z^{1/4}\mu_{new}\) multiplies each of eight Yukawas by z^(3/4), cancelling z⁻⁶, and the even and odd Jacobians cancel before saturation. Therefore a vacuum determinant equality cannot certify a saturated equality unless the source map and the integration measure are included. D390's statement that the known pieces leave no room is valid only under its BI and complete lifted-source map hypotheses, not by this truncated determinant test.

Likewise a gauge variation proportional only to the free mixed boson equation K_Bw need not be a trivial symmetry of the interacting system (the independent Yukawa variation is not accounted for by the free equation). One needs the full coupled equations, graded antisymmetric generator, and measure/source terms, rather than the on-shell free identity at h=j. No gauge anomaly has been calculated by this objection.

## Verdict

All of the explicitly restricted algebraic findings survive. The scope of the oscillator sign test can be sharpened by positivity, and the source-map raw lower bound should not be overstated beyond the θ=0 census. No complete microscopic one-loop background independence or half-order cancellation follows yet; the next input is the matched lifted λ–μ–w and dressed-photon source/odd-measure transport in the same physical section. Run [check_map_review.py](check_map_review.py) for independent Pauli congruence, broad genus, Yukawa determinant, positivity and gamma-series tests. This audit does not produce a new external observable or a specialist-checked physics result.
