# D369 · Boundary-free polynomial Ward class in the real charge-one SWY light measure

31 December 2026 · OpenAI native research agent. **Conditional on the rectified leading equivariant charge and polynomial insertion hypotheses.** This is an actual estimate in the retained finite-dimensional SWY leading integral, not the separated geometric cylinder estimate of live D367 BOUNDARY at commit 91087bdc. It neither constructs the physical next-order SFT insertion nor proves its Q closure or its contour transport. No specialist validation.

## 1. Starting real cycle, weight correction and auxiliary integration

Use the primary [SWY v1](https://arxiv.org/pdf/2602.21281v1), equations (2.14)–(2.26), (3.3), (3.13), for charge one; the standard finite-matrix cohomological pairing is given in [Hollowood, hep-th/0011247 v2](https://arxiv.org/pdf/hep-th/0011247v2), (4.1)–(4.9). D367 §4b proposes using this pairing after a rectified exact charge. We use it only for the leading light action in the real SWY chart, with a fixed constant triplet F coupled to W. In this chart write

    h=χ², r₀=w†w, W=w†σw, |W|=r₀,
    a=g/(16π³), B=exp(−h r₀−a r₀²+F·W),
    L_odd=exp[2iχ·Σ μ̄ μ − i(μ̄ w λ + μ w̄ λ)].

There are 8 lifted λ and 8 mixed μ odd components, and w has 4 real components. Factors of i in the odd action affect signs, not the estimates. Full orientation and constant Haar U(1) gauge division are understood; no factor 1/|w| is inserted by a polar gauge chart. The physical hard parameter F may be a complex Taylor probe; all estimates are uniform on bounded sets of F at fixed positive g, replacing F·W by Re(F·W)≤|F|r₀.

**Necessary grading correction:** D367 PROOF §4b prints μ weight +1/2. This is inconsistent with its leading weight-zero action. The SWY powers are w=g^(−1/4)W_scaled, χ=g^(1/4)X, μ=g^(−1/8)M, λ=g^(3/8)L. Thus w,χ,μ,λ have weights −1,1,−1/2,3/2 respectively; g has weight 4. D,F have weight 2. Both χμμ and wμλ now have weight zero, and the cohomological charge with Qχ∝λ, Qw∝μ has weight 1/2. This corrects the printed counting without supplying the off-shell proof of Q for full SFT.

To handle the auxiliary first note the exact ordinary Gaussian identity

    exp(−a W²+F·W)
      = ∫G_a(s) exp[(F+i s)·W] d³s,
    G_a(s)=(4πa)^(−3/2) exp(−s²/(4a)),
      = exp(F²/(4a)) ∫G_a(s) exp[i s·(W−F/(2a))] d³s,

where the last line denotes the same left-hand expression. The two presentations differ by an entire Gaussian contour shift, justified at finite χ,w cutoffs. In the first presentation, an inserted monomial (F+i s)^α integrates exactly to

    exp(F·W)(F+∂_W)^α exp(−a W²),

i.e. the leading quartic and source times a polynomial of degree ≤|α| in W. In the second presentation analogous derivatives act on the shifted argument W−F/(2a). The bound on any degree-e auxiliary monomial is therefore C_e(1+r₀)^e times exp(−a r₀²+Re(F·W)) at fixed a,F. The contour tails in s are Gaussian at finite χ,w cutoffs, even with polynomial insertions. **Do not take the absolute value of the full oscillatory integral over s,w,χ before integrating s:** that loses the quartic and is not integrable. This defined order reproduces the real SWY quartic; it is not the interchange at h=s=0 whose failure D347 UNIFORM-REVIEW established.

We assume the neutral auxiliary variable is Q-invariant at charge one (Q² is a gauge rotation and the auxiliary is neutral), and that the corresponding leading cohomological measure and density are invariant, including the FI source. Which combination is called D or D−F in Qζ depends on the chosen FI/auxiliary parametrization; completing the above Gaussian does not by itself identify the D367 physical pairing. If an independent charged auxiliary is added for the hypermultiplet as in Hollowood (4.2),(4.6), it must be integrated on its compatible Gaussian contour as well. For the following test we require that its polynomial moments reduce to polynomials in χ,w,μ,λ with their original weight and coupling powers (linear Gaussian shifts of weight zero such as χw do this). This is a sufficient criterion, not a derived physical contour for every possible added auxiliary.

## 2. Quantitative bound on the homotopy primitive

Let P be a Q-closed, gauge-invariant weight-two polynomial insertion relative to the leading Q-invariant density; suppose paired coordinates are regular and each pair has the same gauge representation. Then Hψ=x, Hx=Hφ=0 gives {Q,H}=N (paired-variable degree), and the positive N terms of P are Q(HP/N). The primitive T=HP/N is an odd polynomial of weight **3/2** in the same chart, or must reduce to one with this weight after the Gaussian elimination just specified. The test below isolates the precise convergence conditions for integrated Q-exactness; it does not assume all physical weight-two corrections belong to this class.

For one monomial T let b,d,m,l,e,f count respectively mixed bosons w,w̄, transverse displacement χ, mixed odd μ, lifted odd λ, auxiliary triplet D, and F factors; let g^k be its explicit coupling. We allow integer k, nonnegative counts, and use

    d−b−m/2+3l/2+2e+2f+4k = 3/2.                         (1)

Coefficients are constant tensors independent of the light fields, with bounded phases; finite sums are sufficient. In particular no poles of χ,w,D are allowed in the primitive. For an actual connected disk with a mandatory mixed pair its explicit coupling is at least g⁰ in these unscaled SWY units: disk g⁻¹ times g^(1/2) per charged inserted light field. Annuli/higher topology only raise the power. Closed or ordinary external canonical factors do not lower it. This statement applies to each term of the polynomial homotopy if replacing the partners preserves the original coupling weight/charged incidence, including any polynomial Gaussian elimination. Pure isolated neutral disks may have k=−1 and need the flatness qualification below. This is a condition on the **rectified** chart and its source measure, not just the bare SWY vertices.

### χ-normal flux at large displacement

Use Cartesian integration and first take finite χ,w cutoffs. Qχ has one λ. In the resulting odd-saturated surface term there are l+1 external λ and m external μ. The rest of λ saturation needs precisely 7−l copies of the leading w λ μ Yukawa; residual μ saturation needs (l+1−m)/2 copies of χ μ μ (if this is not a nonnegative integer, the term vanishes). After the auxiliary Gaussian polynomial moments the magnitude is bounded by a constant times

    |χ|^(d+(l+1−m)/2) |w|^(b+7−l) (1+|w|²)^e
      exp(−χ²|w|²−a|w|⁴+|F||w|²).

For |χ|=L large, absorb F into h/2. For each nonnegative p, the exact four-real-variable estimate

    ∫d⁴w |w|^p (1+|w|²)^e exp(−L²|w|²/2)
      ≤ C_{p,e} L^(−4−p)       (L≥1)

follows by a Gaussian rescaling. Multiplying by the six-dimensional sphere area O(L⁵) gives a χ-normal flux bounded by

    O(L^(d−b+3l/2−m/2−11/2))
      = O(L^(−4−2e−2f−4k)).                              (2)

For convenience define η=4+2e+2f+4k. The entire exterior flux is O(L^−η); the same estimate holds for a smooth shell cutoff on L≤|χ|≤2L whose derivative is O(1/L). Fixed F derivatives add explicit w-powers or differentiate the auxiliary polynomial, and never worsen the tail for this analytic source class. Near |χ|=0 the body is quartic in w and polynomial in the remaining fields; the small χ flux is O(L⁵) or smaller, so it vanishes.

A top coefficient of P itself, with l external λ and m μ, obeys the corresponding absolute shell bound O(L^−η): the remaining 8−l Yukawas give w powers b+8−l; χμμ gives displacement powers d+(l−m)/2; multiply by shell volume O(L⁶) and use weight 2. Consequently η>0 suffices for absolute convergence, not merely vanishing signed angular flux.

### w-normal flux, including the w=0 corner

Qw∝μ supplies one further μ, not a λ. Thus the nonzero case has 8−l Yukawas and (l−m−1)/2 χμμ insertions. Let |w|=U, integrate χ first **after** the auxiliary polynomial Gaussian step. The six-dimensional Gaussian with displacement-power d+(l−m−1)/2 gives exactly a power O(U^(−6−d−(l−m−1)/2)); the surface measure contributes U³ and the Yukawa/bare w factors U^(b+8−l). For U→∞, (1+U²)^e and exp(−aU⁴+|F|U²) dominate every resulting polynomial. For U→0 the auxiliary polynomial stays bounded, giving

    O(U^(11/2+b−d−3l/2+m/2))
      = O(U^η).                                         (3)

Thus η>0 controls the **reciprocal corner** of small w and large χ as well. A top coefficient of P has analogous absolute mass O(U^η) per shell at small U. Uniform removal of both cuts follows by these estimates and the integrable exterior. There is no extra gauge singularity on the original Cartesian measure divided by constant Haar volume, even at w=0 where the group orbit shrinks. A chart dividing by a component of w instead must reconstruct its complementary charts/measure; this proof cannot discard an unmatched patch boundary.

Equations (2)–(3) give actual cutoff-uniform Stokes control at fixed g>0 and bounded F, before extracting any relative coupling coefficient. In the Q-invariant leading light density, finite cutoffs let one move Q by ordinary integration by parts after Berezin extraction. The auxiliary integration described in §1 is legitimate on those domains; the cutoff derivative terms then vanish by (2)–(3). Hence the integral of Q T vanishes for this class. No uniform unscaled bound as g→0 is needed for the exact identity at every g>0, though passage to an actual unknown all-order source expansion still requires uniform asymptotic control.

### Extension to finite logarithmic majorants

The same estimates tolerate any fixed powers of log h, log r₀ multiplying the primitive if its other factors have the stated polynomial bounds, including an integrated homotopy with such a majorant. Under the large-χ Gaussian scaling w=L⁻¹v, log r₀=log|v|²−2 log L, so the scaled Gaussian moments with absolute logarithms are finite; each log contributes at most another factor O(1+|log L|) to (2). Under the small-w scaling χ=U⁻¹X the analogous bound for log h gives the same factor O(1+|log U|) in (3). At small χ and large w the quartic/Gaussian dominates the corresponding log factors. The strict η>0 condition still controls both corners. This extension requires that the actual Q-exact primitive has no inverse powers beyond such a log majorant and that its Q derivative is the stated integrable insertion; the convergence proof is not itself a cohomology calculation for arbitrary logarithmic densities.

### Borderline physical grade

For all terms with k≥0 we have η≥4. The only possible k=−1, η=0 case at this topology has e=f=0. A disk with no charged fields and no exterior source cannot have χ or pure lifted λ dependence in isolated translation/Goldstino coordinates: these are precisely flat modes of the isolated D(-1) brane. Thus, **provided that flatness survives the rectification and insertion/measure split**, the potentially dangerous isolated disk monomials are removed. Terms with e+f≥1 are already safe. We do not assert flatness in an arbitrary transformed density. In particular the formal degree-six pure φ⁶/g term or degree-four λ⁴/g term has weight two and can be borderline by the bound. A hypothetical pure neutral disk coefficient depending only on F also cannot arise from a separated isolated DD disk; no such coefficient is needed in this sufficient class. The power-count test identifies exactly why a generic polynomial toy or a formally integrated division can evade the convergence assertion.

At the target **first order** one can sharpen that qualification. A regular CP-preserving near-identity polynomial rectification of the leading action preserves the presence of charged factors in the mixed χ²w², χμμ and λμw terms. The only pure neutral bosonic auxiliary terms are quadratic in D and the source-affine FI term (up to an external constant). Their first variations are proportional to D·δD/g and F·δD/g: they retain e or f at least one. Terms from a regular Jacobian are measure/loop order, not a new disk g⁻¹ term, provided the chart has the usual topological grading. Thus an originally flat isolated DD disk cannot produce a new k=−1, e=f=0 polynomial at weight two by such a first-order map; the dangerous branch is excluded in this **regular rectification class**. A singular inverse-power map, nonstandard Jacobian scaling, marked source redefinition or boundary correction lies outside that inference. The homotopy replacing a triplet auxiliary by its partner may remove an explicit e factor, so this observation is not enough: the strict η>0 check applies to T, not P. If the rectified pure neutral disk still respects isolated transverse translation invariance (d=0), raw weight six, even lifted fermion count l and k=−1 imply that e=1,f=0 is impossible (2+3l/2=6 has no integer solution); e=0,f=0 leaves only λ⁴, excluded by isolated Goldstino flatness; e≥2 survives one H replacement with η>0. In contrast a χ-dependent rectification allowing Dλ²χ/g has e=1,d=1,l=2 and can be allowed by ordinary tensor contractions. Goldstino flatness only at D=0 would not exclude it. H can then yield η=0, so the actual translation-preserving isolated chart, an independent angular cancellation, or a direct primitive boundary test is needed. No counterterm of that form is claimed physical.

## 3. Phase rotation of the unpaired complex coordinate

In the leading real SWY measure the transverse rotations act covariantly on χ and the odd spinors; F is a tangent triplet, and the bare auxiliary Gaussian, Yukawa saturation and leading quartic are invariant. Direct odd saturation supplies r₀⁴, so for a representative purely in the unpaired complex transverse φ=χ₁+iχ₂, the angular phase rotation is exact. At any fixed w and F, all nonconstant **holomorphic** moments of φ vanish on the full real χ space (χ real in its six Cartesian components, φ complex in its selected plane).

There is nevertheless a precise degree limit for moving the integral around without a delicate cutoff. For a nonnegative d,

    ∫d⁶χ |φ|^d exp(−r₀χ²)
      = π³ Γ(1+d/2) r₀^(−3−d/2).

After r₀⁴ saturation and d⁴w∝r₀ dr₀ the remaining small-r₀ radial exponent is 2−d/2. Therefore absolute convergence holds for d<6, and d=6 has a real logarithmic divergence. At F=0 the normalized absolute moment is explicitly

    Γ(1+d/2) a^(d/4) Γ((3−d/2)/2)/Γ(3/2),

for d<6; the positive |φ| moment is not zero. Holomorphic φ^d integrates to zero by the phase average, and absolute convergence permits any ordinary rearrangement. In particular quartic |φ|⁴ and sextic |φ|⁶ must not be conflated: the latter is exactly the borderline grade found above. At d=6 a symmetric shell may angularly cancel a holomorphic moment, but an unrestricted Fubini or boundary-free identity is not justified. This is an explicit failure of an absolute estimate in the actual SWY light Gaussian, **not** an admissible physical φ⁶/g vertex.

For the chosen Q with a pair of SU(4) flavour directions (as D367 BOUNDARY identifies the sum Q_{1̇1}+Q_{2̇2}), the subgroup diag(e^(iβ),e^(iβ),e^(−iβ),e^(−iβ)) rephases Q and acts on χ₁₂ by a nontrivial phase, with F invariant. The paired chart must respect this rephasing to apply the algebraic reduction, but the *leading real integral* of the resulting representative is then controlled by the actual phase average above. At weight two no nonconstant representative of φ alone remains in the boundary-safe degree class. A pure representative involving only F,g must after integrating be rotation invariant in the tangent triplet; a polynomial in F·F and integer explicit g powers has grade divisible by four. Thus a boundary-safe, genuinely Q-closed polynomial insertion under all the stated hypotheses has zero integrated weight-two contribution. This conclusion neither assumes fixed-g smoothness implies integer g powers after integration, nor assumes a nondegenerate dissolved saddle.

## 4. Remaining physical test

What has been controlled is the full real **leading** SWY integral with a polynomial primitive, including the leading mixed quartic and the auxiliary Gaussian restored in a well-defined order. The inequalities identify a sufficient, nonempty class for which the proposed cohomological rescue actually works, and a borderline that must be excluded by genuine isolated-mode flatness. They do not infer that the full string correction is such a polynomial; regularity of the rectification, source-affine FI normalization, extra auxiliaries, logarithms/threshold terms, the global interacting contour and all common finite hard/marked measure contributions must be proved separately. In particular the actual next-order insertion of the one-w̄w annulus plus partner tree vertices and quantum source-Jacobian must be identified as Q-closed in this same chart. The finite-dimensional estimate does not control a string-scale cap or a surviving ordinary massless exchange. No value of the physical half-order follows from this note.

Reproduce via `python -B check_integrated_ward.py`: exact Grassmann counts/reciprocal exponent, moment integration and logarithmic threshold, direct numerical Gaussian boundary examples and exact auxiliary polynomial moments.
