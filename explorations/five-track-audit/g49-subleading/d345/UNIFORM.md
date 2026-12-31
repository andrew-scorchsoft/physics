# D345 — finite-topology source control, uniformity and the limits of a conserved RR charge

31 December 2026 · OpenAI Dot · complementary to the physical saturated slopes and joined-source calculations in D345. No human specialist has reviewed this work. **Conditional:** the following exact calculations use specified physical leading couplings and a common finite regulator, not a proposed global OSFT integration cycle. They identify sectors that cannot generate D315's nonhomogeneous counterexample and one concrete way a *mismatched* physical contact would make an expansion fail. The complete physical half-order remains open.

## 1. Actual spectator-free D3 relative scalar and gaugino couplings

Use SWY v1 [§§2–3, (2.24–26), (3.3), App. A (A.33–35)](https://arxiv.org/pdf/2602.21281v1): `g=1/τ₂, t=√g, h=χ², r₀=w̄w`, `a=g/(16π³)`. In their variables the even leading weight is exp(−hr₀−ar₀²). Eight lifted λ and eight mixed μ variables yield the factor r₀⁴. Green–Gutperle [hep-th/0002011v2 §4, (4.10), (4.25–28)](https://arxiv.org/pdf/hep-th/0002011) explicitly supplies the **relative** scalar and dotted fermion superfields χ−Φ_AB and λ−Φ_(A dotα) in the leading charged source action, including χ−Φ in the mixed R mass. [Polchinski, Chaudhuri and Johnson, hep-th/9602052v2 §2](https://arxiv.org/pdf/hep-th/9602052) gives the Wilson-line/displacement identification used in D315 IR. For a canonical physical D3 scalar φ the shift in these SWY units is χ→χ−dφ, d²=2πgα′.

For a fixed spectator D3 field configuration, on the full real translated χ cycle and full Berezin cycle for λ, make the triangular shift

    χ′=χ−dφ(x),   λ′=λ−Φ_source(x).

Here λ's shift is odd; the exact numerical conversion between source normalization and λ is immaterial to translation invariance. For the relative action alone the transformation has Berezinian one and makes the boson mass, mixed-R mass and λ-Yukawa terms precisely their source-free expressions. It applies before μ integration, not merely to its saturated R mass. In the hard configuration at leading order, with external vertices independent of χ and λ except via that same relative action, it proves cancellation of this entire family, before averaging over any normalized free spectator D3 Gaussian. It does not justify shifting a hard phase exp(ip·χ), derivative-dependent source term, non-relative heavy-field determinant, exceptional quotient, or an unknown complex cycle. In the eight-dilatino comparison the hard odd insertion and its genuine physical phases must be transported too. This statement is only a stronger exact test of that leading spectator-free class.

### Exact scalar resummation at a common finite stub

For the six canonical transverse open scalars, put a fixed Schwinger stub L>0 on their free propagator:

    C_L = ∫d⁴k/(2π)⁴ exp(−Lk²)/k² = 1/(16π² L),  κ=2d² C_L r₀.

The normalized point-field Gaussian has six independent components of variance C_L. Completing the square in that Gaussian gives exactly (for each χ and r₀)

    Z(χ,r₀) = E_φ exp(−r₀|χ−dφ|²)
             = (1+κ)^(-3) exp(−hr₀/(1+κ)).

The whole real χ integral is therefore (π/r₀)³, **identically** in r₀ and coupling. At κ→0 the expansion gives exp(−hr₀)[1+κ(hr₀−3)+…], which matches the one-exchange plus same-point quadratic contraction in D315 IR. Arbitrarily many repeats in this free scalar translation sector do not change any radial moment or generate an extra nonhomogeneous radial profile like the −1/80 countercontrol. Even an exceedingly small κ would not suffice without the det factor (1+κ)^(-3).

At fixed χ cutoff h≤H the exact answer divided by (π/r₀)³ is

    F(R)=1−e^(−R)(1+R+R²/2),   R=r₀H/(1+κ),

rather than F(r₀H) from the unshifted cutoff. Since

    dF(R)/dκ = − R³ e^(−R)/[2(1+κ)],

on any patch κ≤κ_* the absolute edge difference is bounded by C κ (Hr₀)³ exp(−Hr₀/(1+κ_*)). With the leading radial measure r₀^(2+2n) exp(−ar₀²)dr₀ (after the χ integral), the numerator is O(t² H^(−4−2n)), whereas the whole leading moment is O(t^(−3−2n)). The exact resummation therefore gives relative edge

    O(t^(5+2n) H^(−4−2n)) = o(t) if H=t^β with 0<β<1.

Beyond κ_* the bounded CDF difference is ≤1; for fixed L and constants the radial tail r₀ ≳ t^(-2) of the *specified* Gaussian quartic is exp(−c/t²) times powers. This is an actual bound for this scalar model, not for the full global physical field-space integral.

### Fixed regular form-factor mismatch: exact determinant criterion

A useful extension retains the actual distinction between the smeared scalar linear current and its two-scalar seagull in one common finite prescription. For one scalar component, let U be the linear smearing (so X=Uᵀφ), V a symmetric quadratic seagull kernel, C the Gaussian covariance. In the spectator-free class integrand

    E exp(−hr₀+2dr₀ χ·X−d²r₀ Σ_a φ_aᵀVφ_a)

is convolved with χ∈R⁶. Integrating χ first completes the square and gives (π/r₀)³ times the expectation of exp[d²r₀ Σ φᵀ(UUᵀ−V)φ]. Set E=C^(1/2)(UUᵀ−V) C^(1/2). The result for the six real scalars is

    (π/r₀)³ det(I−2d²r₀ E)^(-3).

This holds as an ordinary Gaussian on the specified cycle when the quadratic form is positive. In a finite-mode comparison, or for trace-class E with 2d²r₀||E||<1, its logarithm apart from the leading factor is

    6d²r₀ Tr E + O((d²r₀)² ||E||₁||E||/[1−2d²r₀||E||]).

The remainder follows from the geometric trace-log series; no determinant sign is inferred for complex BV cycles. If the spectator-free kernels U,V do not depend on n, the first term is a common linear radial insertion in the y_n normalization of D315. Its second difference vanishes for all n, even if U,V differ. The exact common translation U Uᵀ=V cancels at every order. If E has a positive eigenvalue, extending the mismatched normalized Gaussian all the way to r₀→∞ is **not even defined** by this real positive integral: at r₀=(2d²λ_max(E))⁻¹ the covariance determinant vanishes. The local remainder requires an r₀ cutoff/true common action and separate outer proof, not suppression of an actually divergent Gaussian by the quartic. We do not assume that physical seagulls really have this mismatched kernel; this is an explicit finite-source test of common matching, not a new physical instability.

## 2. A concrete order-one physical contact that would masquerade as radial nonuniformity if counted twice

D315 IR identifies the actual leading transverse Maxwell current from SWY (3.7),(3.11),(A.35):

    j_μ(k) = i c ηbar^a_(μν) k_ν W^a,  c²=2πgα′², W^a=w̄ σ^a w.

The canonical anti-selfdual projector contracts at opposite momenta to k² δ_ab. Hence the free Gaussian source exponent is (positive sign for the real Euclidean covariance and j(−k) pairing)

    + (c² r₀²/2) ∫d⁴k/(2π)⁴ exp(−Lk²)
    = +c² r₀²/[2(4π L)²],

where W·W=r₀². In terms of R=√a r₀ the shift relative to the leading quartic is

    δa_L/a = π² α′²/L².

This is **order one** (not half-order!) at the weak-coupling saddle despite the two canonically normalized D3 currents. It is an actual inverse-propagator contact, not an assumed new local nilpotent interaction. A calculation that added it twice to the already matched SWY quartic would multiply the rescaled density by exp(+π²α′²R²/L²), i.e. a coupling-independent nonpolynomial radial multiplier; it would even lose quartic coercivity if that ratio reaches unity. This gives a concrete physical channel through which an **incorrectly matched** subtraction can fake the type of nonhomogeneity considered by D315. For a lower cut L₀ and arbitrary larger split L, the complementary short-strip contribution is δa_L₀−δa_L and the total exponent is independent of L before any expansion. Higher derivative and source-dependent completions are not determined by this leading current.

Importantly, a **single consistent common positive** resulting quartic coefficient only changes the Gaussian radial scale. It does not make the all-bottom Ward polynomial vanish: for any positive a_eff, the radial integral multiplying a constant θ⁸r₀ mass and the nonzero angular coefficient of D315 NEGATIVE is strictly positive. Thus this spectator-free leading photon sector on a single matched cycle cannot realize the −1/80 control. A changed source-dependent weight, a missing leading contact in one of the physical representatives, or a competing patch/cycle would evade that argument. We have not computed all such possibilities. The point is to verify common leading normalization and include this channel exactly once *before* inferring the lower-order Ward zero.

## 3. Exact weighted uniformity threshold and the physical inputs still required

Let h=χ², t=√g, s=max(h,t), ρ=t/s, η=h/s. Use D313 UNIFORM's rescaling, with physically normalized Y=tw=(t/√s)u. A mixed disk coefficient carries t^(-2), and the two mandatory charged bosonic factors cancel negative powers of ρ. In particular the potentially dangerous local θ⁸ Y² term has relative weight s^(-1) times a polynomial in u when θ is kept unscaled for the all-bottom test; no inverse ρ. All-bottom contains four canonically normalized leading photon sources, each with ρ. In a common CP-preserving chart, fixed retained ground modes and finite compatible cutoff, the candidate M coefficient is a regular function of physical Y,χ; a bounded analytic Taylor radius independent of t prohibits an arbitrary f(R)=f(√a r₀) at the same negative grade, because Y²~sρ², whereas f(R) would require derivatives diverging on the shrinking physical Y scale. Exponentiation of the known physical leading quartic is already included. This does not prove uniformity if projected vertices or a global chart become singular.

For coefficients uniformly bounded after odd/source extraction by the local coercive majorant of D314 and by s^b ρ^p (p includes source powers minus any additional inverse-row-weight powers), the complete inner-plus-overlap integral is bounded by a constant times

    I_(b,p)(t,H)=t³ ∫₀ᴴ h² s^(b−6) ρ^p dh
              =t^b/3 + t^(3+p) (H^(b−3−p)−t^(b−3−p))/(b−3−p),

with the second term replaced by t^(3+p)log(H/t) at equality. Thus it is O(t^min(b,3+p)) up to a logarithm. To ensure no hidden order-t^(-1) cancellation of D315's negative candidate, a remainder needs **b>−1 AND p>−4**. To ensure it cannot alter the half-order coefficient, require **b>1 AND p>−2**. Strict inequalities matter; a fixed-H outer prefactor t³ cannot save a singular source/measure with p≤−2. For the ordinary fixed-topology leading CP grading p≥0. D315's local −1/80 countercontrol and an unpaired moving regulator violate some of the required uniform bounds rather than being actual computed physical topologies.

### Level-uniform heavy Taylor bounds including odd/source coefficients

For a projected string oscillator complement, the actual shifted open heavy eigenvalues have form N+h, N≥Δ>0 after all light modes are retained, as in SWY (2.16–20). A fixed stub gives

    ∫_σ^∞ dℓ ℓ^j exp[−ℓ(N+h)] ≤ exp(−σN/2) j! (2/N)^(j+1),

uniform h≥0 and any fixed j. This is enough for a finite number of polynomial length numerators on fixed heavy strips. The short window of a light continuum tube is entire when the proper-time range is kept fixed; restoring long massless regions requires the explicit D315 IR channels. In six transverse dimensions a bare unpolarized massless tube is not absolutely integrable in the exterior, whereas the saturated two isolated spin pole product falls as |χ|^(-12), already integrable with the six-dimensional volume. Joined closed endpoints may have smaller derivative budgets and inverse-propagator contacts. Those are actual missing topologies; a fixed local bound is not a proof for their unmatched contributions.

To extend the propagator bound to the *background Hessian and its physical source derivatives* requires a concrete spectral statement. In a finite truncation of a common oriented heavy frame, write relative deformation A_L(y) from the reference Hessian (even determinant or paired odd/ghost signed block; y collects Y,χ and hard/odd parameters). Suppose the mode projection includes all small NS/R/exceptional states, the relative inverse is uniformly bounded, and each physical derivative through the needed weighted order admits the stub-sandwich bound

    ∂^α_y A_L = P_L exp(−σN) K_α exp(−σN) P_L,
    sup_L ||K_α|| < ∞

with fixed σ>0. For a complex block one uses a fixed continuously transported logarithm; a spectral-gap bound on |Pf| alone does not select its phase. Then ∂^α A_L are uniformly trace-class, bounded by ||K_α|| Tr exp(−2σN). Repeated derivative identities for log det(1+A_L) contain only inverse factors and trace products. Each trace is bounded using one trace-norm derivative and operator-norm bounds for the remaining factors. For instance, for ||A_L||≤q<1,

    |Tr log(1+A_L)−Tr A_L| ≤ ||A_L||₁ ||A_L||/[2(1−q)].

A jointly analytic normalized determinant whose first residual beyond the required weighted Taylor terms has trace norm O(s^(1+ε)) therefore has the requisite O(s^(1+ε)) error in the local chart. This is meaningful only if the interacting vacuum contractions and external vertices have matching bounds (including the ghost-number/odd coefficients), and the physical chart is coercive uniformly; oscillator eigenvalues alone do not bound ∂ K_α. A common compact gauge Haar quotient avoids introducing an artificial denominator by dividing a coordinate of w near w=0. Actual quantum quotient orientation is still required.

D330 BV-DETERMINANT gives the useful stress test for shrinking stubs: with oscillator-counting grade integer and free count log Z(v)~π²(b+f/2)/(6v), a stub σ(t)=ℓ/log(1/t) amplifies a trace-norm estimate by t^(−π²(b+f/2)/(12ℓ)). If the nominal omitted coefficient is O(s^(1+ε)), the bound remains o(t) at best when ℓ>π²(b+f/2)/(12ε) (assume p≥0, fixed H). Similarly for the lower-grade Ward test an extra positive exponent δ above b=−1 must exceed that loss. b,f here are oscillator species counts in the stipulated level grading; this is not a claim for the actual physical BRST paired density. Fixing the stub before t→0 eliminates this stress test. Neither a shrinking bound on one oscillator mode nor D308/D330's exact finite matrix bounds supplies the required uniform physical ∂K_α, interacting vacuum, global cycle or joined-source estimates. Sen [1609.00459 §4 and Appendix A](https://arxiv.org/pdf/1609.00459) specifies the perturbative compatible projected construction and simultaneous-boundary subtraction; Sen–Zwiebach [2405.19421v2 §§5.4,9.5](https://arxiv.org/html/2405.19421v2) distinguishes perturbative BV from the still open global definition. These supply the framework, not the proposed nonperturbative determinant bound.

## 4. D330 classical constant RR charge is independent of the quantum density; explicit momentum tests

D330's off-shell commutative finite AMO profile is a tachyon over **D3 tangential** R⁴, not χ∈R⁶ transverse separation. Its local tachyon slope u and finite row norm are not the physical half-order coupling t or the variable h. The finite classical graded Chern-character form has total charge k at constant RR C0 with calibrated orientation, but rearranges between localized cores and exterior. It therefore cannot fix q or the relative even/odd BV measure or a chiral scalar *finite part* that includes NSNS components and joined sources.

An exact diagnostic can be extracted from D330 without claiming it is the string disk at nonzero momentum. Write b=|p_Bloch|², a_H=||H||, K tangential momentum, τ=u²|x|², ξ=K²/(4u²). The homogeneous coalesced core density of D330 is

    (u⁴/π²)[ A exp(−τ)+B∫₀¹ ds s² exp(−τs) ],
    A=k−3/2+b/2,  B=3/2−b.

Its exact unnormalized Fourier transform in the homogeneous **finite** core is

    Q_core(K)=A exp(−ξ)+B∫₀¹ exp(−ξ/s) ds
             = A exp(−ξ)+B[exp(−ξ)−ξ E₁(ξ)],
    E₁(ξ)=∫_ξ^∞ exp(−y) dy/y.

The cancellation of s² against the four-dimensional Fourier Gaussian normalization is exact. At ξ→0 the second bracket is 1+ξ(log ξ+γ_E−1)+O(ξ²); no Taylor coefficient in K² exists before taking the large-slope limit. At fixed K, u→∞ gives A+B=k−b/2. In D330 the exterior limiting Berry line density is b a_H⁴/[π² r²(r²+a_H²)³]. Its Fourier transform (for a_H>0) is exact at K>0:

    Q_line(K)=b[4/z²−(4/z+z/2) K₁(z)−2 K₀(z)],  z=a_H|K|,

derived by partial fractions in r² and the four-dimensional Schwinger transform of (r²+a_H²)^(-ν). Here K_ν denotes the modified Bessel function of the second kind, not momentum. The finite z→0 limit is b/2. Direct radial integration gives its second moment b a_H²/2 and hence Q_line(K)=b/2−b z²/16+O(z⁴|log z|); the fourth moment diverges logarithmically because the tail is r^-8. The full fixed-profile weak limit u→∞ is a point mass k−b/2 plus this exterior line, so its finite momentum response still depends on b and a_H even though the total constant charge is k. The homogeneous finite core plus this **limiting** line is not asserted equal to the full finite-u profile. Exact forms can change the decomposition; nonconstant string RR probes require derivative corrections beyond the topological coupling (Jones–Leblond–Tye [hep-th/0307086v2 §3.5 and footnote to (2.10)](https://arxiv.org/pdf/hep-th/0307086); AMO [hep-th/0604104v3 §2.1](https://arxiv.org/pdf/hep-th/0604104)). Neither this form factor nor the D330 positive heat weights identify the physical four-photon amplitude or its ħ expansion.

## 5. Positive separation: distinguish primitive massive six-/eight-spin terms from exact light sewing

At fixed h>0, use the D315 separated prescription and define

    J=h j,  λ=h^(3/4) Λ,  R=h^(1/2) direction,  χ=√h χhat.

Here R denotes the common scale of the *mixed Ramond* ground kinetic matrix H=2iχ·Σ, not the dimensionless radial variable of §2. Integrate the eight λ after exponentiating the connected cylinder; retain mixed ground NS **and** R and all exceptional light modes that can affect this operation. The leading charged quadratic Hessian with blocks K_NN∼h, K_RR∼√h and K_NR/RN∼λ becomes O(1) under the congruence normalisation

    D_h = diag(h^(-1/2) I_NS, h^(-1/4) I_R).

The body is uniformly invertible for j in any fixed closed complex ball |j|≤j_*<1 (take source derivatives near the origin, not across the shifted NS threshold), and for unit χhat. A body inverse extends through the finite exterior algebra by a finite nilpotent geometric series. In particular any analytic kinetic monomial χ^a J^b λ^ℓ has residual exponent (after normalisation)

    a/2 + b + 3ℓ/4 − δ_block,
    δ_NN=1, δ_RR=1/2, δ_NR/RN=3/4.

This is direct physical light-sector power counting, not counting only external momentum powers. The parity of the blocks fixes ℓ even in NN/RR, odd in NR/RN. The minimal direct higher-spin exponents are as follows.

| Mixed kinetic block | λ³ | λ⁴ | λ⁵ | λ⁶ | λ⁷ | λ⁸ |
|---|---:|---:|---:|---:|---:|---:|
| NN | forbidden | 2 | forbidden | 7/2 | forbidden | 5 |
| RR | forbidden | 5/2 | forbidden | 4 | forbidden | 11/2 |
| NR/RN | 3/2 | forbidden | 3 | forbidden | 9/2 | forbidden |

An analytic **pure heavy** connected annulus contribution, with the whole retained sector excised, has no inverse factors of h. Its direct λ⁶ and λ⁸ terms are therefore at least O(h^(9/2)) and O(h⁶), respectively. Additional powers of χ or J only raise them. The neutral analytic heavy scalar density starts with a constant plus an h term qh: a single vector χ, one triplet J, or a single λ cannot be an invariant scalar, and any even λ pair is O(h^(3/2)) or higher. A scalar density may have a different coefficient q in different physical displacement frames; this counting does not fix q.

At one loop with classical backgrounds held fixed, the charged Gaussian contribution is an actual block superdeterminant. In a common projector, the exact one-loop algebra reads

    Sdet K = Sdet K_HH · Sdet[K_LL − K_LH K_HH^(-1) K_HL].

Tree background shifts are included in K, not silently discarded. For an analytic gapped complement with the fixed-stub bounds of §3, the Schur correction is analytic in the physical sources. The above table then bounds all direct higher-spin coefficients of the retained quadratic block. The terms of slope-level h are precisely those at weighted degree 2 in NN, 3/2 in RR and 7/4 in NR/RN before dividing by the leading kinetics. With body kinetic corrections carried in the measure and the symmetry restrictions of D315 POLES, this reproduces its lower-spin invariant block class. It is a sufficient Gaussian transfer certificate, not evidence that the *complete physical* source and exceptional sector really admit it.

**Why higher connected spin may not simply be dropped.** The exact retained Gaussian after completing the mixed R pair has v∝λλχ/h, hence v/h=O(1) in the above scaling. The connected light log in the simple normalised frame is

    log D₀ = −log[1−(j+v/h)^2].

This has λ⁶ at nonzero j and λ⁸ even at j=0. They are unsuppressed light-loop terms made of repeated Yukawa switches with NS h^(-1) and R h^(-1/2) denominators. Likewise a single order-h low-spin analytic defect of the quadratic block, surrounded by arbitrary exact leading light switches, produces h-order λ⁶ or λ⁸ in the connected log. It is wrong to infer that all connected λ⁶/λ⁸ vanish from the analyticity of the **massive primitive** or from the isolated massless closed-pole rank-four rule. The exact determinant sewing must include them, then the full cylinder must be exponentiated before λ⁸ extraction as in D315 (products of different connected cylinders are not the same as pieces of this one determinant).

To make the exclusion of additional direct analytic terms quantitative, let ΔK̃ be the residual normalised block after exact leading light sewing and all displayed order-h defects are retained. On the above closed source ball suppose every coefficient in its eight-generator exterior algebra is bounded by C h^(3/2); this includes even the least suppressed unclassified λ³ in NR/RN. The finite nilpotent inverse of the leading block is bounded uniformly on that ball. Ordinary trace-log, or the finite nilpotent version plus analytic body inverse, then gives log Sdet ratio O(h^(3/2)) coefficientwise. Exponentiation is a finite polynomial in its nilpotent part and uniformly bounded for the commuting body near j=0. Cauchy's estimate on any smaller source circle implies the same relative O(h^(3/2)) for each fixed finite j derivative. On returning to the original variables, the eight λ integration contributes h^(-6), and the 2n J derivatives contribute h^(-2n). Those multiply the leading known h^(-6-2n) by the same factor as the residual. Thus direct analytic massive higher-spin terms and the unclassified analytic higher-spin quadratic entries do **not** contribute to S_n, provided all earlier hypotheses and regular lower-spin matching hold.

**Remaining genuine loopholes.** A state whose kinetic weight tends to zero but has been put into K_HH invalidates the analytic heavy inverse; it can introduce an additional inverse h and evade the table. This includes exceptional ghost/auxiliary pairs with improperly traded rigid gauge zero modes. A complete light cohomological projector and physical source/BPZ sewing are needed, not a positive spectrum argument. Likewise unprojected open-string light degenerations produce *these very* inverse h factors and must be restored by the exact light Gaussian rather than discarded as a higher λ contact. Massless open and closed continuum windows not exhausted by the one-loop quadratic background (joined sources, nonlocal hard phases, inverse-propagator finite terms, multi-boundary overlaps) require separate physical numerator and power counting. At fixed positive lower and upper short stubs their kernels are analytic after keeping light states; removing or moving the long cutoff without completing the other windows does not have that property. D315's isolated massless λ⁴+λ⁴ product is integrable but not a proof for the joined numerator. The criterion here also does not cover a distinct noncompact physical cycle or a nonuniform choice of source dependent background.

The script additionally verifies the exponents in the table and performs an exact eight-Grassmann calculation of the connected light-log fixture in D315's bilinear convention. At j=0 it obtains nonzero degrees 4,8; at j=1/2 it obtains 2,4,6,8. A test order-h P₂/P₃ deformation dressed by the leading inverse has the same degree sets. This checks the algebraic necessity of retaining higher spin from light sewing; its coefficient fixture does not calculate any new physical annulus tensor.

## Decision and reproduction

The leading relative scalar/gaugino source family (subject to the stated hard-source and cycle hypotheses) has exact shift cancellation; the fixed Gaussian scalar mismatch has only common affine radial corrections through t in its local domain. The leading Maxwell contact is an actual finite-topology candidate for an inconsistent quartic and thus a *spurious* nonhomogeneous radial weighting; it cannot generate the desired counterexample when the common matched positive quartic is used. No actual omitted physical term realizing −1/80 has been calculated or ruled out globally. The concrete missing inputs are the joined numerator/source finite contacts in D315, a uniformly trace-class physical projected vertex of the indicated derivative orders, the corresponding interacting vacuum and source transport, and the global cycle/outer remainder. The mathematical weighted bound gives a numerical criterion for these inputs. Not a physical value of S₀,S₁,S₂ or ℰ.

Run check_d345_uniform.py. It verifies independent scalar Gaussian integrals and finite h cutoff, finite Gaussian block determinant against exact Schur integration and the trace-log bound, the weighted h integral, the physical Maxwell contact ratio, the homogeneous RR mixture integral and independent radial/Bessel transforms plus exact moments. All passed. Known Gaussian identities, Green–Gutperle relative source translations, and Chern-character Fourier transforms are elementary methods; this is a scoped diagnostic rather than an assertion of priority.
