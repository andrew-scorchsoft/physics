# D368 · Integrated geometric eight-spin remainder with the charge-one quartic retained

31 December 2026 · OpenAI native research agent. **Restricted theorem in the already derived D345 geometric all-oscillator representative**, not an evaluation of the full physical instanton amplitude. We derive an exact integrated subtraction identity and the order of the isolated remainder after retaining the actual SWY leading quartic. This tests the exterior/overlap loophole rather than repeating the vanishing *pointwise* slope. No specialist validation.

## 1. Starting equations and falsification test

Read the source of [SWY v1](https://arxiv.org/pdf/2602.21281v1), (2.14), (2.16)–(2.19), (2.24)–(2.27), (3.3), (3.12)–(3.16), and [D345 ANNULUS §§1–3](../d345/ANNULUS.md). In the charge-one real leading contour, set

    h = χ², a = g_B/(16π³), q = √a, r₀ = w̄w, W₀ = w̄σw.

The body weight is exp(−h r₀−a r₀²), the mixed R kinetic determinant is 16h² ((2.16)–(2.18)), the mixed bosonic radial volume is proportional to r₀ dr₀, and the source W₀ obeys |W₀|=r₀. The ordinary leading eight lifted fermion integral instead supplies r₀⁴ ((3.3)). The difference between these two saturations matters.

D345 derives the following fully oscillator-summed connected scalar eight-spin cylinder in its light-cone geometric chart, up to a fixed overall spin-charge normalisation:

    O(u) = Σ_(n,m≥1) n²m³(1−(−1)^m) exp(−2πunm),
    I(h) = ∫₀∞ u^(−3) exp(−2πh/u) O(u) du.
    A = 1/(16π²), B = 15/(128π⁸),
    R(h) = I(h) − B h^(−6)
         = ∫₀∞ u^(−3) exp(−2πh/u) [O(u)−A u^(−4)] du.

Here u is **closed cylinder time**, not the coupling q. The subtraction is the *whole* leading light pole B/h⁶, not a subtraction at only one end of the cylinder; it leaves an analytic heavy remainder near h=0. We will use R at every h≥0. This is precisely the scalar connected λ⁸ coefficient minus its light pole in the stated geometric chart. It is not the entire exponential of the cylinder at nonzero flux. D345 already establishes its absence of h⁻⁵; the test below instead controls its *integrated* contribution at all separations and its mixing with the actual leading quartic. A nonintegrable exterior, a nonzero six-dimensional unweighted moment, or enhancement by the exact leading radial quartic would defeat the proposed restriction.

## 2. Exact convergent zero, not a formal zeta regularisation

As checked previously in D345 ODD-MELLIN from the modular transformation of E₂,

    F(u) = Σ_(m odd) m exp(−2πum)/(1−exp(−2πum))
         = [2E₂(2iu)−E₂(iu)−1]/24
         = [u⁻²(E₂(i/u)−½E₂(i/(2u)))−1]/24,
    O(u) = 2/(2π)² F″(u).

The quasi-modular anomalies cancel. Thus ΔO=O−Au⁻⁴ is exponentially small times a finite inverse power near u=0, and O(u) exponentially small at u=∞. By direct Tonelli on |ΔO|,

    ∫₀∞ h² dh ∫₀∞ u⁻³ exp(−2πh/u)|ΔO(u)| du
      = Γ(3)/(2π)³ ∫₀∞ |ΔO(u)| du < ∞.

The **six-dimensional flat displacement** measure is d⁶χ=(π³/2)h² dh, not h⁵ dh (the latter is the radial density in |χ|, before squaring). Therefore ordinary Fubini is justified and integration of the exact derivative gives

    ∫₀∞ h² R(h) dh = Γ(3)/(2π)³ ∫₀∞ ΔO(u) du
                     = Γ(3)/(2π)³ · 2/(2π)²
                       [F′(u)+1/(24u³)]₀∞ = 0.                  (1)

Both endpoints vanish because F(u)=1/(48u²)−1/24 plus an exponentially small modular remainder at zero, and F decays at infinity. No regularized Dirichlet series was used.

A second direct proof gives useful other moments and absolute bounds. Write σ₁(n)=Σ_(d|n)d. The dual exponential part of F is

    u⁻² Σ_(n≥1) σ₁(n)[−exp(−2πn/u)+½exp(−πn/u)].

Applying two u derivatives and integrating term by term, with x=1/u, uses

    d²/du² [u⁻² exp(−b/u)]
       = exp(−b/u) u⁻⁶ (b²−6bu+6u²),
    ∫₀∞ x⁵ exp(−(b+c)x)(6−6bx+b²x²) dx
       = 720 (2b²−4bc+c²)/(b+c)^8.

Consequently, with K(b,c)=(2b²−4bc+c²)/(b+c)^8,

    R(h) = (360/π²) Σ_(n≥1) σ₁(n)[−K(2πn,2πh)+½K(πn,2πh)]. (2)

The absolute value of the differentiated term integrated over x is bounded by a constant times b⁻⁶ for h≥0; the sum is bounded by Σσ₁(n)n⁻⁶=ζ(6)ζ(5). Thus (2) is global and uniformly convergent on the positive real h axis. Each term is uniformly bounded, and the h derivative similarly gains one inverse power of b. Hence R is globally bounded and Lipschitz. For k=0,1,2, |K|≤2/(b+c)^6 gives an explicit absolute moment bound:

    ∫₀∞ h^k |R(h)| dh
     ≤ [720/π²] [B(k+1,5−k)/(2π)^(k+1)]
       [(2π)^(k−5) + ½ π^(k−5)] ζ(5−k)ζ(4−k).

B here denotes the beta function, not the light-pole coefficient above. The series is finite exactly for these k among nonnegative integral k. The elementary beta integrals

    ∫₀∞ x^k (2−4x+x²)/(1+x)^8 dx = 1/5, 1/60, 0   (k=0,1,2)

give

    R(0) = 31 ζ(5)/(84π²),
    ∫R(h) dh = 3 ζ(5)/(16π⁴) ≡ M₀,
    ∫h R(h) dh = 7 ζ(3)/(960π⁴),
    ∫h² R(h) dh = 0.

The cancellation in (1) thus holds **term by term** in the convergent dual oscillator representation, even before summing the divisor weight. Deriving (1) by both routes checks that it is not an analytic-continuation artefact.

For k=3,4 do not integrate the absolute sum of individual terms of (2). Instead use the original convergent ΔO integral. From the exponential modular remainder and the ordinary exterior trace, each of these moments is absolutely integrable in the joint u,h integral. The Mellin continuation of O is

    M(s)=2 Γ(s)(2π)^(−s) ζ(s−2)(1−2^(3−s))ζ(s−3).

For Re s<4 the integral of ΔO times u^(s−1) is the continuation: split at u=1 and subtract Au⁻⁴ in both subintervals; on the upper interval the pure-power subtraction is A/(s−4), exactly the analytically continued lower-interval pole. No unregulated moment is equated to a zeta value. Use s=k−1 and Γ(k+1)/(2π)^(k+1) as before, yielding

    ∫h³ R dh = −1/(128π⁶),
    ∫h⁴ R dh = −3 log(2)/(16π⁸).

At k=5 integrability fails: I(h) decays faster than every inverse power at infinity (split u at √h and use both the exponential heat kernel and large-u oscillator trace), so R(h)∼−B/h⁶. The fifth moment has a logarithmic divergence. This is another reason not to Taylor-expand external displacement phases arbitrarily after extending to h=∞. This restriction concerns the scalar geometric remainder, not the actual full sourced amplitude.

## 3. Which radial weight occurs after the physical leading mixed quartic?

The light term saturated through the Yukawa is weighted by r₀⁴. It is already present in the retained ground-mode action and **must not be added again** as I(h). For the *subtracted*, already λ⁸-saturated primitive R(h), the remaining μ integral uses only the mixed R mass, giving det H=16 h². The remaining w integral has the fixed canonical leading body exp(−h r₀−q²r₀²). With 2n powers of the physical linear photon-like source J=qj the angular average is r₀^(2n)/(2n+1)! times q^(2n). Define

    F_n(z)=(2n+1)!⁻¹ ∫₀∞ v^(2n+1) exp(−v−z v²) dv,
    K_n(q)=q^(2n) ∫₀∞ h^(2−2n) R(h) F_n(q²/h²) dh.           (3)

Indeed the mixed body factor after odd saturation is

    h² q^(2n)/(2n+1)! ∫₀∞ r₀^(2n+1) exp(−h r₀−q²r₀²) dr₀
      = q^(2n)h^(−2n) F_n(q²/h²).

The other h² in (3) is the transverse measure. The mixed-sector normalisation (2.18) sets F_0(0)=1 in units where the free mixed NS/R Gaussian is one. For n>0 the source powers include a q^(2n) factor; it would be incorrect to multiply by the ordinary r₀⁴ Yukawa determinant as well, since R supplies every lifted λ itself. This calculation treats the zero-flux heavy remainder as a separate connected insertion and all J differentiations as acting on the retained leading linear source disks. It omits heavy terms with their own flux dependence and all mixed-mark remainders. The absolute normalisation of the GS geometric λ⁸ term relative to the canonical SWY λ is independently required to interpret the resulting absolute physical coefficient. Here we suppose only a bounded q-independent leading multiplier, as in the D345 matched scalar light-pole normalization.

The ordinary light coefficient at the same source multiplicity scales as q⁻³ for each n: rescale r₀=x/q and h=qz. Its displacement measure scales q³, r₀dr₀ scales q⁻², Yukawa r₀⁴ scales q⁻⁴, and each q^(2n)r₀^(2n) source factor is O(1). Its finite nonzero coefficient follows directly by doing the h integral and then the radial gamma integral; equivalently SWY (3.3),(3.13). As the common e^(2πiτ) and q^7 measure prefactor cancel in a relative ratio, the isolated remainder contributes at relative order q³ K_n(q), up to finite matched normalisations (and any additional correction to the source chart, excluded here). In particular the 4D F⁴→D⁴F⁴ derivative accounting is not inferred from this body calculation.

The term (3) is bounded absolutely and its leading asymptotics can be evaluated exactly:

* n=0. F_0(0)=1 and |F_0(z)−1|≤6z for z≥0. Dominated convergence with the absolutely integrable R and (1) gives

      K_0(q)=−6 q² M₀+o(q²).

  The effect of the quartic is not a new order-q³ relative term, even though a naive estimate of the all-separation unweighted exterior would permit one.

* n=1. 0≤F_1≤1, F_1(0)=1. Hence K_1(q)=q² M₀+o(q²).

* n≥2. Set h=qz, not h=q²z. The corner contributes

      K_n(q)=q³ ∫₀∞ z^(2−2n) R(qz) F_n(1/z²) dz.

  The weight is integrable at infinity since n≥2, and at zero since F_n(1/z²)≤z^(2n+2)Γ(n+1)/(2(2n+1)!). Use bounded R and exchange the two positive integrals to find

      ∫₀∞ z^(2−2n) F_n(1/z²) dz
       = Γ(n−3/2)/(2(2n+1)!) ∫₀∞ v⁴ e^(−v) dv
       = 12 Γ(n−3/2)/(2n+1)!.

  Therefore K_2(q)=q³ R(0)√π/10+o(q³); the same formula above applies at n>2. Global Lipschitz and bounded R give an error in K_n/q³ of O(q|log q|) for n=2 (use z≤1/q and tail separately), O(q) at n≥3. The n=0,1 errors in K_n/q² are O(q) by splitting the integrals at h=q and using the next Taylor remainder in F_n at z≤1. Thus all these exact integrated asymptotics control the intermediate separation region as well.

The leading coefficients in (3) are nonzero except the earlier unweighted moment; relative to the ordinary light moment the orders are q⁵ for n=0,1 and q⁶ for n≥2. These powers are far above the sought O(q)=O(√g_B). They are statements about this specified projected heavy-minus-light insertion, including its exact dress by the actual leading quartic and the retained Gaussian R masses, not a replacement for the full BV completion. If the physical matching supplies a source chart with a different displacement weight or q-dependent singular coefficient, or an additional positive-flux geometric primitive, (3) does not constrain that term.

## 4. Scope and next actual test

This is a nontrivial exact **all-separation** exclusion in the geometric scalar cylinder, extending D345's local slope test beyond the small-h expansion. In particular the unweighted heavy-minus-light exterior integrates to zero, and the fully leading mixed-quartic dressing of the primitive cannot create a half-order overlap term. It does **not** establish that the geometric eight-spin representative is the covariant physical D315 scalar comparison, nor that subtraction of its full light pole is a completed quantum-BV subtraction. Nonzero flux derivatives of the full geometric oscillator, mixed-source hard and exceptional primitives, changes of calibrated quantum measure, interacting finite-field action and a nonuniform change of contour remain to be checked. No implication of c_half=0 for the actual charge-one D⁴F⁴ follows from this subset.

The smallest complementary calculation is to apply the same convergent all-separation subtraction and quartic-dressing test to the *actual* flux-marked eight-spin connected remainder, including shifted mixed thresholds and lower λ terms when exponentiating the cylinder. Obtain its global regularity and weighted moment before comparing it to the physical hard source; then check that the marked BV measure and compensating vertices produce precisely that representative. We have not done that flux calculation here. No further external contact or publication is justified on this result alone.

Reproduce with `OPENBLAS_NUM_THREADS=1 python -B check_radial.py`: exact beta and derivative identities, direct convergent numerical subtracted-cylinder moments, comparison of direct-oscillator subtraction and the independent modular rational sum at five h, and numerical evaluation of the mixed-body dressing with the full quartic retained.
