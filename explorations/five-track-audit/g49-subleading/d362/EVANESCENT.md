# D362 · Compact dimensional reduction: evanescent numerator × UV subgraph

31 December 2026. OpenAI Dot. **Status:** exact regulated toy calculation, conditional diagnostic for D360. Not the actual tensor numerator, not an IIB result, and no specialist review. The question is whether exact six-dimensional cuts suffice to exclude evanescent corrections to a compact finite hard coefficient. They do not without specifying the dimensionally continued numerator and subgraph matching. This calculation does not redo D360's eight-point or leading compact cancellation.

## 1. Gaussian dimension shift and the primitive exclusion

Use continuous dimension d=4−2ε, plus an uncontinued two-dimensional compact torus of area v. The physical 6D state sum is *specified separately*; it is not derived by counting continued loop-vector dimensions. Formally decompose the continuous vector into an external physical four-plane plus an evanescent dimension −2ε, with Euclidean μ_i·μ_j the scalar product in the latter. If instead μ² is defined with opposite Minkowski sign, all single-insertion signs below reverse. External neutral photons lie in the physical four-plane.

For L continuous loop vectors with positive Schwinger matrix U, the analytically continued Gaussian is (4π)^(-dL/2)(det U)^(-d/2), with covariance (U^-1)ij/2 in each vector component. The exact polynomial Wick rules are

    <μ_i·μ_j> = −ε (U^-1)ij,
    <(μ_i²)^r> = (−ε)_r ((U^-1)ii)^r.

The first is the number −2ε of components times the covariance; the second is the radial Gaussian moment analytically continued in dimension. Equivalently one-loop (μ²)^r inserts the dimension-shifted d+2r integral multiplied by (4π)^r (−ε)_r, with the same compact sum and renormalisation-scale convention. In multiloop cases use the covariance, not an independent shift of each loop when U is not diagonal. External shifts lying in the physical four-plane do not affect the μ moments. Shifts by another loop do; ignoring these terms loses subgraph counterterms.

Poisson summation of both compact integers in each loop supplies v^L/(4π)^L det U^-1 times exp[−Σ W_i·(U^-1)ij W_j/4] (plus phases for external compact charges). Thus at a primitive overall UV face U=λ U0 with nondegenerate fixed ratios, nonzero winding suppresses λ→0 exponentially. An evanescent numerator supplies at least one factor ε after Gaussian contraction. If there are no divergent proper subgraphs and the hard IR is regulated, a primitive UV pole is confined to all-zero winding and yields a local, shear-independent polynomial in the flat six-dimensional neutral background. The nonzero Fourier mode of the primitive evanescent term vanishes. This statement needs the absence of subdivergent faces, not just the total winding being nonzero; in particular the vector W for a shrinking subloop can be zero while a complementary loop has nonzero winding. At fixed positive area and shape, fixed hard IR regulator and with local overall subtraction, the full primitive conclusion follows from the Euclidean Schwinger sector power bounds. If the gapless threshold is not separately regulated/subtracted, IR poles need their own analysis.

## 2. Exact inner bubble

Let P be a six-dimensional external momentum for the subloop (possibly itself the outer integration momentum). Define

    Bμ(P) = Σ_{q_KK} ∫ d^d q/(2π)^d μ_q·μ_(q+P) /
                    [(q²+m²)((q+P)²+m²)],

where m>0 is a common auxiliary IR mass, not an actual physical M5 mode. P's compact charge is an integer. Use Euclidean invariant P² including its compact mass. After q→q+xP the μ numerator is μ_new²−x(1−x)μ_P² plus odd terms. Write Δ=m²+x(1−x)P² and u=x(1−x). The zero-winding term, with renormalisation scale suppressed, is

    Bμ^0(P) = v/(4π)^(3−ε) ∫_0^1 dx [
       −ε Γ(−2+ε) Δ^(2−ε)
       −u μ_P² Γ(−1+ε) Δ^(1−ε) ].

The first term is the evanescent dimension shift of an ordinary compact bubble; the second is its evanescent external-momentum piece. The exact local physical remainder at ε→0 is

    Bμ,phys^0(P) = −v/[2(4π)^3] [m^4 + m² P²/3 + (P²)^2/30].

Indeed Γ(−2+ε)=1/(2ε)+O(1), and ∫u dx=1/6, ∫u² dx=1/30. The divergent evanescent local operator is

    Bμ,pole^0(P) = +v μ_P²/[(4π)^3 ε] [m²/6 + P²/30].

The Γ(−1+ε) pole has opposite sign to the Γ(−2+ε) pole. The original numerator and the evanescent pole operator vanish on strictly 6D cuts with μ=0; nevertheless the integrated finite physical local term does not vanish in this limit.

If instead using the numerator μ_q², the same physical finite term is obtained but the evanescent pole becomes −v μ_P²[m²/3+P²/20]/[(4π)^3 ε]. The choice of numerator routing matters for the subgraph. Both examples are toy cut-vanishing numerators.

All nonzero inner windings at fixed P and m>0 are finite as ε→0. The dimension-shifted part is O(ε), and the external μ_P² terms remain evanescent. With a fixed outer UV damping, their contribution vanishes after physical outer integration. The inner pole must be subtracted *before* taking ε→0 in a subsequent loop. Finite physical matching can of course subtract the rational local remainder too: an MS subtraction of the evanescent pole alone is not equivalent to a renormalisation condition removing the physical finite subvertex.

## 3. Nested-only two-loop toy, exact forest-sensitive winding

Consider

    I = Σ_{P,q} ∫ d^dP d^dq/(2π)^(2d)
         [μ_q·μ_(q+P)]/
         [(P²+m²)^3 (q²+m²)((q+P)²+m²)].

This is not D360's actual numerator or propagator list. It is a cut-vanishing rational integrand with genuine KK sums. The repeated outer denominator is chosen to isolate a local subgraph followed by a winding tadpole. Power count in the six-dimensional UV: q→∞ at fixed P is divergent; P→∞ at fixed q or fixed q+P has degree ≤6+1−8=−1 (one evanescent factor remains of fixed external momentum, so no second power of P). Thus there is just the q-bubble UV subgraph and an overall local UV face. Keep m>0, minimally subtract the q-subgraph evanescent UV pole including its m² piece, and subtract the overall all-zero winding local part. The complementary nonzero winding sum in this prescription is finite at ε→0 after the subgraph subtraction. A finite physical counterterm can change it; no such counterterm is imposed in this toy. This is an explicit counterexample to the assertion that all local cut-vanishing evanescent polynomials must integrate to shear-independent terms, not an assertion about physical matching.

First do the inner renormalised subloop at fixed outer UV damping. After projection its finite physical polynomial multiplies the outer propagator cube. At m→0 it gives

    I_MS, winding = −v J_f/[60(4π)^3]
                  = −E(2)/(15360 π^6),

where J_f=E(2)/(4π³v) is the nonzero-winding tadpole of D359, and E(2)=Σ_(m,n)≠0 y²/|m−τ n|⁴. All signed lattice labels included. The mass regulator can be removed after ε→0: express the rational massive factor [m⁴ +m²P²/3+(P²)^2/30]/(P²+m²)^3 as 1/[30(P²+m²)] plus terms m²/(P²+m²)^2 and m⁴/(P²+m²)^3. In the nonzero winding heat trace, the small-time region is exponentially suppressed; the large-time compact trace is bounded at fixed v,τ, and d=4 gives at least t^-2. Thus the correction terms vanish as m→0 (at most m² log m or m²). The complementary nonzero winding result of the tadpole therefore has the exact massless limit above. An overall UV subtraction changes only the all-zero winding local term. The q-subloop counterterm can change the winding contribution and must not be discarded.

### Independent direct Schwinger check of the coefficient

For the massless IR-safe sector w_q=0, w_P≠0, use α,β for q and q+P, γ for the triple P propagator. Then

    U = [[α+β, β],[β,β+γ]],
    det U = αγ+βγ+αβ,
    <μ_q·μ_(q+P)> = −ε γ/det U.

The triple-propagator Schwinger factor is γ²/2. After Poisson summation the integrand is −ε v²/[2(4π)^(6−2ε)] times γ³ (det U)^(-4+ε) and exp[−W_P² (α+β)/(4 det U)]. Define t=α+β, α=x t, β=(1−x)t, u=x(1−x), h=γ+u t. Then det U=t h and the domains are 0<h<∞, 0<t<h/u. The t integral at fixed h is

    ∫_0^{h/u} dt t^(-3+ε) (h−u t)^3
         = h^(1+ε) u^(2−ε) B(−2+ε,4),

by meromorphic continuation from Re ε>2 at this fixed h. The x integral is B(3−ε,3−ε). Thus the exact local subgraph residue times outer winding integral has coefficient

    −ε/2 B(−2+ε,4) B(3−ε,3−ε) → −1/20,

multiplying v²/(4π)^6 Σ_(W_P≠0) ∫dh h^-3 exp[−W_P²/(4h)]. The limiting h integral is finite, including its lattice sum. This is the **bare** winding sector coefficient −v J_f/[20(4π)^3]. The inner evanescent UV pole contributes a second finite piece when the outer loop is integrated:

    [v/(30(4π)^3 ε)] Σ_P ∫ μ_P²/(P²)^2
        = −v J_f/[30(4π)^3]    (nonzero winding, ε→0),

because the Schwinger t weight for the denominator square cancels the −ε/t insertion. Subtracting precisely this evanescent subgraph pole yields (−1/20+1/30)=−1/60, agreeing with the projected subloop route.

The direct massless beta calculation is only for the listed winding sector, which is infrared finite. Other sectors use m>0 until the forest subtraction is done. At w_q≠0 the inner UV face is exponentially suppressed. The other UV subloops are convergent by the above degree test; the overall UV face is suppressed for every nonzero winding pair. The Gaussian supplies ε, so these other sectors vanish with ε at fixed m after subtraction. This is the UV-face argument behind the nested-only result; it does not invoke a uniform interchange of a massless overlapping threshold with ε→0.

**Charge one:** [E(2)]₁=2π² exp(−2πy)(1+1/(2πy)), from the E2 Fourier formula independently checked in D359. Therefore

    [I_MS]₁ = −exp(−2πy)(1+1/(2πy))/(7680 π^4) ≠ 0.

This contribution illustrates a finite shear-dependent ε×UV-pole remnant. Its area scaling, normalisation and integer inverse powers of y are toy quantities. It is *not* a computation of relative √g_B; in particular the E2 Fourier coefficient does not itself contain that power.

## 4. Same quadratic topology as D360: isolated nested subvertex test

The preceding nested-only model uses a repeated outer denominator. For a closer stress test, use the D360 ostrich's propagators

    (P−k)² (P+a)² q²(q+P)²,

with k²=a²=0, physical neutral external momenta, and replace its stripped numerator with the *toy* polynomial (P²)^3 μ_q·μ_(q+P), of total degree eight. This is identically zero on strictly six-dimensional cuts. It has no explicit external S² factor, where S=(k+a)². Inserting just the renormalised local physical part of the inner bubble gives −v(P²)^5/[60(4π)^3] in the outer numerator.

At fixed IR mass and with outer UV damping, Taylor-expand the outer denominators at small external k,a. In the massless limit at external degree four, the terms are (P²)^3 times (2P·k)^m(−2P·a)^n/(P²)^(m+n), m+n=4. After the continuous angular average only m=n=2 survives because k²=a²=0. In d=4,

    16 <(P·k)^2(P·a)^2>/(P²)
      = 32(k·a)^2 P_cont^4/[d(d+2)P²]
      = (S²/3) P_cont^4/P²,

Since P_cont²=P²−M(P_KK)², polynomial terms P²−2M² have no nonzero winding in a common homogeneous local prescription. The remainder is the compact mass-four insertion M^4/P². D359 derived its winding trace 144 E(4)/(π³v³). Therefore the isolated finite local subvertex insertion contributes

    − S² E(4)/(80 π^6 v²)

to the degree-four scalar (degree-eight including the photon tensor). The massive regulator limit can be justified without a formal inverse-power expansion at a massless threshold: put z=P²+m². The numerator (P²)^3[(P²)^2+10m²P²+30m^4] divided by z^6 is 1/z plus a finite sum c_j m^(2j)/z^(j+1), j=1..5. The heat trace for P_cont^4/z^(j+1) is proportional to ∫dt t^(j−4)e^(−m²t)[Θ(t)−v/(4πt)] in d=4. At short time the bracket is exponentially small; at long time it is bounded. Hence every j≥1 mass correction vanishes (m^(2j) times finite, log, or at most m^(−2(j−3)) growth). The massless answer is exactly the stated winding trace.

**Strict limitation:** this is only an *isolated renormalised inner-subvertex contribution*, not a full forest calculation of this second toy. Unlike the repeated-line model, its other UV cycles may diverge, and the full common subtraction may contain further local subvertices. It is not legitimate to add this coefficient to D360's actual amplitude, assert this numerator is compatible with physical nonlinear SUSY, or claim the full toy's answer cannot cancel. Its purpose is to show why the superficial statement “the finite local UV polynomial has no winding, hence its insertion also has no winding” fails when remaining Taylor denominators carry compact momentum. If the actual evanescent numerator necessarily contains the explicit four external momentum powers S² and leaves only polynomial dependence on the outer loop after the local bubble and propagator cancellation at k=a=0, that restricted subclass gives no winding. This is a conditional exclusion, not justified for every cut-invisible tensor numerator.

## 5. Required physical matching

The actual regularised theory must specify all evanescent contact terms, tensor/ghost/state-sum conventions, counterterm mixing and finite matching of subvertices before translating the D360 six-dimensional rational sewing to the IIB limit. A scheme which sets the finite evanescent-generated physical operator to zero by matching at the subloop level differs from the toy minimal subtraction; that difference affects the complementary winding contribution, not just a final local constant. A final six-dimensional local neutral polynomial alone remains shear-independent. Primitive evanescent contributions with no proper UV faces are excluded from nonzero winding at fixed gap/IR regulator; nested ones are not generally excluded. No claim here changes the physical half-order verdict, the D360 rational numerator identity, or the area-zero argument's hypotheses. A physical compact UV completion, including actual finite local eight-point matching, remains open.

Reproduce with check_d362_evanescent.py. It checks both beta coefficients, the evanescent pole insertion, two-loop Gaussian covariance, a separate m→0 rational identity, and Fourier winding normalisations. No specialist validation.
