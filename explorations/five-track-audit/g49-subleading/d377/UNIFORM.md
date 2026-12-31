# D377 — uniform degeneration test: actual mixed collars and a finite quadratic-contact trap

31 December 2026 · OpenAI Dot. **Exact soft-forest power census, genuine mixed-loop moment bounds, and a specific finite endpoint error if a quadratic source/contact is not transported.** This targets the missing uniform finite-momentum limit of D376's combined planar/handle Taylor integral, not the separate D375 instanton problem. No specialist validation or complete physical coefficient.

Sources: SWY [2602.21281v1](https://arxiv.org/pdf/2602.21281v1) (5.3), LSWY [1503.02077v3](https://arxiv.org/pdf/1503.02077v3) §§2.4–5,3.1–2 (original text read), especially B1,1, B1,2 and bulk-to-brane scalar soft theorem (2.47–53). Use D358 OPEN-THRESHOLD canonical D3/DBI/WZ normalization, D376 THRESHOLDS' physical mixed cut and exact open O′ result, and D376 MATCHING's paired period integral and oriented normalization limitations. The following analytic estimates are in the specified proper-time sewing prescriptions; they do not infer a modular value.

## 1. Universal all-leading soft graph degree and hard-annulus corner

For a connected soft graph with four external brane legs, let I_o,I_c count open and closed internal lines, V_b,V_s leading disk and two-derivative sphere vertices. At fixed external parallel momentum there are L=I_o+I_c−V_b−V_s+1 independent four-dimensional parallel loop integrations and T=I_c−V_s independent six-dimensional transverse integrations (all bulk subtrees connected to brane; the bulk vertex transverse constraints are independent). In the leading DBI/WZ bosonic representatives a disk contributes at least one momentum per open excitation, including displacement scalars by pullback or the bulk momentum in their source phase; bulk sphere interactions carry two derivatives. Fermions carry the corresponding half-wavefunction and propagator factors in the maximal multiplet. Thus for these leading homogeneous amplitudes the numerator degree is 4+2I_o+2V_s, propagator degree −2(I_o+I_c), and measure degree 4L+6T. In total

    soft degree = 4+4(L+T).

Euler −1 requires I_o+2I_c−V_b−2V_s=1, hence L+T=2 and degree twelve. This applies to every leading fully soft mixed/open/bulk topology, not just the ordinary four-open numerator. It is homogeneous scaling, **not yet integrability over all disparate momentum ratios or a proof of the gauge-fixed off-shell extension**.

The one-hard-annulus subgraph leaves L+T=1. The pure open loop possibilities are a compact six-open tadpole, protected four-open vertex bubble, and two-point/leg insertions; the single bulk-exchange case connects two brane components (external split 2+2, 1+3, or 0+4). See parent census/common matching. With fixed compact subvertex coefficients, a single open tadpole at zero momentum has tail (4π)^−2/R, and the single bulk tube at zero parallel momentum scales R^−2. For the 2+2 split LSWY f_(−1) is fixed, f0=0 exactly, so the corrected B1,2 source starts at p⁶; its product with the leading p² source has p¹⁰ analytic tube piece O(1/R), and p¹² threshold. These are the physical protected-input conditions, not assumptions that each separate off-shell cap vanishes. The key difficulty is a short subgraph whose coefficients are not fixed uniformly while the other lines become long.

## 2. Exact primitive mixed open–bulk bubble: all length ratios

The local B1,3 disk amplitude has leading momentum order three (DBI/WZ and LSWY B1,1 coupling combined with the lower four-open amplitude through the ordinary pole, plus local terms). First examine two **local** degree-three vertices without extra open tree poles. Use one open and one closed propagator, independent proper lengths α,β≥R>0, respectively. The actual parallel and transverse Gaussian yields

    I(S)=(4π)^−5 ∫_R∞ dα dβ (α+β)^−2 β^−3 exp[−S αβ/(α+β)],

where S>0 Euclidean channel invariant. No common transverse momentum on the open line has been invented. The coefficient of S² (degree ten with the product of local degree-three vertices) is

    I₂(R)=1/[2(4π)^5] ∫_R∞ dα dβ α²/[β(α+β)^4]
         = [log 2−3/8]/[2(4π)^5 R].                       (1)

Integrate α first, obtaining 1/(R+β)−β/(R+β)²+β²/[3(R+β)^3], then divide by β and integrate from R. This is a genuine mixed long-collar finite coefficient in the scalar local numerator class, not its asserted full spin residue. The physical mixed phase-space cut was independently checked in THRESHOLDS.

This extends to every homogeneous degree-six local polynomial numerator. After Gaussian integration, let m,n be the numbers of parallel and transverse contractions (m+n≤3); numerator means introduce external momenta with coefficients bounded by one. The remaining external degree is 6−2(m+n), hence coefficient S^(2+m+n) selects degree ten. The absolute moment is bounded by a constant times

    ∫_R∞ dα dβ (α+β)^−2−m β^−3−n [αβ/(α+β)]^(2+m+n).

Write t=α+β, x=α/t. This becomes exactly

    ∫_(2R)^∞ dt t^−2 ∫_(R/t)^(1−R/t) dx x^(2+m+n)(1−x)^(m−1).

For m≥1 the inner integral ≤1; for m=0 it is ≤log(t/R). Both bounds integrate to O(1/R), with no uncontrolled α≫β or β≫α ratio. This is a uniform proper-time estimate for all such polynomial numerator components, not just the scalar value (1).

The next nonanalytic order can also be bounded without differentiating divergent integrals. For the scalar exponential remainder after S², use |e^−v−1+v−v²/2|≤min(v³/6,v²/2) for v≥0. Split t=α+β at 1/S. Below it, the cubic bound gives S³∫dt/t, with integrable shape x³. Above it the quadratic bound gives S²∫_(1/S)∞dt t^−2 log(t/R)=O(S³[1+|log RS|]). Thus the primitive local mixed-collar remainder starts at p¹² log p². This agrees with the physical phase-space soft degree independently.

## 3. The actual exceptional ratio: B1,1 quadratic short subgraph

The full B1,3 amplitude has open tree poles from B1,1 and a four-open disk, as in LSWY's soft-source/factorization discussion. For a graph with one bulk line and n_o=2 or 3 parallel open propagators, naive extension of the preceding bound fails when the closed length β≪Σα_i: the external Feynman exponent includes α_i α_j terms not proportional to β. This is a real subgraph of the Euler −1 forest, not merely a test function. The short closed line can connect two linear B1,1 sources (n_o=3) to yield a quadratic annulus insertion on an ordinary open bubble line. With one linear and one cubic bulk/open source (n_o=2) it forms the annulus four-open source; the physical four-open lower matching must remove its p⁴ and p⁶ local pieces.

For the quadratic case put Q=r_parallel². The actual lowest DBI/WZ B1,1 sources are linear in momentum: photon to B2/C2 through F, scalar displacement to graviton/four-form through transverse momentum and scalar pullback. In covariant gauges their contracted polynomial can contain A q_perp²+B Q after rotational averaging and projection on a fixed ordinary component, with coefficient matrices A,B. This describes individual physical leading-source numerators; it is **not** the full signed gauge/translation compensated quadratic vertex. For instance the canonical DBI cross term between NS B2 and the photon is c B_c,μν F_c^μν with magnitude c=κ10 sqrt(T3/2): expand the Einstein-frame determinant and use e^(−φ/2)B=√2κ10 B_c and F_c=√T3 e^(−φ/2)2πα′ F. In Euclidean Feynman gauge for the two-form, each independent μ<ν component has canonical Gaussian measure. The source is 2c F_c,μν; its exchange gives the photon inverse kinetic term −4c² Q times the transverse bulk integral, using transverse F²=2Q A_photon². Thus the individual NS B exchange has nonzero B=−2κ10² T3, A=0 in this chosen chart. It is gauge-dependent off shell; RR exchange, bulk/brane gauge mixing and contact terms must be included before claiming an actual renormalized photon self energy.

### Actual NS/RR photon pair and off-shell gauge dependence

There is a further direct check of the potentially dangerous coefficient. For zero constant axion (sufficient in the zero-instanton perturbative sector), the IIB Einstein-frame NS and RR two-form kinetic weights are e^−φ and e^φ. Canonical two-forms are B_c=e^−φ/2 B/(√2κ10), C_c=e^φ/2 C₂/(√2κ10), and F_c=√T3 e^−φ/2 2πα′ F. The DBI cross term magnitude is c B_c·F_c with c=κ10√(T3/2), as above. The equal-charge D3 Wess–Zumino term is T3 C₂∧2πα′F; after canonical normalization and Euclidean continuation it is ±i c C_c·*F_c (C∧F=(1/2) C·*F). Thus the quadratic NS two-form Gaussian yields −4c² Q I_L in the inverse photon kinetic operator, whereas the imaginary RR source yields +4c² Q I_L because * is an isometry on Euclidean two-forms. The signs refer to integrating out canonical fields in the Euclidean action; the physical Minkowski propagation is its continuation. These **individual Feynman-gauge** B2/C2 contributions cancel exactly at every Q in that common chart. This check does not use a full BRST projector or assume a positive norm for an imaginary Euclidean source.

In general covariant two-form gauge with parameter ξ, the bulk propagator for full ten-momentum K=(r,q) is (P_T+ξ P_L)/K². With two-form inner product (1/2)F_{MN}F_{MN}, P_L F=K∧(i_K F)/K². For the tangent transverse photon r·A=0, F=r∧A, Q=r², so

    <F,F>=Q |A|²,   <F,P_L F>=|i_K F|²/K²=Q²|A|²/K²,
    i_K(*F)=0.

The star in the last equality is the four-dimensional tangent Hodge star; this is just the Bianchi identity. The RR source therefore has no longitudinal correction, whereas the NS source is not conserved at off-shell Q≠0. With a common spectral cutoff e^(−L K²) multiplying the propagator, their summed off-shell inverse kinetic operator is

    Σ_NS+RR(Q)=−4c²(ξ−1) Q² I2_L(Q),
    I2_L(Q)=C∫_L∞ (β−L) β^−3 e^−βQ dβ,
    I2_L(0)=C/(2L),   C=(4π)^−3.

The proper-time representation of e^(−L K²)/(K²)^2 has precisely the (β−L) weight; imposing an independent cutoff on an already split double pole instead is a different contact prescription. This gives an explicit **gauge-dependent EOM coefficient** C₂=−2c²(ξ−1)C/L for this actual summed pair. It is zero for ξ=1, and not zero for general ξ. Gauge invariance of the D3 combination B+2πα′F transforms the open and closed variables together; the accompanying gauge-fixing, sources and BV contacts are necessary. There is no physical symmetry requiring an arbitrary off-shell gauge/self-energy coefficient C₂ to vanish. The *physical* pole mass and kinetic normalization are separately protected. This stronger example is why the finite inherited-stub error below cannot be promoted to a nonzero physical correction: its coefficient can be changed by a legitimate gauge choice unless its source companions are included.

For completeness the *individual* scalar metric source is also explicit. Canonically write X^a=Y^a/√T3, g_{MN}=δ_{MN}+2κ10 h_{MN}; expanding the pullback tension gives the linear mixing κ10√T3 Y^a[q_a h_μ^μ + 2r^μ h_{μa}] (Fourier i/sign understood). In de Donder gauge the graviton numerator on symmetric sources is the identity minus δδ/(10−2). The source tensor S_{MN}=q_a δ^parallel_{MN}+r_μ(δ_Mμ δ_Na+δ_Ma δ_Nμ) has S:S=4q_a²+2Q, tr S=4q_a, hence its contracted graviton numerator is 2q_a²+2Q. With transverse isotropic average q_a²=q²/6, its inverse-kinetic exchange gives A=−κ10² T3/3, B=−2κ10² T3 in the same Euclidean Gaussian convention. This individual scalar source is not separately gauge-invariant off shell. Its RR counterpart from variation of the pulled-back C4 has antisymmetric current with components proportional to q_a C_{0123} and r_μ C with one transverse index, of ordinary 4-form norm q_a²+Q. For a conserved current, the parity-even part of a correctly normalized self-dual C4 exchange would cancel the metric numerator if its coefficient is the BPS static-force value 2κ10² T3 (static q term fixes that value in the absence of other static sources). I have not derived the finite-momentum self-dual projector or the gauge/translation contact terms of this scalar comparison, and therefore do not claim an actual scalar cancellation. The explicit photon transverse result above needs neither that assumption nor the scalar result.

For the closed tube with lower proper time L, define C=(4π)^−3,

    I_L(Q)=C∫_L∞ dβ β^−3 e^−βQ,
    J_L(Q)=3C∫_L∞ dβ β^−4 e^−βQ,
    K_L(Q)=C L^−3 e^−LQ.

These are the actual 6D transverse moments. Integration by parts gives J_L=K_L−Q I_L. Thus a projected quadratic kernel from the above source numerator is

    Σ_L(Q)=A K_L(Q)+(B−A) Q I_L(Q).

Its constant and linear pieces must be matched to the protected translation/gauge kinetic source (no mass shift or unnormalised external propagator). Subtract them in this chart. The remaining Σ_L^sub starts with a local C₂ Q², where

    C₂ = C(3A/2−B)/L,

and a nonanalytic O(Q³ log LQ) term. More precisely division by Q² has the exact representation

    Σ_L^sub(Q)/Q² =
      A C L^−1 ∫₀¹(1−u)e^−uLQ du
      − (B−A) C ∫_L∞ β^−2 dβ ∫₀¹ e^−uβQ du.              (2)

Thus its absolute value is bounded by C(|A|/2+|B−A|)/L for **all real Q≥0**; its first Q derivative grows at most O(1+|log LQ|) near Q=0 and Q times its second derivative is bounded. These bounds follow by one or two differentiations in (2), splitting the β integral at 1/Q; the u integral provides decay for the remaining tail. This is a useful uniform bound on the matched long closed contribution despite the exceptional small parallel momentum. With both adjacent ordinary propagators having lower lengths R, their product is e^−2RQ/Q², so (2) cancels their denominator before integration. With L=R, the degree-ten soft derivative of a residual tadpole with remaining ∫d⁴ℓ e^−Rℓ²/ℓ² is O(1/R) (log factors integrable). This explicitly controls the long portion of the quadratic exceptional corner.

For the four-open corner the analogous finite range L0≤β≤R has scalar moments

    ∂_Q^j I_[L0,R] (0) = (−1)^j C ∫_(L0)^R β^(j−3) dβ,

with extra β powers exactly from transverse numerator moments. After the physical p⁴ and p⁶ subvertex cancellations, the first p⁸ Taylor moment is at most logarithmic in R for these leading tree sources. At fixed |Q|R bounded, higher Taylor terms carry compensating Q powers; they stay of the same p⁸ scaling. Thus the residual ordinary bubble with the protected annulus four-vertex has a degree-ten soft tail of order (1+log R)/R in this matched source class. This is not a computation of all short non-relative compact vertices.

## 4. Explicit finite endpoint trap from an untransported local quadratic term

The short closed subgraph L0≤β≤R (and compact complementary string cell) can instead supply a finite analytic C₂ Q² even when R→∞. Its inverse-propagator nature is important. In the off-shell continuation of the actual double-quartic supersymmetric bubble use its ordinary cut numerator H s² and insert C₂ Q² on one line of the bubble. If the two adjacent Q propagator powers are algebraically canceled but their **independent long stubs are accidentally retained**, its residual scalar tadpole is

    T_R(S) = ∫ d⁴ℓ/(2π)^4 e^[−R ℓ²−2R(ℓ+P)²] / ℓ²
           = (4π)^−2∫_R∞ dt (t+2R)^−2
                            exp[−S 2Rt/(t+2R)], S=P².

Although T_R(0)=1/[3R(4π)^2] tends to zero, its first derivative is exactly

    T′_R(0) = −2R/(4π)^2 ∫_R∞ t dt/(t+2R)^3
            = −4/[9(4π)^2],                                 (3)

independent of R. The degree-ten analytic contribution of this inherited-stub expression, after multiplying C₂ H s² and an extra S, does **not** vanish in the long cutoff limit. The collapsed local tadpole with the redundant two lines removed instead is ∫d⁴ℓ e^−Rℓ²/ℓ², independent of P; its derivative is zero. The difference is a specific finite endpoint term if one omits the matching collapse/coordinate-change companions. The actual individual NS B2 example above already allows a nonzero C₂, proportional to 1/L0, so this is not an arbitrary chosen nonphysical light scale replacing a string source. But the full C₂ may be absent, EOM trivial together with other vertices, or canceled by the source-dependent local field redefinition. Equation (3) is a **regulator artifact in a cut representative**, not evidence of a physical extra D⁶F⁴ coefficient. It quantifies exactly why disappearing soft tail and correct inverse-propagator contact transport are separate conditions.

An operator proportional to Q² in a quadratic action is removable by a local field redefinition; the latter changes quartic and higher vertices and the attached stubs. The complete equality of the matched four-point amplitude under that redefinition must include precisely such finite collapse terms. A proof of uniformity from the positive paired period density alone cannot determine that. Neither does a cut determine the coefficient of this EOM insertion. What is needed is the physical marked quadratic-source matching and its contact/measure terms in the common oriented genus-two cover, or a regulator prescription where their exact cancellation is proved. The independent EOM-TRANSPORT note exhibits the precise ordinary gauge-invariant field-redefinition companion A→A−(c/2)∂·F, whose endpoint factors cancel the modified propagator, and CROSSCHECK evaluates the full long/short covariance partition. Both cancellations are necessary for this type of off-shell term; neither alone establishes the physical string-source matching.

## Conclusion

The genuine primitive mixed collar has a uniform, all-length-ratio degree-ten bound, stronger than homogeneous counting. The potentially exceptional mixed-soft/closed-hard ratio has a concrete description in terms of protected quadratic/four-open subvertices, with quantitative long-bulk control. However the exact finite derivative (3) shows a surviving degree-ten endpoint error if an EOM/inverse-propagator contribution is carried into the wrong collapse chart. Therefore the condition that every short subvertex and its contact/source map is transported is essential; the present calculations do not prove the full abelian permutation/ghost forest enforces it for the actual genus-two Green integrand. The physical paired limit and absolute coefficient remain conditional. No specialist validation.

Run check_uniform.py: exact mixed proper-time coefficient, independent numerical integrals including Gaussian-moment shape bounds, actual bulk kernel identity and uniform estimate, and the exact finite inherited-stub derivative plus independent finite differences.
