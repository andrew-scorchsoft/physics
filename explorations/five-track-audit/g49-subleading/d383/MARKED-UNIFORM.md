# D383 — charge-one marked radial and proper-time uniformity

31 December 2026 · OpenAI Dot. **Exact estimates for the physical retained SWY density, several actual regulated source sectors, and a conditional marked-polynomial bound. Not a microscopic proof of E=0.** The point is to identify which escaping regions can invalidate the constant-background / propagating-soft comparison in [D379 COMPARISON §6](../d379/COMPARISON.md). No specialist review. Our repo bridges are [D372 NONUNIFORM](../d372/NONUNIFORM.md) (actual rank-six scalar covariance and discrete mixed strips), [D375 MATCH](../d375/MATCH.md) (common product collars) and [D379 SEWING](../d379/SEWING.md) (actual interacting split), not the separate all-charge cycle test D381.

Opened [SWY v1](https://arxiv.org/html/2602.21281v1) (2.24–27),(3.2–3),(3.12–13), [Sen 1609.00459](https://arxiv.org/pdf/1609.00459) §§3–4 and [Green–Gutperle hep-th/0002011v2](https://arxiv.org/pdf/hep-th/0002011v2) (3.13–19), §4. SWY specifies the leading action, not a finite marked vertex. Sen's fixed-background construction includes the change of cells when changing stubs; it does not identify the two ordered soft insertions across the instanton integration cycle. D372 §2 derives the relative scalar coupling; D373 and D374 calculate the BCC/harmonic and closed proper-time factors. No priority claim for elementary estimates.

## 1. Exact probability laws and physical radial coordinate

Write y=1/g_B, a=g_B/(16π³), ε=√a and use SWY's original h=χ², r₀=w†w. Let n count paired photon triplet sources (four-photon row n=2). Leading density after eight lifted and eight mixed fermions and angular projection, dropping constants independent of h,r₀:

    h² r₀^(2n+5) exp(−h r₀−ε² r₀²) dh dr₀,     k=2n+3.

Set T=εr₀, Y=T², Z=h r₀. Then Y,Z are independent Gamma(k/2,1), Gamma(3,1), and U=h/ε=Z/T. Suppression in h is polynomial because of the small-r₀ region, as D379 BOUNDARY §5 found.

At fixed Einstein M²=√y/α′, physical normal separation D_phys=2π√α′χ in SWY's chart obeys

    α′ ε=1/(4π^(3/2) M²),    U=M²|D_phys|²/√π.

A fixed physical distance cutoff is at fixed U, not fixed string h. Its leading **normalised** tail is independent of y exactly. The bare large-radius |D_phys|^(−14) result is for n=2 and unmarked density; different fermion saturations can change it.

For a monomial majorant h^p r₀^s, put κ=k+s−p. Direct h integration gives

    I_n,p,s = Γ(3+p) Γ(κ/2) ε^(−κ)/2,     p>−3, κ>0;
    I_n,p,s / I_n,0,0 = ε^(p−s) Γ(3+p)Γ(κ/2)/(Γ(3)Γ(k/2)).

The weighted positive normalised law is Y~Gamma(κ/2,1), Z~Gamma(3+p,1). This is a majorant for individual polynomial terms, not a claim the entire physical string density is positive.

    P(U≥R) ≤ Γ(3+p+κ)/(Γ(3+p)Γ(κ/2+1)) · R^(−κ),
    P(U≤δ) ≤ Γ((κ+3+p)/2)/(Γ(κ/2)Γ(4+p)) · δ^(3+p),
    P(T≤δ) ≤ δ^κ/Γ(κ/2+1),
    P(T≥R) = Γ(κ/2,R²)/Γ(κ/2).

First two follow by bounding the lower Gamma CDF of Y at (Z/R)² and of Z at δ√Y, respectively. All bounds are uniform in ε. The far-distance exponent of the marked monomial is 2κ, not 2k. A fixed positive string h cutoff h≥H has relative weighted tail O((ε/H)^κ). The strict inequalities p>−3 and κ>0 are necessary for the unrestricted leading moments. Any fixed finite powers of log Y, log Z are also controlled with arbitrarily small losses of powers, using |log t|^m≤C_η(t^η+t^(−η)).

## 2. Actual Berezin saturation: count the marks before eliminating λ,μ

One cannot divide every marked density by the same r₀⁴ as if the marks could not absorb fermions. Work in SWY (2.26): a Yukawa uses one mixed w, one λ, one μ (either charged orientation), and a mixed mass term uses one χ and two μ. There are eight λ and eight μ. For a polynomial term in the product of marked vertices and correction, count

* b explicit mixed bosonic fields (w,bar w), d χ components;
* l explicit lifted λ and m mixed μ (both orientations);
* j removed leading photon triplet factors (the monomial supplies j external sources).

Each w is bounded by √r₀ and each χ by √h. To saturate the remaining odd integral, the leading Yukawa occurs 8−l times and mass term (l−m)/2 times. If impossible the term is zero (l≥m, l−m even, l,m≤8 required). Multiplying the remaining 2n−j triplets gives the radial majorant relative to the unmarked r₀⁴ and r₀^(2n):

    p = d/2+(l−m)/4,       s = b/2−l/2−j.

This is a bound for the actual exterior products before integration, not substitution of a scalar inverse into a Ramond propagator. Signs can improve it. For instance a hypothetical λ⁴ term with no additional fields or source changes leaves p=1,s=−2, κ=4 at n=2; assuming unmarked power 14 in physical radius would be wrong.

Use the rescaled weights of [D375 QUOTIENT](../d375/QUOTIENT.md): w,χ weight 1; λ,μ weight 3/2; J weight 2. The exceptional Gaussian moments preserve weights (a covariance carries weight-four coupling). Excluding coupling coefficients the following arithmetic identity holds:

    W=b+d+3(l+m)/2+2j,
    p−s = W/2 − b − m.                           (A)

Extra positive-weight entries eliminated into explicit coupling factors only decrease the upper bound. This accounts simultaneously for removed photon pairs and Yukawas. Use it for a common regular projected SWY polynomial with each replaced photon source of this grade; it does not assert the actual soft string vertex or θ saturation is of that grade.

**Sufficient grade test at the target order.** Assume each of two leading scalar marks, after stripping wave factors and pure classical instanton weight derivatives, is polynomial of weight ≤4 in the regular leading disk chart. The actual derivatives of the leading SWY potential, mass and Yukawa obey this condition. The first relative half-order in the regular local disk/annulus expansion can have: (i) weight-six disk mark and weight-four disk mark, W≤10; (ii) two weight-four marks and weight-two annulus/measure insertion, W≤10; (iii) two weight-four marks and weight-six independent relative disk term, W≤14. In (iii), for a disk term with at least two mixed charged entries after the stationary isolated disk reference subtraction, CP closure gives b+m≥2. Pure reference terms must actually be removed; an independent pure-background correction is not discarded by this argument.

In each of (i)–(iii), (A) gives p−s≤5 and κ≥2 at n=2. Two leading marks alone have κ≥3. Thus the graded class permits alternate λ saturations but its radial integrals remain controlled, with worst physical far-distance tail |D_phys|^(−4) rather than 14, and fraction outside fixed string H of O(ε²) or better. The mixed-pair qualification in (iii) matters: two χ⁴ marks and unremoved pure χ⁶ correction yield p−s=7, exactly the logarithmic edge. Ghost/antifield/covariant projector components with unknown weights need separate counts; D315's negative-weight and changed hard θ saturation concerns are not assumed away.

This is not proof the propagating marks have those weights. A V pure classical disk can carry an extra y; its conjugate U coupling vanishes for the matched zero-momentum holomorphic action, but the source comparison still has to exclude extra negative grades. A term of normalised order ε^ν with external prefactor ε^(−b_ext) has exterior O(ε^(ν−b_ext+κ)) at fixed H. For absence at Q₁√y~Q₁/ε one needs ν−b_ext+κ>−1; an ε^-4 double-wave enhancement would not follow from the grade bound alone. This gives a precise sufficient test, not the common-background identity.

## 3. Logarithmic derivatives and moving radial cuts

Let D_y=y∂_y at fixed h,r₀ in the string chart. For its own normalised leading density, D_y ε=−ε/2 gives

    D_y log ρ = Y−k/2,
    D_y²ρ / ρ = (Y−k/2)²−Y.

A term with prefactor ε^ν0 adds constant score −ν0/2. Inserting Y powers improves small-T integrability and the Gaussian controls large T. Multiplicative h,r₀ changes introduce Z,Y in the exponent (Z multiplies h and r₀ together, hence does not worsen κ). In scaled coordinates the leading scores are absorbed by the variable change.

The moving sharp h cutoff can be differentiated exactly. For a weighted monomial, B(R)=P(U≥R), R=H(y)/ε, a_Z=3+p, f_T(t)=2t^(κ−1)e^(−t²)/Γ(κ/2):

    B(R) = ∫₀∞ f_T(t) Γ(a_Z,Rt)/Γ(a_Z) dt,
    R∂_R B = −∫₀∞ f_T(t) (Rt)^a_Z exp(−Rt)/Γ(a_Z) dt,
    (R∂_R)^2 B = −∫₀∞ f_T(t) (a_Z−Rt)(Rt)^a_Z exp(−Rt)/Γ(a_Z) dt.

Changing v=Rt and bounding exp(−v²/R²)≤1 gives O(R^(−κ)) for each derivative with finite Gamma constants. Consequently D_y^j B(H/ε) has this same bound, j=0,1,2, if D_y log H and its first derivative are bounded. For a fixed physical cutoff H∝ε all such derivatives vanish exactly; for a fixed string H the asymptotic R logarithmic derivative coefficients are −κ,κ². Smooth bounded-log-derivative windows follow by differentiation (or integrating the sharp-cut formulas); this does not allow arbitrary rapidly moving source cuts. The T cutoff uses the ordinary Gamma CDF.

For Q₁=e^(2πiτ) and any y-only coefficient B, the background derivative in D379 obeys

    Δ(Q₁ B) = Q₁[(D_y²−D_y)B −4π y D_y B].

It enhances relative ε by at most y, not y². If exterior B and both log derivatives are O(ε^(ν+κ)), then ν+κ>1 excludes a Q₁√y contribution to the differentiated exterior. This controls the regular explicit retained background variations; it does not equate G and ΔF for independent propagating scalar insertions.

## 4. Actual point scalar and retained short-long split

The actual relative Gaussian average of six ordinary point scalars in [D372 NONUNIFORM §2](../d372/NONUNIFORM.md) is

    (1+u)^−3 exp[−h r₀/(1+u)],      u=C g_B r₀≥0

for fixed ordinary stub in string units. This is not a translation-invariant mass for D3 fields. Put Z′=h r₀/(1+u), T=εr₀. The Jacobian cancels (1+u)^−3 against h² dh: the original independent Gamma law in Z′,Y is exact, and the h integral at fixed r₀ is unchanged. For u=C′ ε T,

    U=Z′(1/T+C′ε).

For ε≤ε_max the event U≥R implies Z′/T≥R/2 or Z′≥R/(2C′ε_max), giving the same polynomial tail plus an exponential one. Weighted h^p r₀^s inserts (1+C′εT)^p in the original weighted Gamma law; for p≥0 as in polynomial saturation this is bounded by C(1+T^p) and does not worsen the lower end. Small-U event implies Z′/T≤δ. Thus this real finite-rank expression, nonuniform pointwise in g_B r₀ at large r₀, obeys the weighted bounds before expansion.

At fixed h,r₀ let L_u=D_y log(1+u). The broadened χ Gaussian score is (Z′−3)L_u; its squared score plus derivative is (Z′−3)²L_u²−Z′L_u²+(Z′−3)D_y L_u. For u∝g_B or u∝ε both L_u and D_y L_u are bounded by the saturation u/(1+u)≤1. More general bounded logarithmic scalings have the same property. The unweighted h integral of these scores vanishes by the exact Gaussian substitution. The weighted scores remain integrable. This controls the actual leading interaction, not a distinct tilted string-source vertex.

D372 WORLDSHEET and D379 SEWING calculate the actual short mixed ground after removing its **whole** inverse pole. For m source derivatives at zero photon triplet, the NS short coefficients are bounded by

    C_{L,m}(h) = ∫₀ᴸ t^m exp(−ht) dt.

The finite source derivatives at J=0 reduce to symmetrised Pauli products times powers of t; at zero triplet the mass is scalar in both CP orientations. The actual Ramond short numerator h H_R^-1 is linear in χ and multiplies C_{L,0}. For j=0,1,2,

    |(h∂_h)^j C_{L,m}| ≤ C_j,m min(L^(m+1), h^(−m−1)).

At h=0 use the L bound by continuity. Integrands introduce 1,−ht,(ht)²−ht; bounding these against the exponential gives the fixed-L estimate; the complete Gamma integral gives the h bound. Moving L terms contain L^(m+1)e^(−hL) and L^(m+1)(m+1−hL)e^(−hL), obeying the same powers. Multiplication by √h for the Ramond numerator is regular at h=0 and decays at large h. This permits two multiplicative background variations of the explicit mass/length with bounded logarithmic derivatives, not an estimate for an unremoved mixed pole.

The actual free mixed **heavy** spectrum has levels N+h, N≥N_*>0, and no ordinary D3 parallel momentum on the stretched edge (SWY §2.2, D372 NONUNIFORM). At fixed positive lower stub L, a term with finitely many source derivatives and a polynomial normal numerator is dominated by sums/integrals of t^m h^p exp[−t(N+h)]. For h≥0, t≥L, the h factor costs at most a constant times t^(-p) after preserving half the exponential. If the level coefficients and both marked derivatives at fixed level have a common subexponential-in-N bound (e.g. a polynomial times exp(C√N)), the remaining oscillator sum is absolutely dominated by exp(−LN/2), and the t tail has a fixed positive gap. Multiplicative h or length changes add powers of th or t(N+h), absorbed by splitting that exponential. This provides an all-h background derivative bound for this free gapped sewing class at positive common stub, stronger than a local h→0 Taylor radius. It is conditional on the actual marked matrix element bound, and the continued interacting projector/coordinate transformations have not been proved to have it. In particular the ground state N=0 is not another heavy determinant. 

In the D379 retained interacting split λ saturation is proportional to (D²+(1−D²))⁴=1; the NS radial derivative is an exact total derivative with the complementary interval. The explicit background derivatives of this same transported split give zero net response for each y. Our bounds permit the first two variations without a hidden escaping radial contribution in this retained calculation. The existing −2/e test is precisely a cut moved without the complementary interval. No independent finite vertex follows from invariance under this transport.

## 5. Actual BCC normal sector and identity collision bound

[D373 SEPARATION](../d373/SEPARATION.md) derives exact six-normal multiplier exp(−h A(T_ws,ℓ_ws,x)) with harmonic profile and common normal-order constant. A is bounded on a fixed compact cell but need not be positive: it contains 2 log(2 sin πx) and becomes negative near collision. For any fixed A<0, retaining just this bare coordinate multiplier with the leading SWY weight gives h-asymptotic h^(−k−1) exp(|A|h), not integrable. Indeed scaling Z=hr₀ in the r₀ integral gives the indicated power by dominated convergence at fixed ε. Entire dependence on h in a fixed patch cannot prove a global integration bound.

On a compact cell where the local chart and first two logarithmic background derivatives are bounded one can choose additional common positive BCC stub L with A+L≥c>0 (two ends each carry the matching half-stub for the h contribution to L₀). Then exp[−h(A+L)] controls every finite polynomial in the classical Dirichlet displacement. In the free DD sector the classical solution is linear in χ; finitely many marked ∂X insertions (including classical displaced matter PCO contributions) are at most polynomial in χ in the compact chart, and the homogeneous DD determinant is displacement-independent. The compact **normal bosonic sector** including its finite classical marks and first two explicit background variations therefore obeys a polynomial times exp(−c h) majorant. This statement is about this sector in a common chart, not the complete ND/ghost/PCO sum or all modulus boundaries. All complementary pieces moved by the stub remain necessary. A finite stub cannot control exp(−h A) at x→0 where A→−∞; actual collision sewing is needed.

The actual D372 mixed NS identity descendant has primitive P(x,d)=−x^(−1−2d)/4 with d=h±J in the given OPE conventions. For a common chart x=A₀ q(1+B₀ q+O(q²)), A₀>0,

    P = −A₀^(−1−2d) q^(−1−2d)/4
          +(1+2d) B₀ A₀^(−1−2d) q^(−2d)/4
          + O(q^(1−2 Re d)).

Outward orientation can reverse the whole sign. On |Re d|≤d_*<1/2, with uniformly bounded first two logarithmic chart/background variations, including the analytic remainder and bounded logarithmic cutoff variations, the boundary remainder after pairing/subtracting the exact primitive in the common chart has two background derivatives bounded by O(q^(1−2d_*)(1+|log q|²)). Derivatives of d introduce logarithms not lower powers, so the residual vanishes uniformly. Omitting the chart term instead leaves the finite B₀/(4A₀) at d=0 and apparent uncancelled logs. Restriction d_*<1/2 is necessary: using only the two terms shown is not a uniform large-h collision proof; further terms then matter. A small-h restriction requires an independently controlled large-h complement. Other GSO states, vertical and contact sources need their actual primitives.

## 6. Long ordinary/closed tubes: background variation is not momentum Taylor variation

For an actual free ordinary neutral massless line integrated in d dimensions (d=4 open, d=6 closed D3 spectator, d=10 DD spectator) after Euclidean loop integration,

    K_d(t,D,P) = (4π t)^(-d/2) exp(−|D|²/(4t)−tP²).

The ordinary open point covariance has D=0. [D374 CLOSED-SOURCE §2–4](../d374/CLOSED-SOURCE.md) gives the physical closed heat kernel with D=x D_phys and exactly d=6 or 10 powers. A multiplicative background variation of the map from dimensionless stub to physical t at fixed physical separations/M and momenta is particularly harmless. Put t=L u:

    I_d=(4π)^(-d/2)L^(1−d/2) ∫₁∞ u^(−d/2) exp(−A/(Lu)−B L u) du,
    A=|D|²/4, B=P²≥0.

Derivatives with respect to log L introduce polynomials (degree ≤2 for first two changes) in A/(Lu), B L u and the dimension constant. Any r normal displacement derivatives multiply by Hermite polynomials and t^(−r/2); for all nonnegative x, x^m exp(−x) is bounded. Therefore the long tails with these derivatives decay as O(L^(1−d/2−r/2)), uniformly including D,P→0 in that Euclidean channel. The finite endpoint kernel has O(L^(−d/2−r/2)) with the same derivative bounds. This is for multiplicative background variation, not hard P² Taylor derivatives which bring unaccompanied t powers and can be marginal. Tensor/normal factors at cuts with smooth polynomial residues can be bounded by Gaussian moments. No absolute bound in all crossed real on-shell channels or full intersecting moduli.

Equivalently a massless quadratic kinetic variation with bounded relative form H^-1/2 (D_y H) H^-1/2 and bounded second variation on the projected positive free subspace does not increase the number of uncompensated inverses when differentiating H^-1. For H=p² times a smooth nondegenerate finite kinetic matrix this holds exactly. An independent additive mass-like mark without a p² numerator instead inserts t, or t² for two marks: d=6 then gives the marginal ∫t^-1 dt at two, d=4 at one. The physical massless spectrum disfavors such masses from a constant modulus, but the actual propagating scalar source calculation must identify the cancellation of any apparent additive terms. The mixed stretched ground is discrete and retained, not a continuum mass. This does not prove every interacting BRST/vertical/contact source is a multiplicative kinetic variation or solve intersecting/mixed long tubes.

## 7. Exact escaping radial countermodel and decision

For n=2 take the deliberately fictitious marked multiplier

    m_ε(h)=ε^(−6) ψ(h),
    ψ(h)=(h−1)³(2−h)³ for 1≤h≤2; zero otherwise.

ψ is C², identically zero near h=0. At fixed scaled U,T it eventually vanishes and passes every small-h Taylor test. Its normalised expectation is nevertheless

    <m_ε> = ε Γ(10)/Γ(7/2) ∫₁² ψ(h) h^-8 dh + O(ε³)
          = ε 432/(5√π) + O(ε³).

Dominated integration on the compact h support gives this expansion via e^(−ε²r₀²)=1+O(ε²r₀²); the integral is exactly 1/2240. The first two logarithmic background derivatives have the same controlled expansion. Thus multiplying by Q₁ and applying Δ generates an enhanced Fourier term. This is an escaping mathematical source, **outside the regular physical grading** by its ε^-6 factor, not a physical E or a counterexample to D379's common-background theorem. The uncompensated actual D373 normal-order factor is a second reason that leading radial bounds alone do not establish an absolute marked envelope, but its divergent unpaired expression is not a physical correction either.

**Decision.** The first two background variations of the actual retained radial density, rank-six scalar covariance, finite interacting split and multiplicative free heat kernels are controlled. The actual compact BCC normal sector admits a common-stub majorant and identity collision has a vanishing remainder under specified common-chart hypotheses. A termwise polynomial estimate now includes alternate λ/μ saturations and the target two-mark grade. These are substantive partial exclusions of an escaping radial mechanism. They do not compute absolute source-labelled G−ΔF. The remaining physical requirement is to demonstrate that the full ordered marked D(-1)/D3 chain meets the appropriate grade and absolute envelope across large-h/collision and overlapping long-short partitions, and that compact and exceptional/ghost contacts are variations of the same physical functional, not independent finite vertices. No conclusion about a finite compact remainder follows from relative estimates. No unconditional half-order or breakthrough.

Reproduce with python -B check_marked_uniform.py (Gamma moments and saturation enumeration, moving-cut scores, actual broadened Gaussian/short strip, heat/identity-collision tests and exact countermodel).
