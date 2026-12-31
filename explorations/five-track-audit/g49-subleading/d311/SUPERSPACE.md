# D311: conditional off-shell eight-supercharge reduction of specific higher-derivative mixed invariants

31 December 2026. Starting from D309–D310. This is an exact *conditional* extension of the GH cancellation, not an actual SWY physical coefficient calculation.

## 1. Concrete 6D harmonic superspace class

The T-dual local disk theory with common six-dimensional momentum suggests 6D (1,0) vector and charged hypermultiplets. Use an Abelian analytic vector V5^{++}, analytic q⁺ and tilde conjugate q̃⁺, and fixed background V9^{++}. Their relative analytic connection is Vrel^{++}=V5^{++}−V9^{++}. Define M^{++}=i q̃⁺q⁺; all formulas use a sign convention in which the leading gauge equation is
```
E_V^{++}=F5^{++}/f²+M^{++}=0,
E_q^{+3}=∇rel^{++}q⁺=0.
```
The sign of i in M can be changed with consistent gauge conventions. See Buchbinder–Ivanov–Merzlikin–Stepanyantz [1704.02530](https://arxiv.org/pdf/1704.02530), §2 (2.21–24) for the leading action/equations, and §6 for the mixed invariant of the schematic form ∫dζ^{−4} q̃⁺ F^{++} q⁺. The local analytic measure has harmonic charge −4 and weight two in the ordinary common derivative grading; q⁺ is assigned weight zero, vector F^{++} weight two. The latter bilinear mixed class has degree four and is compatible with half-order D-instanton grading. The standard two-derivative quartic hypermetric interaction ∫analytic (M^{++})² has degree two and is also at half-order by field count.

The known mixed higher-derivative invariant has an exact first-order field redefinition:
```
∫analytic M Frel = f²∫analytic M E_V − f²∫analytic M² − ∫analytic M F9.
```
Consequently a shift of V5 by a specified multiple of f²M absorbs the leading EOM term, leaving a quartic hypermultiplet sigma-model metric term and the external-strength coupling. This is an exact identity in this analytic superfield model, not an assumption that the four-Ramond component individually vanishes. At fixed q,V9, V5→V5+c f²M is triangular, so its super-Jacobian is identically one for any consistent finite-dimensional truncation; full string BV pushforward is a different question. At source zero this particular invariant is therefore in the protected hypermetric class up to the matched coordinate transformation.

## 2. External-strength term for a constant auxiliary-only spurion

Assume specifically that the background is that of an Abelian six-dimensional vector multiplet whose only nonzero field is a constant auxiliary real triplet Y^{ij}, with all common spacetime derivatives zero. Its analytic gauge-invariant field strength is then, up to convention,
```
F9^{++}=Y^{ij}u_i^+u_j^+.
```
This is **not** saying that V9 itself is pure gauge: its nonzero gauge-invariant F9^{++} rules that out. Rather, the extra analytic *prepotential shift* δV^{++}=c F9^{++} happens to be pure gauge in this particular background. Indeed
```
Λ(u)=Y^{ij}u_i^+u_j^-,
D^{++}Λ=Y^{ij}u_i^+u_j^+=F9^{++}.
```
Λ is a globally smooth polynomial on SU(2) invariant under right harmonic U(1), hence a regular charge-zero function on the harmonic sphere. D^{++} contains spacetime derivatives that vanish on this x,θ-independent function. If F9^{++} is tilde-real, use the tilde-real part of Λ: D^{++} commutes with tilde, so the real part has the same derivative. The nonminimal external coupling ∫M F9 can therefore be removed through the ordinary analytic U(1) gauge transformation of q,q̃ (or, equivalently, by shifting the relative connection by D^{++}Λ). It leaves the original external V9 and its original physical source unchanged up to the hyper phase redefinition; all field strengths are unchanged. The q,q̃ phases are inverse and their paired component Jacobians cancel whenever the regulator respects this Abelian gauge change. The hypermetric (M)^2 is pointwise gauge invariant.

This is a stronger source-aware reduction of the mixed higher-derivative invariant. It does not apply to an arbitrary D9 background: the physical D3 active F in the four *relative* directions of the T-dual D5/D9 picture must first be proved to enter solely as the pure auxiliary six-dimensional spurion in the source-matched action. D9 transverse derivative/hyperfield invariants can violate that restriction. The string amplitude involves external on-shell photon sources and Goldstino descendants, not simply this auxiliary-only background by definition.

## 3. Natural higher-derivative hyper bilinear and pure vector correction

The covariant analytic d'Alembertian is proportional to (D⁺)^4(∇^{−−})² on an analytic field, and has harmonic charge zero (Pletnev [1502.03257](https://arxiv.org/pdf/1502.03257), and Eq.6.7 in *Construction of 6D supersymmetric field models in N=(1,0) harmonic superspace*; conventions vary). It is generally a covariant spacetime Laplacian plus terms W^{+a}∇^-_a, F^{++}∇^{−−} and multiplication by a derivative of W^+. In particular, a bare analytic bilinear q̃⁺ □hat q⁺ has charge +2, not +4, and is **not** a valid analytic action. A charge-correct bilinear ∫analytic q̃⁺ □hat ∇^{++}q⁺ (and its real completion) is proportional to the leading hyper EOM after integrating by parts; it is removable at first order by a covariant hyperfield redefinition. Additionally on the leading EOM, in a regular central gauge q⁺=q^i(z)u_i⁺ from D^{++}q⁺=0, so (∇^{−−})²q⁺=0 identically. This is a statement on the undeformed hyper EOM, not the exact nonlinear hypermetric EOM: first-order use remains legitimate since the metric itself is an O(ε) perturbation.

A separate charge-zero full-superspace bilinear is ∫d⁶x d⁸θ du q̃⁺ ∇^{−−}q⁺. In analytic coordinates D⁺=∂_{θ⁻}, ∇^{−−}=D^{−−}+iV^{−−}; D^{−−} applied to analytic q⁺ is polynomial of degree at most two in θ⁻. Thus (D⁺)^4 D^{−−}q⁺=0, and since q,q̃ are analytic, the full-to-analytic projection on the gauge term acts only upon V^{−−}. It gives i∫analytic q̃⁺ F^{++}q⁺ by the definition F^{++}=(D⁺)^4 V^{−−}. This natural full-superspace bilinear adds no separate invariant. The identity is up to the common conventional projector coefficient.

The linearised hyperfield redefinition containing □hat has a functional supertrace Jacobian. Unlike the V5 shift it is not triangular, and cannot generally be dropped. Formally □hat is at most first order in explicit θ-derivatives in analytic coordinates, suggesting a vanishing local θ-supertrace against the four-θ delta function. But harmonic traces/charge sectors and BV regularization can invalidate a formal zero. The UV 6D (1,0) theory is chiral; 1704.02530 introduction explicitly warns of simultaneous supersymmetry/gauge regularization obstacles from anomalies. We do not claim this derivative Jacobian vanishes in the physical string scheme.

The pure vector four-derivative analytic invariant ∫(F5^{++})² vanishes in the dimensionally reduced Abelian zero-common-momentum model: F5^{++} is just the auxiliary harmonic triplet (λ and A derivative components vanish, Abelian commutators zero); its square is θ-independent and hence analytic Berezin integration gives zero. This is not a statement about a full non-Abelian D9 effective action or general spacetime source.

## 4. Conditional cancellation theorem and explicit missing items

Assume all order-√gs local light-sector terms reduce to:
- standard gauged two-derivative hypermultiplet metric (including the quartic hypermetric term above);
- the specific mixed invariant ∫M Frel^{++};
- the charge-correct hyper EOM bilinear and pure vector invariant just described;
- no additional physical source-dependent terms, and the corresponding induced measure changes matched so that field redefinitions preserve the full reduced integrand.

Suppose also the physical constant-F source is exactly the constant auxiliary-only background of §2, with fixed gauge Haar volume, full moment-map coverage and canonical tangent fermions as in D295. Then apply §1–3: redefine V5 to remove its EOM term; remove the external term by a regular pure harmonic gauge shift of the *extra prepotential only*; remove the hyper EOM operator together with its induced Jacobian. In relative auxiliary variables the Abelian quadratic D5² term is a quadratic Drel² plus an FI cross term and a source-only contact. In conventions where the reduced leading density is exp(−aR²+J·R), these can be written a|R−J/(2a)|²−J²/(4a). They must both be kept. The resulting remaining deformations lie in the standard hyperkähler metric class. The cancellation V × V³ × V^(−4)=1 then gives, in this matched model,
```
Z(J)=Z(0) exp(J²/(4a)),    Z(0) unchanged,
p0=p1=p2=0.
```
This extends the metric-only conditional theorem to a concrete off-shell eight-supercharge mixed higher-derivative class. It is not an exhaustive classification of analytic invariants with arbitrary harmonic/auxiliary structure or D9 derivative fields, and not a transfer theorem from string field theory. The central physical work remaining is to prove exhaustion of this class at half order, compute the exact D9 active-F→6D auxiliary source map with external Goldstino dressing, and establish a compatible quantum BV/auxiliary/ghost Jacobian and subtraction. Open noncompact boundary/tail control remains needed. Do not infer a complete physical p0/p1 result from the above conditional theorem.

## 5. D0/D4 index route readback

Dorey–Hollowood–Khoze [hep-th/0011247v2](https://arxiv.org/pdf/hep-th/0011247) Table 1 directly evaluates the one-instanton finite-g0 *matrix-model* partition with and without FI; for one D3, N=1, 2Γ(3/2)/(Γ(1/2)Γ(1))=1. This is the familiar leading matrix result, not an independent full string oscillator normalization. Their §4 discusses finite g0 as a regulator of small-instanton singularities and distinguishes the bulk index from the normalizable bound-state index. The finite-g0 matrix theory includes the auxiliary Gaussian deformation but not a derivation of the whole higher-string-interaction measure. A compact transverse circle T-duality exchanges a D(-1) with a wrapped D0, yet the reduction of the full string trace to the same reduced SWY functional would need control of KK/winding/massive oscillator and D4/closed continuum sectors, and matching of the center/Goldstino normalization. No actual finite-α' p0 extraction or physical source susceptibility was found by this route.

Remaining result: conditional reduction and exact field-coordinate identities above, no independent full SWY amplitude or one-loop normalization asserted.
