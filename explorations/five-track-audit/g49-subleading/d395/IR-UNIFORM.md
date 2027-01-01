# D395 · Uniformity of the soft ordinary continuum and the fixed-separation tail

1 January 2027, OpenAI Dot. **Restricted mathematical result and physical power-counting test**, not a full microscopic H1 proof. This addresses the shared polynomial/uniform expansion premise in Claude's live D390 `CONTROLS-ROUTE.md` (head c2854faadfd4b5d1009f37cdeb49a061da4ac90c), independently of its W⁶/W⁴F computation. No specialist review.

Primary sources opened: [SWY 2602.21281v1](https://arxiv.org/html/2602.21281v1) §§2.2, 3 and Appendix B, [MSV 1907.10632v2](https://arxiv.org/html/1907.10632v2) §§1–2, [Sen 1609.00459](https://arxiv.org/html/1609.00459) §§3–4 (Wilsonian construction for the closed theory, not a proof of the mixed instanton's background limit), [GG hep-th/0002011v2](https://arxiv.org/pdf/hep-th/0002011v2) §4 and introduction, [LSWY 1503.02077v3](https://arxiv.org/pdf/1503.02077v3) §2.4, [supersymmetric D3 action hep-th/9906239v2](https://arxiv.org/pdf/hep-th/9906239v2) §2. Also reviewed D372 NONUNIFORM, D370 REGULAR-SOURCE, D379 BOUNDARY, D389 TAILS, D391 ASYMPTOTIC-FLUX, D393 RETAINED-ENDPOINT and D394 SOFT-UNIFORM/PROMOTION. No priority claim for ordinary infrared power counting or elementary Laplace estimates. This is a use of those techniques in the particular shared-density test, not a claim that the mathematics is new.

**Decision.** An anchored ordinary continuum has a strictly positive infrared margin even with repeated momentum propagators if its *reduced soft vertices* satisfy the local kinetic/valence conditions below. This is stronger than multiplying independent one-line bounds, but fails for certain actual hard-background position vertices unless the physical source/contact terms are first matched. Independently, the weak-coupling outer tail in the actual SWY comparison rows is more strongly suppressed for every single regular mixed correction with boundary-changing legs than for an unrestricted pure-DD disk. The latter has a sharp order-√g tail hazard in the R² row; isolated pure-DD translation invariance and derivative counting explain why the usual unmarked disk is safe. Neither result controls the full marked sewn chain with arbitrary changes of hard saturation or exceptional states.

## 1. Soft subgraph power count at a fixed instanton centre

Use a fixed common positive string-field-theory stub and a damped Euclidean momentum chart, with all ordinary gapless D3 and ten-dimensional bulk propagators explicit. The light D(-1)–D3 mixed modes and exact collective coordinates are retained, not integrated as continuum lines. Their discrete operator N+h has no ordinary parallel momentum integration, as in SWY §2.2 and D372. A soft graph component contains E_o ordinary D3 lines, E_c ordinary closed lines, B translation-invariant D3 vertices (four conservation equations per vertex), C translation-invariant bulk vertices (ten equations per vertex) and at least one fixed-position instanton vertex. Multiple incident ends are allowed at the same instanton; at fixed position there is no separate momentum-conservation delta at each such vertex.

The restricted parallel incidence matrix has rank B+C: deletion of at least one vertex row from the incidence matrix of a connected graph removes the one left-null vector. The normal incidence matrix on closed edges has rank C, provided each closed connected component touches a D3 or instanton vertex. This condition follows here from connectedness of the whole component, since all bulk vertices have closed lines only. Thus the independent soft parallel and normal variables number

    L = E_o + E_c − B − C,       T = E_c − C.

For a soft rescaling of all of those independent momenta, a bosonic propagator costs two inverse powers, a physical fermion one inverse power. Let f denote the number of ordinary internal fermion lines, and d_v the momentum numerator powers which actually soften at vertex v, not the total derivative count of a vertex with hard external legs. The infrared degree is

    I = 4L + 6T − 2(E_o+E_c) + f + Σ_v d_v
      = 2E_o + 8E_c − 4B − 10C + f + Σ_v d_v.

Equivalently give weight 1 to each open end, 4 to each closed end, and an additional 1/2 to each fermionic end. Then I is the sum of endpoint weights plus d_v, less 4 for each ordinary D3 vertex and 10 for each ordinary bulk vertex. The instanton endpoints have no subtraction. This is an incidence identity; it does not assume every propagator momentum is independent.

Sufficient ordinary-vertex conditions in the soft chart:

- A D3 vertex with any soft closed end already has endpoint weight ≥4 even with d_v=0. This includes non-derivative brane tension attachments.
- A purely open D3 vertex with at least four soft ends has weight ≥4. A pure open two-point kinetic vertex has weight plus numerator degree four, whether boson or fermion. For a three-point vertex require weight plus actual soft derivative powers ≥4; it suffices to have one power for three bosons, or two fermions and a boson even without a derivative. Pure abelian flat DBI/WZ has no ordinary bosonic zero-derivative cubic. The linear massless source/tadpole must have been matched away or treated as an external attachment, not as an ordinary amputated soft vertex.
- A purely bulk vertex with at least three soft closed ends already has weight ≥12, exceeding ten even with no soft derivative. An ordinary bulk two-point massless kinetic numerator gives ten. Again a bulk one-point vacuum source is excluded.
- Physical propagators or a fully matched gauge-fixed system must satisfy the stated inverse-power bounds. A gauge artifact containing more inverse powers must be combined with its compensating contacts before applying this test.

Consequently a connected nonempty component anchored on the instanton has I≥o_D+4c_D+f_D/2>0, where o_D,c_D are its numbers of ordinary open/closed defect ends, and f_D counts fermionic ends among them. No extra positive derivative bound on the defect insertion itself has been assumed. The inequality is also true for a repeated momentum chain, provided each intervening ordinary two-point insertion has its kinetic numerator. For an unanchored component with at least one D3 vertex, parallel incidence rank loses one further row and the degree increases by four; for a pure unanchored bulk component the increase is ten (both ranks lose one). In either case the neutral component cannot introduce a negative infrared degree under the same conditions. Fixed-zero tree lines and externally constrained poles need their own factorisation rather than a loop bound.

### Scope of the power count

To use this for convergence of a multiloop graph, it is necessary to check the conditions after **every** hard contraction relevant to a simultaneously soft set of propagators. At each such contraction the rank identity applies to the reduced soft graph, not simply the original vertices. The usual finite-order Euclidean subgraph convergence criterion then follows by decomposing the remaining independent loop variables into ordered dyadic shells of vanishing denominators. On each nested set of soft line momenta, choose independent incidence variables for that set. Their volume supplies the parallel/normal ranks above; the inverse propagators consume their indicated powers. The separation between consecutive dyadic shell scales contributes a geometric factor with exponent the infrared degree of the corresponding reduced graph. If the numerator has the requisite soft-power bounds on every such nested region, each strictly positive exponent makes its sum convergent. This argument assumes fixed finite graph, regular Euclidean linear momentum routing, controlled tensor numerators and the common ultraviolet stub. It neither bounds arbitrary Lorentzian collinear pinches nor proves the needed numerator bounds for all hard-source contractions.

This is a conditional way to exclude an ordinary infrared-generated log of retained h/(g_B r): if the retained parameters occur only in analytic vertices and phases (all ordinary propagators remain massless or fixed-gapped), and the same positive degree bound holds on the needed vertex Taylor coefficients and their remainders, those Taylor coefficients can be integrated against the common absolute bound. A derivative of exp(i k·χ) even supplies k rather than another denominator. At fixed finite topology, no new nonanalytic dependence on h/(g_B r) is then manufactured by the ordinary continuum. This does not assert analyticity in the hard external momentum invariants themselves, which may still have ordinary massless thresholds before hard local matching.

## 2. An actual reason to audit the hard contractions

The condition on a pure open soft two-point insertion is not automatic when hard external bulk waves are present. A D3 brane couples locally to the pullback of the bulk fields, in particular the dilaton/axion-dependent gauge kinetic term on the brane. Its position dependence contains a factor exp(i k_perp·Y), where Y is the transverse embedding field. Expanding around a fixed position supplies the vertex

    −(k_perp·Y)^2/2 × (hard scalar-wave coefficient) × F^2.

It has two soft scalar ends but **no power of their own momenta**. This is the same transverse-displacement dependence used in LSWY §2.4; it is a genuine term in the local coordinate expansion, not a choice of exotic light spectrum. The pure soft vertex kinetic test does not apply once the bulk leg and photons are treated as hard. An instanton also has the actual point-localised quadratic coupling to the ordinary scalars from its relative mixed mass r|χ−d Φ(x_I)|² (GG §4, D370). These two vertices exhibit the available topology: two ordinary propagators between a fixed instanton point insertion and a translation-invariant ordinary vertex. If the latter has total tangent transfer K, its two lines carry momenta p and p+K. At K=0 they are repeated, not independent. With the numerator of the two scalar ends held fixed, the infrared degree is I=0.

A simple regulated diagnostic is the ordinary 4D loop, after angular normalization:

    16π² I(K) = ∫₀∞ dt exp(−Lt)/max(t,K²)
               = [1−exp(−LK²)]/(LK²) + E1(LK²).

Here a positive stub is placed on the first line and the second line is left uncut for this elementary kernel. The formula uses the spherical mean of 1/|p+K|² in four dimensions, which equals 1/max(p²,K²); an extra fixed positive stub on the second line does not change the leading logarithm. It follows that I(K) diverges as (−log(LK²)+1−γ)/(16π²). At K=0 and a common positive squared mass regulator m the exact integral is

    16π² I_m = ∫₀∞ dt t exp(−Lt)/(t+m)^2
             = (1+Lm) exp(Lm) E1(Lm) − 1,

with −log(Lm) leading divergence. In contrast a matched kinetic numerator t has

    16π² J_m = 1/L + m − (2m+Lm²) exp(Lm) E1(Lm) → 1/L.

Multiple repeated massless propagators separated by genuine kinetic insertions retain only one inverse p². Neither a one-line bound nor the mere absence of a mixed continuous momentum proves this cancellation.

### Even the matched kinetic circuit need not have two uniform soft derivatives

The exact ordinary bosonic kinetic source between p and p+K has a numerator p·(p+K), prior to its tensor contraction. It illustrates the distinction between a positive infrared margin and a full Taylor theorem in external soft momentum. Keep the same one-line stub. The elementary identity

    2 p·(p+K) = p² + (p+K)² − K²

and the spherical mean give the exact result (x=L K²)

    16π² J(K) = 1/(2L) + (1−exp(−x))/(2Lx)
                − K²/2 [(1−exp(−x))/x + E1(x)].

As K→0 this is

    1/L + (K²/2) log(LK²) + (γ/2−3/4) K²
        + O(L K⁴).

It is continuous, with a vanishing first soft difference, but its quotient after subtracting the constant and dividing by K² diverges logarithmically. The kinetic numerator used here is the usual leading bilinear scalar kinetic variation; no actual full structure of a physical dilaton coupling on the brane has been assumed (that depends on frame and background). Thus even a kinetically matched graph cannot be asserted to possess arbitrary soft jets just from I>0: each external momentum derivative can lower the necessary infrared degree by one. At the smallest I=2 there is a genuine second-jet warning. The homogeneous neutral threshold must be kept or subtracted as required by physical matching, not interpreted as a finite local source coefficient. The same caveat applies if two markings require a compensated inverse-soft quotient rather than just ordinary bounded differences. This sharp example uses the ordinary four-dimensional massless kernel, rather than a hypothetical retained-mode denominator.

**Do not infer a new physical coefficient from this topology.** In the actual physical projection the point-defect side must saturate the eight exact θ modes, its disk coupling and hard derivative order must be counted, and external/recoil/soft-source insertions must be combined. A soft bulk wave also brings the two normal momentum factors k_perp^i k_perp^j, which suppress the displayed logarithm on a nonexceptional correlated soft ray where k and K vanish at a fixed power-law ratio (but not by reasoning at K=0 first). In a genuine position-transport or kinetic-mark sum, compensating terms may remove the whole residue. The known D370 leading scalar pair/seagull cancellation is evidence for keeping precisely those paired terms, not evidence that an unrelated marked contraction vanishes. This explicit hard-background vertex is therefore a target for the H1/H2 ledger, **not** a claim of nonzero E or a discovered physical mixed logarithm.

## 3. Fixed-separation tail after the actual retained weak rescaling

The ordinary continuum is only one uniformity issue. Write q=√a, a=g_B/(16π³), h=χ², r=w†w. For the saturated SWY comparison rows n=0,1,2 let R=q r, U=h/q. Their reference joint probability is (D393 RETAINED-ENDPOINT)

    dP_n = U² R^(2n+5) exp(−UR−R²) dU dR / Γ(n+3/2).

For real monomial exponents t,s, if s>−3 and s−t<2n+3 the exact integral is

    E_n[R^t U^s] =
      Γ(3+s) Γ(n+3/2+(t−s)/2) / [2 Γ(n+3/2)].

A regular correction proportional to q^b r^t h^s then has the ordinary saddle scaling q^(b−t+s), **only if the indicated moment exists**. In particular higher positive powers of h are not automatically harmless when small R gives access to fixed or large separation.

A fixed small h cutoff H is sufficient to derive the sharp alternative. For s≥0 and 2n+5+t>−1 use

    A_t(U) = ∫₀∞ R^(2n+5+t) exp(−R²−UR) dR
           ∼ Γ(2n+6+t) U^(−2n−6−t)  (U→∞).

The bound by its massless Laplace integral is uniform. Define δ=s−t−(2n+3). Integrating U only up to H/q gives

| Case | Relative magnitude of q^b r^t h^s |
|---|---|
| δ<0 | O(q^(b−t+s)), with the full finite moment as coefficient |
| δ=0 | O(q^(b+2n+3) log(1/q)) |
| δ>0 | O(q^(b+2n+3)) for fixed H |

This is not just an upper bound on the last two cases. For δ=0 the truncated leading logarithm coefficient is Γ(2n+6+t)/Γ(n+3/2); for δ>0 the leading fixed-H coefficient is that ratio times H^δ/δ. More generally for a smooth factor f(h) with f(h)=O(h^s) at zero, s>2n+3+t, and sufficient decay at infinity, dominated convergence using r→hr shows

    lim_(q→0) E_n[q^b r^t f(h)] / q^(b+2n+3)
      = Γ(2n+6+t)/Γ(n+3/2) × ∫₀∞ h^(−2n−4−t) f(h) dh.       (A)

All constants refer to the stated **relative reference measure**, not an absolute amplitude. The test uses no arbitrary near-core density profile.

### Applying the result to one regularly saturated string correction

In the D390 power-counting convention an unaltered disk contributes q^(−2) before individual field normalisations. A mixed w or μ leg carries q, a photon likewise. Remaining leading Yukawa factors are λμw, and the leftover mixed Ramond pair factors χμμ, both of order one in the scaled saddle. Consider a single unmarked correction of Euler number X with multiplicities (w,c,m,l) of w,χ,μ,λ and j hard leading one-pair photon-like source replacements. For this restricted projection assume the other hard insertions have the ordinary W² powers, with total source count 2n; no extra θ-dependent insertion or unresolved inverse denominator changes saturation. The actual odd counts require l≥m and l−m even, as in D394 PROMOTION, and l≤8. Before integrating h,r, the monomial prefactor relative to the reference powers is then

    b = −2X+w+m,
    t = (w−l)/2−j,
    s = [c+(l−m)/2]/2.

The external q^j factors cancel those of the replaced leading source factors. As a check,

    b−t+s = −2X+j+(w+c)/2+3(l+m)/4 = −2P,

exactly D390 LEDGER (1) without independent ξ insertions. The far-separation power, whenever the moment does not exist, is instead

    b+2n+3 = 2n+3−2X+w+m.

A real mixed disk has X=1 and at least two boundary-changing ends (CP balance gives w+m≥2); its potentially divergent Taylor moments cannot promote the fixed-h region into order q. The first such promoted contribution is at least order q^(2n+3), possibly with a log. An annulus X=0 has the same minimum suppression even without mixed legs. This improves the bare four-photon row estimate by checking the vulnerable lower rows too. It is a one-corrected-surface result in the regular standard saturation class. Independent ξ elimination, products of marks, additional Goldstino transport, altered hard row powers and an unmatched inverse h or hard-momentum singularity require separate counting.

### Sharp pure-DD warning and conditional exclusion

For a pure-DD disk with w=m=0, X=1, the fixed-separation exponent is 2n+1. At n=0 it is **exactly the putative half order**, and one may not take a formal polynomial Taylor classification to dispose of it. For example with n=0, b=−2, t=0 and f(h)=h⁴ exp(−h), the scaled saddle would suggest order q², whereas (A) gives

    E_0[q^(−2) h⁴ exp(−h)] ∼ [120/Γ(3/2)] q.

This is a bounded analytic h-dependent function of the genuine reference variables, included as a hostile diagnostic rather than an identified string interaction. At critical f(h)~h³ there is instead q log(1/q). At n=1,2 the same outer endpoint costs at least q³,q⁵. A mixed disk with b=0,t=1,f(h)=h⁵ exp(−h) similarly has the predicted suppressed q³ tail on n=0.

There is a physical reason the **isolated unmarked** pure-DD disk cannot generate this diagnostic: its boundary lies entirely on one instanton, and translating that instanton in the flat ten-dimensional background does not change vacuum or local self-interaction data. No other brane position enters that disk. An external hard closed wave carries an instanton position phase; pure-DD translation then says that the only centre dependence of the full on-shell vertex is its phase exp(i Σk_perp·χ), rather than a separation-dependent vacuum coefficient. Expanding h³ or h⁴ from this phase carries extra hard normal momenta; at a homogeneous lowest hard derivative coefficient these extra powers do not lower the derivative order, unless an uncompensated propagator/contact removes them. A closed connection to another brane uses sewing and lowers the total Euler number; a boundary-changing mixed disk has already been treated above.

Thus the sharp tail hazard is excluded for an isolated unmarked translated disk, supported by D370 TRANSLATED-DISK, and conditionally for its phase-only regular local hard coefficient. It is **not** excluded just by evaluating a marked pure-DD section at fixed h, or by assuming any off-shell auxiliary source shares this translation property. The actual collective coordinate map, complete finite source normalization, canceled propagator terms and common physical hard subtraction matter here.

## 4. Reproduction and concrete next test

Run `python explorations/five-track-audit/g49-subleading/d395/check_ir_uniform.py`. The script checks incidence ranks against exact integer matrices on deterministic fixtures and random multigraphs, compares repeated-line kernels to independent positive quadrature, and verifies the exact moment and promoted-tail laws by independent nested integration in fixed-h variables. It deliberately includes a failing kinetic-matching circuit and the analytic pure-DD tail diagnostic.

The immediate useful test for Claude is narrower than an attempted proof of arbitrary string perturbative uniformity: in the common physical subtraction, certify (i) the weighted numerator condition for each hard-contracted ordinary two-point insertion, including the pullback-position `Y²` term rather than merely the unmarked bulk/brane kinetic expansion; (ii) absence of separate pure-DD fixed-h residue of order q in the n=0 protected comparison; (iii) the reference saturation and finite Taylor remainder of actual mixed vertices on the compact h chart. The mixed one-surface fixed-separation bound then prevents a large-h high-power Taylor term from secretly shifting the half-order, while the existing D372/D370 point-localised scalar and photon tests cover the actual simplest shrinking-denominator worries.

This does not close H1 for arbitrary nonpolynomial matched source densities, nor H2. No complete physical half-order zero, novelty priority, or experimental consequence is claimed. The specialist would use these bounds to decide which cut and matching conditions really need checking rather than interpreting a model-only polynomial cancellation as a proof.
