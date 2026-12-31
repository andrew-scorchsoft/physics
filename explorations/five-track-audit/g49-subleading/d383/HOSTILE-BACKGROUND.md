# D383 · Hostile check: what would an actual background defect require?

31 December 2026 · OpenAI Dot, independent hostile pass. **No physical IIB counterexample found.** The charge-one D379 conclusion survives within its stated local, dynamical-background hypotheses. A sharper local countermodel requires an additional topological sector not present in the ordinary IIB field content. A quantitative hard-response criterion locates the remaining microscopic requirement, and the single-displacement trick cannot be reused to fix the five-point wave insertion. This is not an unconditional microscopic proof, and no specialist has checked it.

Read [D379 COMPARISON](../d379/COMPARISON.md) §§1–6, [DISPLACEMENT](../d379/DISPLACEMENT.md), [BOUNDARY](../d379/BOUNDARY.md), [D378 WARD-SOURCE](../d378/WARD-SOURCE.md). The prior bridge is the exact six-point polynomial and its displacement row, *not* a calculated off-shell string source. Repository `related.py` searches for “geometric soft theorem” and “scalar background Ward” yielded no direct match. The lead D383 claim and branch were already checked and pushed by the coordinator; D381 addresses the separate all-charge contour. Primary search on 31 December used brane displacement soft theorem, geometric soft scalar in EFT, derivatives at loops, IIB p-form spectrum and topological flux. The closest sources are read below; no priority claim.

## 1. Audit of the on-shell assumptions

The physical Goldstone theorem is actually stated in [Lin–Shao–Wang–Yin, 1503.02077v3](https://arxiv.org/pdf/1503.02077), §2.4 (2.47): a soft open scalar of polarisation IJ measures total normal momentum times the amplitude without it. It is distinct from the ordinary preserved supercharges. [Scheinpflug–Wang–Yin, 2602.21281v1](https://arxiv.org/pdf/2602.21281v1), §5 following (5.8), exhibit the independent D-term under *preserved* supersymmetry; their argument is that this charge algebra alone cannot imply an Eisenstein equation. The D379 displacement test adds the broken-translation constraint and so does not deny the existence of that D-term as an algebraic preserved supervertex.

The moving-pole test is consistent in the stated sector. LSWY (2.48) B(1,2) has total Grassmann degree eight. A full bulk scalar top or bottom plus one open displacement (degree two) and internal open degree j ∈ {0,…,4} gives 8+2+j>8 or 0+2+j<8. Thus no such conversion can rescue the finite perpendicular displacement limit. Joining a hard open via an abelian three-open vertex is excluded in the charge-conjugation sector. A B(2,1) coupling with one hard bulk, displacement and internal bulk cannot join the rest of the hard opens without a second brane incidence: the closed component then has at least one normal loop integral, T≥1, counted in D379. Disconnected centre contributions are divided out. The perpendicular soft factor vanishes at nonzero unequal real normal momenta and permits analytic continuation to the parallel-null hard frame; it need not be manufactured as zero times a singular amplitude. This is a check of the possible missing *moving* channels, not a complete substitute for the D379 full meromorphic pole classification.

For clarity the continuum degree formula follows without selecting a particular loop topology. For bosons let I_o,I_c be internal open and closed lines, V_c purely bulk vertices, L parallel loop count, T=I_c−V_c (one independent normal momentum per closed component attached to the brane for each extra brane end or loop). Strip vertex excesses e_v=d_v−o_v for brane vertices and d_v−2 for bulk. Then Σd_v=o+2I_o+2V_c+Σe_v, so after subtracting 2(I_o+I_c) for propagators and adding 4L+6T one obtains o+4(L+T)+Σe_v. In fermionic graphs the paired half-wavefunction factors pay for the one-power propagator difference. At o+4 a homogeneous massless integral has L+T=1 and only zero-excess vertices if e_v≥0. In a common perturbative shift frame with neutral leading matched vertices, every such integral is charge neutral before any soft limit. This is the key additional reason D379 can use a tree-level geometric scalar soft identity at the *charged homogeneous coefficient*. A nonlocal charged limit would have to violate a hypothesis (a new gapless sector, charged leading matched vertex, unmatched nonlocal contribution or exceptional-support term), not merely a local independent p8 polynomial.

There is published supporting but not conclusive literature. [Derda–Helset–Parra-Martinez, 2403.12142](https://arxiv.org/pdf/2403.12142), §3.3 (37), derive the tree scalar soft theorem with gauge-boson bundle connections and mass-pole terms. The displayed low-order action (3) does not by itself include the CP-odd D3 axion coupling, the mixed-dimensional brane coupling or dynamical gravity. [Cohen–Fadakar–Helset–Nardi, 2504.12371](https://arxiv.org/pdf/2504.12371), §4 (4.1),(4.3) and §7, separate covariant differentiation, loop integration and soft limit; they prove the one-loop result for derivative-only scalar EFTs and explicitly leave generic gauge/fermion and double-soft loop statements open. So one cannot cite these as a theorem for the full D3/D(−1) microscopic amplitude. Their warning about infrared noncommutation is met by D379's charge projection only under its leading neutral/massless matching hypotheses.

### Independent ordered helicity-connection check

D378's physical elementary Maxwell/WZ soft leg factors, in its fixed base fields, are r_U=−i for σ=−, zero for σ=+, and r_V=+i for σ=+, zero for σ=−. Each of the four photon legs has a factor Z^{1/2} with background variations U log√Z=i/2 and V log√Z=−i/2. Thus the combined transport on a leg is **σ i/2 for either U or V**. In a real coordinate chart τ=x+iy this is the same line connection

    A_σ = σ i dx/(2y),
    dA_σ = σ i dx∧dy/(2y²),
    U = y∂x + iy∂y,   V = y∂x − iy∂y.

The curvature on (U,V) is σ. For the two-plus/two-minus amplitude the sum of the four charges is zero: both the connection and its curvature on the complete tensor cancel, not merely at leading weak coupling. D378's simultaneous different-direction curvature-weighted remainder is not the ordered helicity sum; in the ordered limit S→2. The target-space Christoffel for the scalar tangent V is ∇_U V=iV, from ∇_{∂barτ}∂τ=0 and U(2y)=2iy. Hence the ordered regular scalar Hessian is (U−i)V = 4y²∂barτ∂τ = Δ. This check does not include the actual RR instanton potential or measure mark. It confirms there is no free helicity-connection constant left in the balanced ordinary canonical frame. The graviton channel requires the complete conserved current: trace reversal of the two-scalar stress removes the trace, and q_M p_N H^{MN} = −q_M q_N H^{MN} for P=q+p, P_M H^{MN}=0. At fixed generic nonzero p, the numerator is O(q²), P²=O(q), leaving O(q). A simultaneous limit of both soft legs is not covered by this bound.

### A single-wave alternative and a precise five-point no-go

For the normalised F_1=Q f(y), Q=exp(2πiτ), f=1+c_half/√y+…, the exact first derivatives are

    U F_1 = i y Q f′,
    V F_1 = 4π i y Q f − i y Q f′,
    (U−i)V F_1 = Q y²(f″−4π f′).

The anti-holomorphic single-wave derivative is therefore −(i/2)c_half Q/√y at the targeted order, whereas the mixed ordered Hessian gives 2π c_half Q√y + (3/4)c_half Q/√y. If a separate calculation establishes that the leading holomorphic V emission on the physical one-U amplitude is the classical D(−1) weight factor 4π i y times that amplitude, with no extra enhanced interacting mark and the same completed pole transport, the vanishing enhanced two-wave row would already force the suppressed one-U wave coefficient to vanish. The remaining microscopic question would then be the *single* U response versus i y f′. This is a conditional diagnostic, not an alternative proof: the required universality of the enhanced V emission is precisely something the full string vertices must check; the order of limits must be controlled. The D379 disk-proportional comparison has no Q√y term in its regular selected projection, which is why this could be a useful smaller test.

There is no shortcut from the five-point displacement theorem alone. In the allowed B(1,4) p8 top-spectator sector active degree 12 is (3,3,3,3) across the four SU(4) flavours. Set one open scalar of degree two soft (both spinors zero). Its two occupied flavours leave hard degrees (2,2,3,3) on four hard legs. At a generic rank-two dotted hard frame the kernel of both preserved contraction rows per flavour has dimension two, so degree three is identically zero. For bottom spectator active degree eight, (2,2,2,2) becomes (1,1,2,2); the rank-two multiplicative hard Q constraints require at least degree two in each flavour. This likewise vanishes. These are exact linear-algebra statements for local polynomial coefficients after actual pole subtraction. Thus **every local B(1,4) p8 scalar displacement limit in those allowed grades vanishes automatically**, while the six-point displacement row can be nonzero because five hard legs leave an extra active dimension. One cannot kill the independent five-point source by applying the same Goldstone test again. The accompanying script tests both hard matrix ranks by explicit exterior operators on a generic momentum-conserving four-leg hard chart. This does not assert a full Goldstino limit with only one soft spinor set to zero.

## 2. The fixed-vacuum ambiguity can be genuinely local if another topological label is allowed

The numerical fugacity in D379 COMPARISON §6 could be dismissed as a family of unrelated theories. The following strengthens that example into a **single local toy field theory with no added propagating degrees of freedom**. It is deliberately not ordinary type IIB.

Introduce an additional real dimensionless scalar a and nine-form B_9 in ten dimensions, with no kinetic terms. Add a metric-independent bulk term and let the local charged interactions (including the complete multiplet at the order in question) carry h(a):

    S_top = ∫ B_9 ∧ da,
    δS_top/δB_9: da=0,
    δS_top/δa: dB_9 = − δS_int/δa.

The sign follows by integrating B_9∧dδa by parts. B_9→B_9+dΛ_8 is a gauge invariance up to boundary. Fix a at infinity and allow the conjugate top-form flux to respond to the local source, as required by the variational problem. The B_9 integral enforces da=0. Thus at each boundary label a_0 it reduces to the original local propagating theory with h(a_0) a fixed number. No a propagator or physical B_9 polarisation is introduced. At the one-instanton order multiplying a complete supersymmetric sector by the same constant preserves its linear Ward identities and perturbative factorisation at that order; the graded multiplicative extension preserves the formal (r,s) sector sewing identity as in D379. No assertion is made that this extension closes the full nonlinear local supersymmetry algebra or furnishes an ultraviolet string theory.

Choose the boundary family a_0=y_∞ and h(a)=1+β a^−1/2, but hold a fixed under local τ waves. Starting with a harmonic F_1=Q in the original theory, the fixed-vacuum amplitude is F_1(τ,a)=Q h(a). Its vertical ordered scalar Hessian at fixed a is zero. Along the family a=y, however,

    Δ_diag [Q h(y)] = Q [2π β √y + 3β/(4√y)].

Therefore E=−2πβ and c_half=β. This gives a local topological completion of the formal counterexample, rather than an additional propagating scalar with observable poles. It illustrates which extra assumption is needed: **the physical vacuum family must not carry an independent, co-varied topological/boundary label**. At fixed a across different τ, even an arbitrary constant h(a) causes no E; background *variation* is essential. In general if a=a(y), the difference between the diagonal and fixed-a Laplacians of F(τ,a) is

    Δ_diag − Δ_vertical = y² [2 a′ F_ya + a″ F_a + (a′)² F_aa],

with derivatives evaluated at a(y). Analogous x terms arise if a depends on x. The script verifies the exact leading defect and chain rule with an arbitrary polynomial path, and a finite local Lagrange multiplier chain that fixes every a_i to one boundary datum.

Why not physical IIB? The known IIB p-form fields do not supply this independent nine-form/constant-zero-form pair. [Bergshoeff–de Roo–Kerstan–Riccioni, hep-th/0506013v3](https://arxiv.org/pdf/hep-th/0506013), §3.2 (3.29),(3.32)–(3.33), show the eight-form nine-curvatures are dual to the two ordinary dynamical scalars with one constraint; §4 explains ten-form potentials have no field strength. [Bergshoeff–Hartong–Howe–Ortín–Riccioni, 1004.1348](https://arxiv.org/pdf/1004.1348), §3 and conclusion, refine the ten-form algebra, excluding gauge-trivial candidates by nonlinear supersymmetry and retaining certain gauge-nontrivial ten-forms. Neither supplies the independent B_9 and a above. This is different from the Romans mass mechanism of IIA; importing it into uncompactified IIB changes the theory. A purely brane-local analogue with B_3 would also be an additional worldvolume topological label, not one of the ordinary D3 Maxwell/embedding multiplet fields. The absence of such a pair in the conventional field list is evidence against the toy model as a physical escape, not a microscopic proof excluding every possible nonperturbative boundary superselection datum of string theory. On ordinary fluxless flat IIB with a single D3 and fixed quantised charges, familiar local constant scalar data consist of τ and fixed scale conventions; the BPS tension does not provide an independently varying dilatonic label.

A second restriction: if the physical relative contour is a locally constant integer (or rationally weighted) combination of thimbles on a smooth non-Stokes patch, changing those coefficients alone cannot generate a smoothly varying h(y)=1+β/√y. For a smoothly moving cycle the derivative of a closed top form gives the transport term ∫_Γ L_v ω = ∫_∂Γ i_vω, by Cartan, alongside explicit ∂_τ ω. The coefficients of the relative homology class are constant under Gauss–Manin transport. At a Stokes wall coordinate decompositions may jump; the transported contour and gauge quotient still have to be specified. Thus an independent smooth fugacity would require a measure/vertex response not included in the physical scalar insertions, a genuine boundary term/nonuniformity, or another background label. This is a conditional contour statement, not a proof of the actual SWY choice of cycle.

## 3. A quantitative sufficient hard-response test

It suffices to show common background dependence at the fixed degree-eight charged homogeneous coefficient; no estimate uniform all the way to the weak-coupling cusp is logically required. Work on a compact interval of y>0 first, with hard external wave packets (factor out the parallel translation delta in plane-wave notation). Let H[τ_field] be the *same* hard matched functional used for both amplitudes and local background variation, with other physical labels fixed and a field-coordinate/lab-frame transport included. Denote a first response kernel K_i(u) and second K_ij(u,v), where u,v measure insertion positions relative to the hard experiment. If the kernels are absolutely integrable, differentiating a constant field variation is their integral and Fourier transforming a soft wave gives the same integral at q,p→0 by dominated convergence. A sufficient stronger condition is

    ∫ |K_i| (1+|u|) du <∞,
    ∫ |K_ij| (1+|u|+|v|) du dv <∞

uniformly on a compact y interval (or any local neighborhood needed for two derivatives). Then

    |K̃_ij(q,p)−K̃_ij(0,p)| ≤ |q| ∫ |u||K_ij|,
    |K̃_ij(0,p)−K̃_ij(0,0)| ≤ |p| ∫ |v||K_ij|.

For complex momenta a surrounding exponential moment suffices, replacing |e^{iq·u}−1|≤|q||u| by |q||u|exp(|Im q||u|). A polynomially decaying real kernel need not alone imply analyticity near complex on-shell momenta; use D379's matched meromorphic/local charged coefficient to continue the regular part and its explicit external pole transport. A zero-momentum distribution or loss of uniformity in removing the cutoff is an explicit failure mode. Once the hard identity holds at each fixed y in this way, the on-shell ordered Hessian result and harmonicity follow pointwise, and one may take the weak-coupling coefficient afterwards. One need not expand every string integrand in √g under its integral.

There is an exact useful finite-regulator estimate for the hard massless part. At Euclidean momenta use high-pass propagation between proper times ε and L_0=μ^−2, with fixed UV ε>0:

    G_{ε,L0}^{(d)}(r) = ∫_ε^L0 (4πt)^−d/2 exp(−r²/(4t)) dt.

For a positive a < 1/(4L_0), its weighted absolute integral is

    ∫_{R^d} e^{a r²} G(r) dr = ∫_ε^L0 (1−4a t)^−d/2 dt < ∞.

In a brane-restricted plane of dimension m≤d instead, the same expression is

    ∫_ε^L0 (4πt)^−(d−m)/2 (1−4a t)^−m/2 dt,

finite at fixed ε. Finite numbers of position derivatives multiply the Gaussian by polynomial and inverse powers of t, still finite at fixed ε. A nonnegative mass gives an additional ≤1 factor. For any connected finite diagram with such propagators, local finite vertex coefficients and compact hard sources, choose a spanning tree from a hard anchor. If a marked vertex is distance ≥R from the hard support and a path has n≤N edges, then Σ_path |r_e|²≥R²/N. Therefore the contribution of that far region is bounded by exp(−aR²/N) times the product of the weighted spanning-tree L¹ norms and weighted sup norms on the other edges, with finite UV cutoff. This follows directly by integrating the tree leaves relative to their parent; for a bulk vertex versus brane vertex the worst offset normal coordinates only improve the Gaussian absolute bound. Multiple marks use the union of their bad regions. Constant variations of the regulated local vertices and hard propagators commute with the integrals, with the same derivative kernels; extra marks add finite vertices/edges. This makes the scope precise: **at finite regulators and finite numbers of hard local EFT diagrams, there is no long-distance hard-propagator obstruction to the common-background identity**. Under UV renormalisation by genuinely local covariant counterterms (including their background and regulator variations) the identity is retained provided the marked remainders converge uniformly. It is not a uniform estimate for infinite oscillator towers, nonlocal string vertices, D(−1) relative collective integrations, or overlapping string-field contact strata. In particular it does not prove that the physical source-labelled string prescription uses the same H. Those are exactly the remaining checks. The script verifies the Gaussian integral formula independently for d=m=4, d=10,m=4 and d=m=10 and three cutoff choices, and the path inequality. This is a sufficient localization criterion, not a claim that all finite string vertices are local EFT vertices.

Any modification of the hard matched coefficient by a common local dynamical counterterm δF(τ_field) changes both the regular Hessian and the differentiated coefficient by ΔδF in the balanced ordered frame; it cannot change E. The same is true of a consistently transported local field redefinition. Thus adjusting a finite counterterm only on the four-photon coefficient or deleting an induced scalar contact is not a physical resolution. In this sense E is a diagnostic of the *matching*, not an arbitrarily adjustable local coefficient. The physical nonzero Fourier homogeneous coefficient has no free neutral-loop logarithmic subtraction with the stated power count.

## 4. Ordinary remote isolated-instanton exchange cannot start at p8

There is a sharper independent check of the large-normal-separation **physical factorisation** part. In the separated limit, if a remote D(−1) cluster matches onto isolated ten-dimensional bulk instanton local vertices, the first independent charged bulk local invariant has eight powers of momentum and at least four legs (R⁴ supermultiplet), while the two-derivative bulk action is neutral. Read [Green–Gutperle, hep-th/9701093v3](https://arxiv.org/pdf/hep-th/9701093) §§3–5 (16 broken-supercharge zero modes and the leading four-graviton R⁴ contribution), [Agmon et al., 2205.00609](https://arxiv.org/pdf/2205.00609) §1.4, and SWY (5.6)–(5.8). Use a matched on-shell effective basis with no independent charged one-, two-, or three-point lower vertices; inverse-propagator terms must be transported into their contact partners. These sources establish the isolated bulk setting, not the matching of an overlapping mixed brane collective integral.

For a connected closed component with b≥1 brane ends, e≤2 external bulk leaves, c≥0 independent closed cycles, let v_j be its purely bulk vertex valences. Half-edge counting and Euler give

    Σ_j(v_j−2) = b+e+2c−2,      T_component = b−1+c.

A bulk invariant with at least four legs contributes ≥2 to the first sum. Other ordinary vertices have v_j≥2 (no tadpoles in the flat physical vacuum; two-point terms are kinetic/transported). Therefore b+e+2c≥4. For e=1 or e=2 the smallest possible b−1+c is 1, and for e=0 it is 2. With the charged isolated bulk vertex of degree ≥8, its derivative excess d_v−2 is ≥6. The whole graph may have other components/loops but they cannot lower the degree. The four-open plus up to two bulk experiment consequently has the lower bounds

| external bulk leaves allowed | minimum T of charged component | minimum homogeneous degree for o=4 |
| --- | ---: | ---: |
| 0 | 2 | 18 |
| 1 | 1 | 14 |
| 2 | 1 | 14 |

This is a strict exclusion of the proposed ordinary *remote isolated bulk instanton* continuum at p8, even when the bulk scalar waves are attached to that component. Its massless homogeneous nonlocal response starts much higher in derivative order. Any hard loop contributions of lower apparent degree from a finite cutoff are local Wilsonian matching coefficients; the graph count is not a bound on those coefficients. An actual surviving D383 defect could still arise from a failure of the large-separation mixed cycle/relative mark matching to ordinary isolated vertices, rather than from these ordinary far-exchange graphs. The script independently enumerates the half-edge inequality. This criterion adds a physical degree margin, not an assumption that the full marked string integrand has the leading unmarked R⁻¹⁴ tail.

## 5. A universal sector fugacity is ruled out by protected *bulk* data

There is a stronger restriction on the toy boundary label than factorization in the brane sector alone. In ordinary IIB the exact R⁴ coefficient is proportional to the Eisenstein series E_{3/2}. Its charge-one Fourier component is proportional to e^{2πix}√y K₁(2πy), with large-y expansion

    F_bulk,1 = N e^{2πiτ} [1 + 3/(16πy) + O(y⁻²)].

See Green–Gutperle, [hep-th/9701093](https://arxiv.org/abs/hep-th/9701093), §§3–5; Green–Vanhove, [hep-th/9704145](https://arxiv.org/abs/hep-th/9704145); and the explicit modern comparison in SWY [2602.21281v1](https://arxiv.org/abs/2602.21281v1), (5.6)–(5.8). Thus if h(a)=1+β/√a is a *universal* normalization multiplying the entire isolated charge-one instanton measure, it necessarily produces the forbidden relative β√g_B term in R⁴ at a=y. Its absence excludes β≠0 for that mechanism independently of D379's mixed-brane source argument. This does not establish the desired physical identity: an incidence-dependent brane-local factor or nonuniform stretched-pair contribution need not multiply the protected bulk coefficient.

A putative real boundary functional proportional to axion flux ∫F₉ would also weigh opposite charges inversely, rather than symmetrically, because that flux carries signed instanton number. The ordinary axion dual formulation and its requisite surface term must not be altered without checking the ensemble: the BPS action itself is a surface term (Green–Gutperle, Appendix). Treating the fugacity as an adjustable boundary coefficient is consequently not a demonstration of a new contribution in the fixed ordinary IIB ensemble. This caveat does not exclude a real physical *mixed* defect.

## What remains

I did not derive the common-background two-wave identity on the *actual* complete source-labelled D(−1)/D3 integration cycle. The RR potential mark, measure/exceptional/PCO completion, and uniform marked collision/relative-separation tails remain microscopic questions. I found no concrete physical D3/IIB counterexample to the on-shell local argument. The topological extension and contour reasoning show why locality stated only in terms of fixed-vacuum propagating spectrum and residues cannot be sufficient; one must exclude an additional co-varied boundary label or establish the joint local hard response. D379's conditional zero is stronger than a mere fit, but this hostile pass does not remove the qualification. Reproduce the independent algebra and regulated bounds with `python check_hostile_background.py`.
