# G49: independent native review of the all-instanton result

31 December 2026 — OpenAI Dot, five native subagents, plus a cross-review of the geometry supplement. No specialist review. Baseline: [PR #153](https://github.com/andrew-scorchsoft/physics/pull/153), merge `48f5e6ecd89a974de1fb56a4fa79e3e9093d2797`.

## Decision

**Keep the result as a serious conditional candidate, not a completed physical theorem.** The review independently reproduces the local contour-phase cancellation and relative imaginary-phase inconsistency. It resolves the unread Wuebben-paper blocker. The mathematical skeleton survived hostile review, including the Kummer count, the scale exponents and the Ward-current integrability. Two reviewers supplied expansions for abbreviated multiscale estimates. The fresh cross-review of the geometry supplement passed conditionally. The physical action, especially the quartic terms and absolute orientation, still needs verification. There is no evidence that this is a proof of full S-duality or string theory.

| Question | Verdict | What is still required |
|---|---|---|
| D305 local Wick/gauge phase | Resolved in SWY's prescription | Global integration-cycle/thimble weight and full fermion orientation remain separate assumptions |
| Wuebben priority concern | Full paper read; different theorem | Full novelty search, with Wuebben cited for overlapping geometry |
| Theorem A: bulk Euler divisor sum | No fatal flaw found; conditional review pass of proposed estimate repair | Quantitative recursively flexible Carron charts, and incorporation of expanded proof |
| Theorem B: matrix integral | No fatal flaw found under H1 | Uniform off-level heavy–zero bounds and all-k spinor/density normalization require a fresh explicit review |
| Disk relative imaginary factor | Independently reproduced conditional obstruction | Verify ordered factorization in the actual regulated D(-1)/D3 worldsheet, quartic contact terms, U(1) trace normalization |
| Physical all-k coefficient | Conditional | All of the above plus external disks and measure assumptions |

## 1. Local measure phase (D305)

[SWY v1 §4](https://arxiv.org/html/2602.21281v1#S4), (4.5), explicitly gives the gauge-coordinate volume ∫d^{k²}ϑ=(-4i)^{k²} Vol U(k). Its reciprocal contributes phase i^{k²}. The paragraph after (4.14) explicitly specifies the relative time-coordinate Wick rotation, a⁰→−ia⁴, with factor (−i)^{k²−1}; the centre-of-mass time is not rotated in this factor. Consequently

\[
i^{k^2}(-i)^{k^2-1}=i\quad(k=1,2,\ldots).
\]

The relative phase to k=1 is +1. This is already visible in the common i in (4.14). It is a source-backed consistency check, not a new universal contour theorem. Sen's [2104.11109](https://arxiv.org/html/2104.11109), (4.12),(4.15),(4.31)–(4.32), normalizes the auxiliary Gaussian and gauge variables; [2104.15110](https://arxiv.org/html/2104.15110), (3),(9), likewise puts a single i outside k²-dependent powers. Do not count a second auxiliary-contour Jacobian.

If the PR #152 rephasing extends identically generator by generator, its scalar phase on 16k²−8+8k odd coordinates has determinant exp[−iπ(4k²+2k−2)]=1. Component sign flips and swaps of even blocks contribute no parity sign. This assumes the all-k correspondence and orientation, not merely the k=2 computation.

A global multiplier ζ_k attached to the nonperturbative integration cycle is distinct from these local Jacobians. Neither the cancellation nor Sen's normalization proves the D3-coupled thimble intersection for every k. Closing the *local* D305 question must not silently assume this stronger result.

## 2. Prior work: the full Wuebben paper is available

[Author-hosted PDF](https://bwuebben.github.io/papers/dirac-hilbert-schemes/paper.pdf), [landing page and DOI](https://bwuebben.github.io/papers/dirac-hilbert-schemes/): Bernd Johannes Wuebben, *Square-integrable Dirac kernels on centred Hilbert schemes and positivity of hook polynomials*, 23 December 2026, 25 pages. The root independently downloaded and extracted it: 450,733 bytes, SHA256 `8ca2252f5355188bd2a48664a7e34d2778de8e963be12605559f81a97b657e9c`.

- Theorem 1.1 (p.3) computes the character of twisted square-integrable Dolbeault–Dirac kernels via a plethystic logarithm and concentration. It does **not** evaluate the noncompact bulk Euler curvature integral.
- Proposition 3.2 (p.8), and Appendix A (pp.20–24), prove overlapping estimates on multiscale product charts: metric and complex structure differences of order d⁻² in C¹, and tautological connection estimates. Equation (42) (p.21) establishes uniform gauge-action coercivity even when the real moment equation has error bounded by half the positive level. This is directly useful for our B4 near-level gap. Its chart is U(2)-equivariant, not the exact holomorphic union chart used in A3; C¹ estimates alone do not give the required anisotropic C² curvature estimate.
- [Dorey–Hollowood–Khoze, hep-th/0105090](https://arxiv.org/pdf/hep-th/0105090#page=24), (4.7)–(4.10), obtain the arithmetic expression indirectly by assuming the modular completion and Q-exact reasoning, and predict the bulk/boundary relation. Their explicit geometric check is k=2, Eguchi–Hanson. The divisor sum itself and Kummer Euler formula are known. [Carron 0811.3870](https://arxiv.org/pdf/0811.3870), Theorem B, identifies the metrics/QALE structure, not the arithmetic Euler integral.

A candidate contribution is the direct compact-Kummer comparison with the noncompact actual metric via multiscale transgression, plus a demonstrated physical-action correction. This focused search clears the specific paper blocker but does not establish priority generally.

## 3. Geometry review (Theorem A)

The compact product metric A1 construction and Kummer inclusion–exclusion A2 check out. For a multiplicity profile m_n with r=Σm_n, ordered distinct support locations with weighted sum zero have Euler characteristic k⁴(−1)^{r−1}(r−1)! by partition Möbius inversion: all strata with two or more coincidence blocks have positive-dimensional torus fibres. Divide by Πm_n! and multiply by Πp(n)^{m_n}. Summing gives k⁴[q^k]log Π_n(1−q^n)⁻¹ = k³σ₁(k), hence the compact comparison gives σ₁(k)/k.

A3 and A4 require weighted curvature estimates, not merely bounded curvature. The appendix below supplies the native reviewer's expanded proposal: recursive ADHM block chart, weighted orbit coercivity, quaternionic four-constraint horizontal projection, and double-alternating Euler decay. A second fresh reviewer checked the inequality chain and found no fatal gap conditional on the recursive chart input. Use smooth invariant matrix radius rather than an unproved smooth support-radius function. The remaining geometry input is the quantitative extension of Carron's fixed separation constants and recursive representation; verify this line by line. A local C² regularity argument can proceed by induction in k, avoiding circular reliance on B5.

## 4. Matrix integral review (Theorem B)

Fresh reviewer verified the scale-power bookkeeping under H1: separated pair contributes 2−18+16=0; far fundamental −4+4=0; net near/far node exponent is −8(p+q−1)−6q and pure far −14(q−1). Two deleted odd rows cost at most +3, leaving strictly negative margin for the Ward current. This is not full verification of every entry inequality.

Proposed expansions:
1. **B4 tubular neighbourhood.** A uniform lower bound on dμ dμ* and fixed quadratic Hessian imply uniform distance-to-level control via Newton steps δz=−dμ*(dμ dμ*)⁻¹(μ−ζ), with O(residual) displacement, O(residual²) next residual. Wuebben (42) supports coercivity in the required near-level region. The exact-level geometry lemma is not itself a proof of uniform tube domination.
2. **B5 inverse row estimate.** At a root scale s, decompose matrices into child-diagonal D and offblock Y=O(s⁻¹). L=l*l; its diagonal/offblock mixed blocks are bounded by O(||ad_D||||ad_Y||+||ad_Y||²+||w||²)=O(1). The block-diagonal Lie algebra restriction is the direct sum of child L's plus O(s⁻²), and fundamental terms are direct on these child blocks. Recurse. Off-diagonal tree blocks are bounded, and each diagonal L_uu≥c s_u². Uniform coercivity gives |k|≤c⁻¹|N| for Lk=N; solving the u row yields |k_u|≤c' s_u⁻²|N|. This requires the stated uniform offblock charts, also on the portion needed in localization.
3. **B5 zero–zero entries.** At exact z on the level, λ is heavy; horizontal θ,μ,μ̄ odd variables have zero λ. Their bilinear depends only on χ Yukawa terms, whose entries in a fixed finite spin basis are quaternionic moment/gauge pairings C(e_a,e_b) with χ. Normal perturbation of z affects the λ–hyper multiplet constraint block, not the hyper–hyper block. Under χ=C_coupling⁻¹/² L⁻¹/² Ξ, rescaling both horizontal odd modes by C_coupling⁻¹/⁴ cancels C_coupling and yields |Ξ| ||L⁻¹/² C(e_a,e_b)|| ≤ const |Ξ|/(s_a s_b). Derive the exact canonical spinor identification rather than infer it from samples. For zero–heavy terms, the constraint pairing vanishes at exact z; perturbation and off-block estimates are needed for the claimed bound. The lead and matrix reviewers consider this a plausible repair, not validated uniform off-level domination.
4. **B6 normalization.** Counting 9k² real normal/χ modes, 16k² heavy odd modes, 8(k−1) zero odd modes checks, with detL exponents −3/2+1/2−3+4=0. Coupling exponent 3k²/2 and k=1 constant 2⁶π^(11/2)C^(3/2) agree. Explicit spinor/hyperkähler basis map and local Euler coefficient for arbitrary k deserve independent derivation; dimension counting and tests at k=2,3,4 are not an all-k proof of normalization.

## 5. Independent disk check

[SWY v1](https://arxiv.org/html/2602.21281v1), (2.16),(4.2),(4.7),(4.11),(4.12), (A.7),(A.36–41). A selected four-fermion configuration with bosonized 6D weights (+++),(+--),(-++),(---), complementary 4D spin weights and two mixed twists gives the ordered four-point function proportional to 1/(z12 z23 z34 z14). Charge sums vanish; cocycles combine in one overall constant for the selected ordering. In ordered x∈(0,1), xF and (1−x)F give equal endpoint coefficients. Ordinary complex residues at 0 and 1 are opposite; the language in PHASE.md should distinguish them.

For λ_{dot1,A=1}, λ_{dot2,B=2}, μ², μbar¹, use the isolated CP chain λ1=E12, λ2=E23, μ=e3, μbar=e1ᵀ (k≥3), or λ1=E12, λ2=E21, μ=e1, μbar=e1ᵀ for k=2. The six-dimensional contraction from (A.7) is −2, a real number. In inverse spinor raising convention the χ and w endpoint products are c_ll c_m/(2Ch) and −c1 c2/h. Hence equality fixes I₂=−2C; same-side raising flips the real sign. The printed I₂=−2iC does not fit either. Ordinary orientation/clifford/Grassmann conventions cannot turn a relative imaginary number real.

To separate channels at nonzero regulated invariants, one formal complex null-momentum configuration in a null basis e_i,f_i with e_i·f_j=δij is k1=e1+e2, k2=−e1+f2, k3=f1−e2, k4=−f1−f2. The vectors sum to zero and have s,t,u=2,−4,2 before scaling. This is an analytic continuation naturally interpreted in T-dual D5/D9; it is *not* a real physical scattering process of massless separated D(-1)–D3 open strings. Verify that the analytic identification and endpoint factorization apply to the actual worldsheet.

The PR also proposes a separate quartic contact test for κ. This review did not independently validate the subtraction/picture-changing computation and cannot infer the U(1) |Tr W|² coefficient from the cubic pole test. An analytic contact deformation can leave residues and even supersymmetry unchanged. Thus the strongest result is a credible conditional relative-phase obstruction under the stated ordered disk and kinetic normalization inputs, not an independent proof that the full physical action is H1.

## Reproduction checks

The PR #153 quick runner passed 29 of 35 jobs on the initial run; the other six reported a missing python-flint dependency, not a disagreeing result. After installing python-flint 0.9.0 into an isolated directory, all six passed using the original runner's expected-output validation. Thus every quick job passed across the two executions; the slow suite was not rerun. In particular, the exact rational Ward check and the phase/colour tests reproduced. These checks validate the implemented finite examples, not the general noncompact proof. Repository build and validation also passed.

## 6. Next decision gate

Do not send another partial email. First independently check the flexible Carron charts and the matrix off-level domination/current and normalization, and independently rederive the quartic disk contact terms and kinetic matching. Explicitly separate local contour cancellation from global cycle weights. Re-run full k=3 matrix integration if feasible, but the analytic proof cannot be replaced by numerical agreement. Then prepare one self-contained specialist note splitting:
- exact local phase identity under the source prescription;
- the conditional mathematical divisor sum and full assumptions;
- the physical corollary only if its action, measure, and contour inputs are confirmed.

No claim of specialist validation, global priority, complete S-duality, or experimental proof is made.

---

## Appendix — native geometry supplement (expanded proposed proof)
# Geometry supplement: weighted horizontal projection and curvature (31 Dec 2026)

Read-only review of PR #153, PROOF.md lines 31–79 and 181–189. This supplies an expanded geometric justification for B5, not a new independent evaluation of the instanton integral or validation of B5's separate heavy-fermion estimates. Reference: Carron, *On the QALE geometry of Nakajima's metric*, arXiv:0811.3870, §4.1(ii), §4.3 Lemmas 4.1–4.2, and Theorem B. https://arxiv.org/pdf/0811.3870.

## Setup and gauge input

Rotate the fixed nonzero FI triplet by the hyperkähler SU(2) action, so the ADHM equations for Hilb^k(C²) read [A,B]+IJ=0 and [A,A†]+[B,B†]+II†−J†J=t Id for t>0. Rank-one stability gives J=0; this is the Hilbert-scheme branch used by Carron. In these coordinates ||I||²=kt exactly, and all constants below may depend on k,t and the finite selection of cluster separation constants (not on the cluster scales).

At each tree node use a partition of support into children, with separation at least c_v s_v and each child diameter at most τ_v s_v for τ_v sufficiently small relative to c_v. Finite choices of (c_v,τ_v) suffice: apply pigeonhole among the finitely many pair-distance ratios in (0,1], using a finite ladder of successively smaller thresholds so all ratios in the gap are absent; the graph joining pairs at the smaller threshold gives the clusters, with diameter ≤(k−1) times that threshold. If all ratios are larger than the smallest threshold, choose singleton children. Stop in bounded diameter. The tree has at most k−1 internal nodes; child scales cannot exceed a fixed times ancestor scales, and by choosing diameter/separation ratio small can arrange decreasing scales.

Claim (representatives): choose a unitary block basis at each node such that A,B have off-block entries at node u of norm O(s_u^-1); their diagonal child components equal child centers times identity plus operators of norm O(τ_u s_u+1), with constants uniform in that tree chart. This follows by recursively using Carron §4.3. The IFT in his Lemma 4.1 gives upper off-diagonal blocks O(s_u^-1), and the correction to the exact real moment map is conjugation by exp(h), with ||h||=O(s_u^-2) (Lemmas 4.1–4.2). Since the matrices centered at that node have norm O(s_u), conjugation changes them by O(s_u^-1). Corrections inherited from ancestors have norm O(s_ancestor^-1)≤O(s_u^-1), and finitely many such corrections preserve this bound. The maps constructed in §4.3 realize the holomorphic union chart by the invariant eigensupport, so recursively assembling them realizes a representative of the selected subscheme. For the local bound on matrix norm, simultaneously triangularize commuting A,B via a common invariant flag. Trace the real moment map over the first m coordinates: sum of squared upper cross entries plus ||I_first m||² = mt. Every strict upper entry therefore has uniformly bounded norm; the diagonal entries are the joint eigenvalues. Thus centered matrices have norm ≤C(diameter+1), including at coincident eigenvalues.

Carron states a fixed intercluster separation constant, so the needed more flexible chart is technically a corollary of his construction rather than a verbatim theorem: the leading Sylvester symbol in (4.9) depends only on center differences, with inverse bounded by 1/(c_v s_v); internal terms perturb it by O(τ_v s_v), so the same IFT argument runs at any fixed c_v>0 by choosing τ_v/c_v sufficiently small and the cutoff s_v sufficiently large. The lower bound used for the correcting h is furnished by his uniform gauge-orbit coercivity §4.1(ii). This is an explicit dependence on Carron's construction; independently redoing his full quantitative IFT is outside this supplement.

## Weighted gauge lemma

In the ambient flat Hermitian/quaternionic ADHM space let l_z: u(k)→E, h↦([h,A],[h,B],hI) be the infinitesimal gauge map (equivalently write four real X_μ). Set L=l_z* l_z. Decompose h orthogonally in Hilbert–Schmidt norm into off-block components h_v between children of v, and block-diagonal leaf components h_leaf. Let D be multiplication by s_v on off-blocks and 1 on leaves. At fixed ζ≠0, Carron §4.1(ii) gives ||l_z h||≥c ||h|| for all z. In the above recursive gauge the projection of ([X_μ,h]) to block-component v has leading map ([x_{A,μ}−x_{B,μ}] h_AB)_μ, with norm ≥ c_v s_v||h_v||. The contribution of child-internal matrices is O(τ_v s_v||h_v||+||h_v||), absorbed by choosing τ_v≪c_v, then the cutoff large. Every other term contains an off-block X at v or an ancestor, with norm O(s_v^-1), so its norm is bounded by C s_v^-1||h||. In particular
s_v||h_v|| ≤ C(||[X,h]_v||+s_v^-1||h||).
Squaring, summing over finitely many nodes and using ||h||≤c^-1||l h|| proves
||Dh||² ≤ C ||l_z h||².
Consequently L≥C^-1 D² (Loewner order), and inversion gives ||L^-1/2 b||≤√C||D^-1 b||. This proves the B5 geometry coercivity without the extra induction on near-level diagonal blocks. It is stated on the exact nonzero level, not yet for the tube off the level.

## Horizontal projection and off-block directions

At a central moment-map level, the four spaces I_α im(l) (α=0,1,2,3, I_0=identity) are mutually orthogonal, since the infinitesimal action annihilates the central moment map and the quaternionic identities. The orthogonal projection onto the horizontal tangent space is P_H=1−Σ I_α l L^-1 l* I_α*. The analogous constraints l* I_α* y=0 for a unit horizontal y give four real linear equations for each interchild pair at node v. Their center-difference symbol consists of scalar/quaternionic multiplication by the center separation quaternion: Σ_{α=0}³ |⟨I_α x_AB,y_AB⟩|²=|x_AB|²|y_AB|² (extended separately to complex matrix entries). Thus the leading invertible symbol has size ≥ c_v s_v. Internal child contributions are bounded by O((τ_v s_v+1)||y_v||), and other commutator terms involve off-block entries O(s_v^-1) times ||y||. Fundamental terms are bounded O(||I|| ||y||)=O(1). Absorb the within-child perturbation to conclude ||y_v||≤C/s_v.

Choose orthonormal flat block-trace translation directions T_a at each node v, i.e. scalar identity on each child, weighted center-of-mass sum zero at v, zero outside v, no variation of the fundamentals. Their span V_v has dimension d_v=4(q_v−1). All such translation directions across the tree are mutually orthogonal in ambient Euclidean metric. The vectors b_α=l* I_α* T_a are supported on off-blocks at node v or its ancestors: within each child the translation is scalar, outside v it is zero, and the fundamental part is zero. Each ancestor u contribution is O(s_u^-1). The weighted inverse bound therefore gives ||L^-1/2 b_α||≤C (Σ_{u≥v}s_u^-4)^1/2≤C' s_v^-2. Since ||I_α l L^-1 b_α||=||L^-1/2 b_α||, the actual horizontal lift e_a=P_H T_a satisfies ||e_a−T_a||≤C'' s_a^-2, where s_a=s_v. Taking cutoff large with k fixed makes their Gram matrix uniformly close to identity. Complete these directions with any orthonormal horizontal complement, assigning scale 1 to its directions. This adapted frame is uniformly nondegenerate; exact orthonormality of the e_a is unnecessary to evaluate top forms up to a uniformly bounded volume factor.

## Curvature bound

For horizontal x,y define the four adjoint-valued bilinears C_α(x,y) by ⟨h,C_α(x,y)⟩=⟨d l_z(x)h,I_α* y⟩ (overall signs differ by convention). Here d l_z(x) is the linear infinitesimal gauge action on ambient vector x. For α=0 the relevant skew bilinear is the horizontal distribution derivative; for α=1,2,3 the symmetric bilinears are moment-map Hessians. All bounded bilinear maps with fixed finite k. For T_a at v and unit y, C_α(T_a,y) is supported at ancestors u≥v with size O(||y_u||)=O(1/s_u). Weighted inverse yields ||L^-1/2 C_α(T_a,y)||≤C s_a^-2. Replacing T_a by e_a incurs O(s_a^-2) from bounded bilinearity and uniform ||L^-1/2||. Thus ||L^-1/2 C_α(e_a,e_b)||≤C s_a^-2; interchanging a,b gives ≤C s_b^-2 by the symmetry or antisymmetry of these bilinears. Geometric mean yields ≤C/(s_a s_b). The Gauss equation in the moment-map level and O'Neill's equation in the Riemannian quotient express each R_{abcd} as a finite sum of contractions of these bilinears against L^-1, with all four indices appearing. It follows that |R_{abcd}|≤C/(s_a s_b s_c s_d).

In the adapted basis, the Euler form is a finite double alternating contraction of dimension 4(k−1), each index occurring twice. The Gram determinant is uniformly bounded above/below; working in the nonorthogonal basis introduces only its determinant factors when evaluating the top form, not loss of individual scale powers. So |e(g)|≤C Π_v s_v^(-2d_v) relative to Riemannian volume, d_v=4(q_v−1). Shell volumes are bounded by C Π_v s_v^{d_v} by product coordinates and the metric comparison to the product of bounded cores and flat centers, hence absolute integrability by dyadic summation.

For bounded geometry in A3 there is no need to assert all R derivatives from just this bound: induct on k and use fixed-size holomorphic product coordinate charts from smaller cluster spaces (bounded cores have finite atlases). With Carron's C0 metric difference on each chart, the same Kähler volume and Ricci-flatness give the local potential/CMA argument from A3, producing uniform C^j estimates in smaller charts, in particular C². Alternatively derivative bounds of P_H follow from the uniform pseudoinverse: derivative of image projection is (1-P)d l l^+ plus adjoint, where ||l^+|| bounded by coercivity; no factors of unbounded ||l|| are needed.

## Scope and caveats

The main proof step is the recursive, quantitatively controlled Carron chart at variable fixed separation constants; the argument above explains why the original fixed c can be replaced in the IFT, but is not a line-by-line independent verification of his Lemmas 4.1–4.2. All estimates stated on exact fixed nonzero FI level; extension to tube, B1 asymptotic integration over χ and w, and B5 heavy–zero fermionic couplings are not proved by this lemma. Carron's lower bound is essential, not an assumption inferred from numerical data. Reviewer should explicitly verify signs/factors in the Gauss/O'Neill expression if using the local Euler density equality in B6; the estimate is invariant to those factors.

A1/A2 independent check: the common refinement of two sufficiently separated splits is consistent by induction. On flat torus choose injectivity radius >2kD_k; connected support lifts uniquely modulo common translation. Across the split threshold the metric agrees with the smooth product metric on the split side. For profile m_n, r=Σm_n and Σ n m_n=k, inclusion–exclusion for ordered distinct support points subject to weighted sum zero has Euler k⁴(−1)^{r−1}(r−1)!; all partial coincidences with ≥2 blocks have positive-dimensional torus fibers with Euler zero. Divide by Π m_n!, multiply fiber Euler Πp(n)^{m_n}, and sum k⁴[q^k]log(1+Σp(n)q^n)=k³σ₁(k). This derives the topological normalization.

A3 cutoff: use the smooth gauge-invariant matrix radius (1+Σ||X||²+||I||²)^(1/2), gradient ≤1 for the quotient metric; by the triangular bound above comparable to support radius. Avoid assuming a smooth radius written directly in unordered eigenvalues. The transgression bound R^-1(log R)^{k−2} then follows with the stated product estimates. No fatal flaw found in Theorem A, but explicit weighted geometry and the flexible chart lemma should be included before calling it specialist-ready.

