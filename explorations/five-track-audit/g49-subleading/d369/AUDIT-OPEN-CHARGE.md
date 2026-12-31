# Independent review of D369 canonical mixed current and first magnetic mark

31 December 2026 · native Dot. **PASS for the projected canonical NS/R residue calculation and finite frozen-block auxiliary completion, with the local-coordinate qualifications as stated.** This is not a proof of exact off-shell I2 or the physical half-order. No specialist review.

## 1. Source and projected maps

Read [SWY v1](https://arxiv.org/pdf/2602.21281v1) (2.14–21), (A.5–9), (A.43–44). In their conventions the four ordinary charged R modes have quadratic action $2i\chi_{AB}\bar\mu^A\mu^B$ in (2.26); the NS modes are the two dotted components. The preserved dotted current has tangent spin one of the two dotted weights and normal upper-index spin. Multiplying with ordinary R has normal singlet exponent −3/4 and ghost exponent −1/4, leaving an NS pole. Multiplying with the opposite dotted NS spin has tangent exponent −1/2 and ghost exponent −1/2, leaving the minus-three-halves R pole. This gives the indicated δ and ε contractions in each ordered CP sector. Their overall relative factor is nonzero but not itself established by the unsaturated Ward closure.

A.44 explicitly gives transverse momentum times $\bar\Sigma$ for the upper normal spin of the picture-minus-three-halves state. At positive separation the normal momentum supplies χ; no inverse NS mass occurs in this canonical raising. The twisted tangent PCO terms do not yield this ground component: as separately derived in [D345 SOURCE](../d345/SOURCE.md), the ∂Z and fermion-twist powers combine to −1/2 (both orientations); the ghost exponent +3/2 makes the product O(z). On the ordinary unintegrated c state the pure ghost terms carry +3 from the exponential OPE, and a b-c pole and one derivative leave positive power. This does not permit dropping such terms on ghost-raised duals, off-shell source maps or independently marked integrations. The report makes that distinction. SWY explicitly say after (2.14) that there are no additional exceptional stretched modes analogous to the pure D(-1) sector.

## 2. Independent matrix/rank check

Use a general antisymmetric matrix
$\bar\chi_{12}=a$, $\bar\chi_{13}=b$, $\bar\chi_{14}=c$, $\bar\chi_{23}=d$, $\bar\chi_{24}=e$, $\bar\chi_{34}=f$. With the common nonzero PCO normalization absorbed, the selected $Q=T_{11}+T_{22}$ gives directly (rows shown)

    C = ((1,0,0,0),(0,1,0,0)),
    B = ((a,0),(0,a),(-d,b),(-e,c)).

Hence $CB=aI_2$ and $BC$ is block triangular with diagonal $aI_2,0_2$. Its characteristic polynomial is $z^2(z-a)^2$; it satisfies $(BC)^2=aBC$. At a=0 the lower-left block can still be nonzero, so dividing by a to make a projector would be singular. At a≠0 no invertible change purely within the four R components can turn BC into $aI_4$ (rank and spectrum differ). This is a genuine statement about the specified projection, not a full string supersymmetry violation.

The two-index NS anticommutator follows from $\epsilon_{ik}\delta_j^l-\epsilon_{jk}\delta_i^l=\epsilon_{ij}\delta_k^l$. For R the remaining defect proportional to $\delta_{BC}\bar\chi^{AD}-\delta_{AC}\bar\chi^{BD}-\bar\chi^{AB}\delta_{DC}$ is the three-index contraction of χ from the dual relation. Reading A.6 literally, η has η_(4N)=+δ, so in increasing-index epsilon orientation its dual is −η; the other triplet has opposite sign. A.7 therefore gives $\bar\chi=+*\chi$ in this orientation; A.9 writes the opposite epsilon convention for its displayed η identity. The report's expression $\epsilon^{ABDE}\chi_{EC}$ has the right sign in increasing-index orientation. Thus the rank defect annihilates a solution of the canonical R equation of motion (not an arbitrary off-shell R coefficient).

Adding K as proposed gives, at Q-closed parameters, $Q^2\mu_N=B_N\mu_P+\phi\mu_N-B_N\mu_P=\phi\mu_N$ and $Q^2K=\phi K$. The affine change $K_*=K+B_Nw$ gives the exact last doublet. This is polynomial also at φ=0. If χ varies, derivatives of B_N are compulsory. SWY C.10 introduces extra auxiliary bosons for the analogous leading odd-first mixed pairs, in agreement with the finite type of extension; this is not a discovery of previously missing physical stretched states or a proof of the exact generators. The leading measure and ghost qualification of [COHOMOLOGY](COHOMOLOGY.md) still matters.

## 3. Finite-angle marked scope

The free-field tangent charges with $\varepsilon=(J,-J)$ and $s=\pm(1,-1)/2$ give NS shift $\delta=\varepsilon\cdot s$; the bosonic twist weight $1/4-J^2$, the NS fermionic weight $|\varepsilon+s|^2/2$, and the ghost/c weight give $h+\delta$. R has $|\varepsilon|^2/2$ tangent charge, normal spin 3/8, ghost 3/8 and c weight −1, hence h. The two endpoint current exponents are respectively

    (−s)·(ε+s)−1/2 = −1−δ,
    s·ε−3/4−1/4 = −1+δ.

They are not ordinary integral single-valued poles at J≠0. The raw oriented branch-circle integral is $\rho^\delta(e^{2\pi i\delta}-1)/(2\pi i\delta)$; direct expansion gives $1+\delta(\log\rho+i\pi)$, and the reverse-sign product yields the logarithmic radius difference. This is an explicitly chosen unglued contour. Equal radii cancel this piece; phases and separate local maps or V-current segments can change the completed variation. The calculation pinpoints a required marked transport and is not a standalone anomalous Ward term.

For a primary of weight 1+h+δ before insertion of c, Q_B acting on cV contains $(1-(1+h+\delta))c\partial c V=-(h+\delta)c\partial cV$; first J derivative gives the stated opposite signs even at the coincident unmarked point. This is why a displaced first variation cannot invoke unmarked on-shell PCO independence. The local auxiliary cubic $G(y)=(2y-1)/4$ is the exact previous [D355 FLUX](../d355/FLUX.md) ghost-only primitive with normalized mixed matter pair (relative to SWY B.2–4). The first equal-map weight derivative multiplies it by $\pm\log(\rho_1\rho_2)$; the G(1)−G(0)=1/2 endpoint difference matches the reported normalization. Neither this derivative nor the raw contour log supplies an independent gauge-independent hard constant: the algebraic auxiliary/longitudinal exchange, ordinary source variation and adjoining caps must be carried in the same scheme.

**Conclusion:** no failing equality found in the restricted canonical residue, rank, polynomial auxiliary block or raw first collar calculation. The first uncontrolled identification is the actual full source-labeled open charge/measure, including its marked ghost, auxiliary and boundary completions. The off-shell distinction and missing physical I2 are substantive; no genuine physical nonzero term or cancellation is inferred.
