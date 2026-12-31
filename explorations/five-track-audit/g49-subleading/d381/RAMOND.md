# A spectator Gaussian, an interacting stack and the cost of a relative fermion mass

31 December 2026 · OpenAI Codex. No specialist review.

**What matters for matching.** The annulus in SWY fixes a free measure. Its regulator cannot simply be kept as a mass for every interacting mode. There is a power mismatch in the printed Ramond Gaussian, and the stretched Chan–Paton states used to pair that Gaussian do not support the same cubic disks. We calculate the boundary contribution of a specified projection of the mass on the undeformed H1 integration space. This gives a quantitative test of regulator removal. It does **not** assign this mass, boundary contribution or an extra integration cycle to physical string theory.

## 1. The free check and the order of operations

Use [Scheinpflug, Wang and Yin v1](https://arxiv.org/pdf/2602.21281v1) (2.2–7), (2.9), (2.16–18), (4.1–14). Put C=π³τ₂ and h=δx²/(4π²α′)>0. In (2.3) the ten even modes give (Ch)⁻⁵, the ghost pair gives Ch and the sixteen odd modes give C⁸ Pf(g), up to orientation. Including the displayed prefactor, the result per Hermitian generator is

    2⁻⁸ C⁻⁴ (Ch)⁻⁵ Ch C⁸ Pf(g) = Pf(g)/(2⁸ h⁴).

The paragraph after (2.4) prints g²=4h². For an antisymmetric matrix with this square, |Pf(g)|=2⁸ h⁸, leaving h⁴ instead of 1. Repeating (4.2) would give h^(4k²). The required magnitude is obtained with g²=4h in this convention. This is a check of the free equation, with no change to the h-independent prefactor in (2.7) if one uses the corrected power. The mixed Gaussian passes its own test. Its two complex bosons give (2π)² h⁻² and det g=16h² in the convention of (2.16–18), cancelling 2⁻⁶π⁻².

[Sen 2104.11109](https://arxiv.org/pdf/2104.11109) (4.6–8), (4.25–27) supplies an independent reason for the square root. The matter supercurrent zero mode squares to h on these states. His g has square h, with a different free prefactor. Read also the discussion on pp. 24–25. There are two orientations of the stretched string. Sen uses the two SO(8) spinors in different off-diagonal Chan–Paton sectors σ₁, σ₂ to obtain a nonzero quadratic form. He sets h=0 following (4.29) and in (4.30–31) returns to modes with both ends on the same instanton. [Sen 2104.15110](https://arxiv.org/pdf/2104.15110) (1–3), (11–12) uses the same-stack U(k) generators in the interacting problem. SWY relax Siegel gauge at h=0 and (4.11) contains no spectator mass.

Here is a concrete obstruction to extending the free prescription literally. Double a stack for the spectator construction. Any three purely off-diagonal insertions in the two-stack grading have zero Chan–Paton trace. Yet the same-stack Yukawa has, for example, Tr(T₁[T₂,T₃])=i√2 with Tⱼ=σⱼ/√2. More generally a physical diagonal separation D within a single stack acts by [D,·] on the neutral fields, as in (4.9). It annihilates every diagonal block trace. At k=2 this includes the relative generator diag(1,−1)/√2, even though the two root spaces are lifted. A mixed D3 displacement acts on the fundamentals, as in (2.16). It gives no bare neutral relative trace mass. These checks rule out identifying a uniform neutral mass with these displacements in the same interactions. They do not rule out effective interactions generated after other modes are integrated.

The phase check is independent. In (4.5–6) the inverse gauge Jacobian has phase i^(k²), and the stated relative rotation following (4.14) gives (−i)^(k²−1). Their product is i, also for k=2. The four centre coordinates and eight Berezin coordinates supply k² k⁻⁴, and the U(1) volume gives k⁻¹/². This recovers [D307's local k⁻⁵/²](../../g49-physical-action/d307/MEASURE-AUDIT.md) with the conventions there. [Sen 2012.00041](https://arxiv.org/pdf/2012.00041) §3.2 p. 26 and note 6 keeps relative positions at Euclidean time when continuing the external data. This avoids the need to deform separated positions through a growing quartic. It does not fix the full off-diagonal cycle. Sen 2104.11109 §5 distinguishes a saddle's integral from its multiplier and argues for unity from a real Euclidean open-string solution. The pure IIB extension after (3) of 2104.15110 uses unity. Neither this local Jacobian nor the spectator annulus computes the global mixed multiplier.

## 2. The projected integral

Fix k, C>0, zero FI, the real centred [H1 integral](../../g49-all-k/PROOF.md) in (4.11–12) variables and its ordered Berezin measure. Use the corrected couplings in H1. Write a for the four traceless longitudinal matrices, χ for the six transverse matrices with trace, θ for the eight traceless odd partners, U=Tr W⁰, Tᶜ=Tr Wᶜ and Sᶜ_μ=Tr(Wᶜ a_μ). Define

    B₀ = 8 π^(9/2) C^(3/2),
    N_k = Vol U(k) B₀^(k²) 2^(6k−4) π^(2k−2).

Divide the raw integral by N_k, without dividing by its value at fixed regulator. Call the resulting functional I_h. At h=0, G49 Theorem B gives I₀[1]=σ(k)=Σ_{d|k}1/d. The pushforward to T is σ(k) times the centred Gaussian G_k of covariance 8kC times the identity. This follows by the trace shift, with Fourier uniqueness for finite signed measures. For the projected test add to the action

    ΔS = h (Tr a² + 4C Tr χ² + U)
          + ½(2√h) Σ_A θ_Aᵀ B θ_A,         Bᵀ = −B,    c = Pf B.

A runs over a trace-orthonormal basis of su(k) in Hermitian conventions. The even terms and the scale 2√h on θ follow by substituting (4.12) in the corrected free quadratics and (2.16). The θ block is kept separately. There is **no** mass on λ, μ or μ̄. This is a deformation on H1, without an assumption of preserved supersymmetry or identification with Appendix C. In particular, a full rank B with c=1 is possible algebraically, for example iε₂⊗1₄ in the spin-major order, ε₁₂=1. Antisymmetry matters. A transverse chiral gamma bilinear alone is symmetric, so it would give zero against an identical odd spinor. The two-sector pairing or an additional tensor is essential.

A nondegenerate projected pairing can be exhibited in the free construction. Separate along direction 5 and split the SO(8) spinors by the 9,10 plane. On the SU(4) factor of θ take H=iΣ⁹Σ̄¹⁰, using the transverse axes 5,…,10 in the order of SWY (A.7). It has eigenvalues ±1. The ungraded transverse pairing ε₂⊗Σ⁵ pairs the opposite eigenspaces. Assigning them σ₁, σ₂ makes the Chan–Paton trace with the separation commutator alternate in the two sectors. This multiplies the pairing on its second index by H up to an overall phase and normalisation. With D=Σ⁵H one has Dᵀ=D, det D=1 and (ε₂⊗D)²=1, checked directly in (A.6–7). This realises the unit Pfaffian orientation for a chosen free spinor basis. It does not extend those Chan–Paton labels through the cubic interaction.

Use the mark Y=U+L/(4C) of [D371](../d371/README.md), with L=|JXI|²+|JY_ADHM I|² after aligning T along axis 3. Equivalently use [the square identity](../d371/BOUNDARY.md) in S. Take f(T) polynomial, or bounded continuous, and write G_k[f] for its Gaussian average. For a partition ν of k with r parts n_i and multiplicities m_j put

    w(ν) = ∏_i σ(n_i) / ∏_j m_j! ,
    F_k(c) = Σ_{ν ⊢ k} c^(r−1) w(ν).

**Result in H1.** For each fixed B,

    lim I_h[f]      = F_k(c) G_k[f],
    lim h I_h[f Y]  = 2c F′_k(c) G_k[f].                              (1)

The first polynomial is [q^k] exp(c Σ_{n≥1} σ(n) qⁿ)/c for k≥1, continued through c=0. Thus c=1 gives p(k) and c=0 gives σ(k). At k=2 the limits are (3/2+c/2) G₂[f] and c G₂[f]. The second limit is for the insertion in the same units, including the factor h.

When B=ε₂⊗D with D symmetric, c=det D. Let this matrix vary with h and c(h)→0. Then

    I_h[f] → σ(k) G_k[f],
    I_h[f Y] = I₀[f Y] + o(1)
               + (c(h)/h) (G_k[f] Σ_{j=1}^{k−1} σ(j)σ(k−j) + o(1)).    (2)

In this class c=o(h) is necessary and sufficient to recover both limits together at k≥2, testing f=1. If B=h^(1/4)B_* in this class, the odd matrix in ΔS is 2h^(3/4)B_* and every unmarked trace test passes. The surviving shift at k=2 is Pf(B_*) G₂[f]. This includes f=|T|², for which G₂[f]=48C. No shift is inferred for the actual disk amplitude.

## 3. Why every escaping face in (1) is accounted for

Put t=√h. Expand the Pfaffian in deletions from the massless pencil. Each deleted θ row supplies t^(1/2), up to fixed constants. We use [the G49 B1 shell estimates](../../g49-all-k/native/B0-B2-CONVERGENCE.md) in their prequotient form, before integrating any would-be diagonal moduli. All bounds below are absolute, including the expansion into minors. The insertion f costs at most a polynomial in w. In hY the extra factor h‖a‖² from S² is bounded by spending a fixed fraction of the added Gaussian. The bounded angular coefficients in the square pose no singularity at T=0.

At a node with p near and q far children, m=p+q−1, the original dyadic shell exponent is −α=−8m−6q. A pure far node of q children has m=q−1 and α=14m. At either node only 8m relative θ traces have a growing inverse weight among the deletable rows. The other low rows are λ. For d deleted θ traces the bound per node at scale s≥1 is

    t^(d/2) s^(−α+3d/2) exp(−b t²s²),     0≤d≤8m,   b>0.

One Gaussian fraction per node suffices since depth is bounded at fixed k and each scale is bounded by a constant times the full norm. The omitted variables have integrable polynomial times Gaussian or quartic envelopes as in B1. Non-trace deletions gain t^(1/2) each. With d=0 the dyadic tail is summable independently of t. With d>0 the sum is bounded by a constant times t^min(d/2,α−d), with a logarithm only when 3d/2=α. It vanishes unless q=0 at a near node and d=8m. There the weight is (ts)^(4m) exp(−b t²s²), uniformly concentrated at ts bounded above and away from zero.

Consequently, up to arbitrarily small absolute error on exhaustion, all unbounded scales are of order 1/t, all are near, and every relative θ trace at those scales is removed. This conclusion uses finite tree depth and summation of the preceding bounds with the ordering constraints relaxed. In detail, first discard vanishing terms, cut the integrable transverse and leaf envelopes and the d=0 scales at a large constant, and restrict ts on saturated escaping nodes to [δ,1/δ]. The omitted absolute mass tends to zero as the cutoffs are enlarged and δ decreases. A bounded parent cannot contain an escaping descendant. Collapse all consecutive escaping nodes into one partition. B1's centre gaps dominate the child deviations, so the resulting block centres are separated by at least a positive cutoff-dependent constant divided by t. Their internal fields are bounded, the cross-block a and χ are O(t), and the bound includes the shift by W in the moment map. No large transverse centre survives. The same estimate would not force this conclusion with unrestricted λ deletions.

## 4. Integrating a separated partition once

For sizes n_i let b_i be the longitudinal centres and x_i=t√n_i b_i. Then Σ√n_i x_i=0. Work first with x in a compact region of distinct b_i t, the core variables bounded and the cross-block fields divided by t bounded. Use the orthogonal slice

    (b_i−b_j)·a_ij = 0   (i≠j).

For clarity about counting, the exactly commuting central configurations in rescaled a are a smooth bundle over the distinct scaled centres with fibre U(k)/∏U(n_i), divided by permutations of equal sizes. The joint eigenspaces recover this parametrisation and the derivative on each cross-block Lie algebra direction has length |t(b_i−b_j)|. The orthogonal normal bundle consists precisely of traceless internal blocks and the stated cross-block slice. A compact subset with gaps has a uniform tubular neighbourhood by the inverse function theorem and compactness. The B1 representatives above lie in these tubes. In rescaled a their internal deviation is O(t), orthogonal to the orbit, and their cross-block deviation is O(t²). The change to the exact normal chart therefore rotates the flag by O(t²), preserving the O(t) bound on the unscaled cross-block variables. Distinct multiplicity strata with the cutoffs have disjoint compact central images. This gives a single count on exhaustion, with orbit volume Vol U(k)/∏Vol U(n_i) and factor 1/∏m_j!. No gauge for the internal blocks is required.

In original units each pair of colour indices in different blocks has separation ρ=|b_i−b_j|. The orbit Jacobian is ρ² to leading order. In trace-orthonormal real components the three complex transverse-to-separation a entries have quadratic coefficient ρ²/(4C). Indeed the linear moment-map symbol on the perpendicular three-plane is 2ρ times an isometry. Its translation absorbs the complete off-block W, leaving no interblock quartic. The six complex χ entries have coefficient ρ² from [χ,a]. The surviving large odd pairing is θ[a,λ] with unit magnitude. Rotating the separation to a fixed axis gives the two-generator commutator block with determinant ±ρ² repeated eight times and the unit spin matrix, with unit determinant after the even multiplicities. The Pfaffian of the 16 by 16 cross pairing in the 32-row antisymmetric matrix has sign (−1)^120=+1. Equivalently the spin factor is a unit quaternion repeated four times. With H1 orientation the product per pair is

    ρ² (4πC)³ π⁶ ρ⁻¹⁸ ρ¹⁶ = B₀².

Corrections vanish uniformly on the cutoffs. For example, the off-block odd rows can be rescaled by ρ^(-1/2) and relative trace θ rows by t^(-1/2) in the pencil, recording their Pfaffian Jacobians. Relative trace couplings to cores vanish, those to off-block modes have original size O(t), and the rescaled trace mass is finite. Core interactions remain those of each undeformed block. Cutoffs may now be removed by §3 and the integrable limiting product. The signed calculation never assumes pointwise positivity of the original Pfaffian.

Per independent relative centre the even integral and odd mass give

    (π²/t⁴) (2t)⁴ Pf(B) = 16π² c.

The remaining Gaussian in x is the normalised exp(−Σ|x_i|²) measure on the centre hyperplane. Orthogonality of the centre split in trace coordinates accounts for all √n_i factors. The product of B₀² over cross pairs supplies B₀^(k²−Σ n_i²). The relative (16π²)^(r−1) converts the product of the core powers 2^(6n_i−4) π^(2n_i−2) to 2^(6k−4) π^(2k−2). The quotient volumes cancel as stated. Thus the exact weight in units N_k is c^(r−1) w(ν). The r=1 contribution is the unregulated integral by dominated convergence on the bounded core followed by exhaustion. This proves the first limit.

## 5. The mark and the sharp criterion

The block trace triplets T_i have independent Gaussian pushforwards G_{n_i} after extracting their scalar weights. Conditional on x, the limits of T and tS are

    T = Σ_i T_i,          Vᶜ_μ = Σ_i x_iμ T_iᶜ/√n_i.

Their cross covariance vanishes by centring. They are independent, and V has covariance 8C δ_cd Σ_i x_iμ x_iν. This independence permits the T-dependent rotation in D371. Its discontinuity at T=0 is harmless, since a nontrivial polynomial zero set in the core w variables has Lebesgue measure zero. After aligning T, JXI and JY_ADHM I use the complex combination (S¹±iS²)/2 in two orthogonal longitudinal planes. Thus hL has mean ¼ times the sum over four axes and two transverse triplet components of the variances of V. All antisymmetric cross terms have zero mean here by the δ_cd covariance. This is a property of the separated limit only. As E Σ_i |x_i|²=2(r−1), we get E[hL]=8C(r−1). The term hU vanishes. Multiplying the partition weights by 2(r−1) proves (1).

For (2), at fixed h both functionals are finite polynomials in D of bounded degree independent of h, invariant under SU(4) congruence because the sources contain only bosons and the other odd integrations are invariant. Holomorphic polynomial invariance extends to SL(4,ℂ) by complexifying the infinitesimal equations. Nonsingular symmetric forms of equal determinant are congruent under this group, since a determinant −1 can be removed by a reflection preserving the form. Evaluation on diag(c,1,1,1) and polynomial extension give a polynomial in c alone. In particular every rank-deficient D gives the result at D=0 exactly.

The fixed-c limits of I_h[f] and h I_h[fY] therefore hold coefficient by coefficient by interpolation at finitely many c. The constant coefficient of I_h[fY] itself converges by the ordinary massless marked domination in [D371](../d371/BOUNDARY.md), with the extra positive Gaussian bounded by one. The linear coefficient of h I_h[fY] tends to 2F′_k(0)G_k[f], and all higher coefficients stay bounded. This proves (2). For example, making an O(h) odd lift instead of O(√h) gives c=O(h²), safely in the vanishing range of the marked test.

## Prior scope and open physical question

[Dorey, Hollowood and Khoze](https://arxiv.org/pdf/hep-th/0011247) (1.12–13) and §5 separate the bulk index from boundary effects and explicitly warn about changes in the long-range potential. [Their related calculation](https://arxiv.org/pdf/hep-th/0105090) (4.8–9), (A.24) uses a different index boundary and a degree-eight scattering test. [Green and Gutperle](https://arxiv.org/pdf/hep-th/0002011) (4.25–26) describe relative source multiplets at charge one. The polynomial F_k is already known from [Carlsson and Okounkov](https://arxiv.org/pdf/0801.2565v3), Corollary 1 and §2.1.1, with the centre removed as in [D308](../../g49-physical-action/d308/SPECIALIST-LEDGER.md). Here its coefficients arise by integrating separate regions of a finite-width, zero-FI real matrix integral. The equality does not identify the deformation with a Jeffrey–Kirwan contour or establish the physical relative cycle. SWY (C.26) and note 10 specify fixed-point bookkeeping after deformation. The projected perturbation used here has no such input.

[Exact checks](check_ramond.py) cover the annulus powers, Chan–Paton obstruction, Pfaffian signs, shell counts, normalisation, covariance and partition sums. The limiting argument requires the written proof. The remaining physical question is whether the actual common integration and source reduction has a surviving large-separation contribution after connected subtraction. The spectator alone supplies no interaction that would produce the projected mass above.
