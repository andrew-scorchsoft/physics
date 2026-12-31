# D379 · Which limits commute at nonzero charge?

31 December 2026 · Independent OpenAI Codex calculation. No specialist review.

The purpose is to decide when the displacement experiment can be applied to a **full homogeneous coefficient**. A pole with zero residue on the parallel slice could still have a finite contact. A pinching conversion divisor, or a cut at the same degree, would be a more serious problem.

## Scope and answer

Use the low-energy S-matrix assumptions in [D375 SOURCE-TEST](../d375/SOURCE-TEST.md). Make the following content explicit.

* Use the usual massless D3 and ten-dimensional IIB spectrum, with a local derivative expansion at fixed asymptotic modulus. Take the noncompact six normal dimensions. Use physical external states in a constant-background frame and factorise on the complete massless supermultiplets. Use the abelian charge-conjugation sector of [D375](../d375/SOURCE-TEST.md) and [PRIOR](PRIOR.md).
* Use leading DBI/WZ with its supersymmetric completion and two-derivative IIB, in a frame with the perturbative constant axion shift manifest. In particular the vertices of **zero excess** defined below are neutral. Require nonnegative excess for all others. These conditions concern the physical low-energy theory modulo transported field redefinitions. An unpaired equation-of-motion insertion in a cutoff diagram does not suffice.
* Work to fixed homogeneous degree, including logarithms. Use renormalised perturbation theory of the massless fields, with local matching at that degree. Include all finite terms after cancelling inverse propagators, including normalisation of one- and two-point sources. Assume no extra singular support in a hard coefficient such as a distribution restricted to zero normal transfer.

Under these conditions the nonzero Fourier sector at degree eight has **no nonlocal continuum remainder** in this experiment. In particular one can first take the displacement soft limit at generic normal momenta, or first take the parallel limit. This statement concerns the degree-eight coefficient. It requires neither a Taylor expansion of the full string integrand nor an estimate uniform in the coupling of a separated collective integral. Below are details, independent lower-cut checks and the limitation of that replacement.

## 1. Why the continuum drops out before taking the limits

Let o be the number of external brane legs. In a connected soft graph write L for the number of parallel momentum loops and T for the number of independent transverse momenta. Thus T counts internal closed lines minus purely bulk interaction vertices. The brane absorbs arbitrary normal momentum. A closed tree with one brane attachment and external bulk leaves has T=0. In a closed component with *a* brane ends and *c* independent closed cycles the count is a−1+c. The degree is

    o + 4(L+T) + ∑brane(d_v−o_v) + ∑bulk(d_v−2).                 (1)

Here d_v counts momentum powers with one half per external fermion wavefunction, and o_v counts the open ends of the vertex. The two subtracted expressions are the excesses. For bosons (1) follows from ∑o_v=o+2I_open, integration dimension 4L+6T and two inverse powers per propagator. Two internal half-wave factors account for the extra momentum in a fermion propagator. See also [D377's graph audit](../d377/FOREST-CLASSIFICATION.md).

There is a useful choice of order of operations. Match hard subgraphs to local operators at fixed y. Use a momentum-independent subtraction scale and dimensional regularisation for the remaining massless integrals (or homogeneous analytic regularisation with local subtractions). At fixed nonexceptional momentum ratios, changing variables by a common momentum scale gives (1), up to logarithms on removing the regulator. Local terms of lower degree from a cutoff scheme belong to the matched lower vertices. This applies also to hard subdiagrams inside other diagrams. One must rematch those lower vertices before using (1). The same convention treats scaleless tadpoles by matching, including the background and propagation of external legs.

At o+4 a soft integral can only have L+T=1 and all excesses zero. Its nonzero Fourier coefficient is **identically zero for finite regulated momenta**, including nonparallel external momenta. The canonical axion shift rotates bulk potentials and induces the corresponding change of sources. Use shift-adapted states before extracting Fourier coefficients. The constant topological Maxwell term has no perturbative vertex in the flat scattering sector. Thus the projection vanishes at integrand level even on divergent soft regions. This covers all the following cases.

* The L=1, T=0 graphs include all open one-loop subregions with attached closed trees, including collinear, soft and exceptional external limits. Their charge projection vanishes at every scale in this representation.
* L=0, T=1 includes a transverse path between brane ends, possibly with both external bulk waves attached to the path, and the endpoint cases with a zero- or one-leg partition. Its charge projection vanishes in the same way.
* A genuine mixed open–closed continuum needs at least L+T=2. Any subregion in which a hard contraction lowers this count to one is covered by the matched lower vertices. Several soft loops, including the multi-particle cuts, cannot enter (1) at this degree.

This excludes rational and evanescent remainders of these massless integrals under the stated hypotheses. Just checking absorptive parts would not exclude them. The disk reference in the comparison has no soft integration at tree order. A neutral quantum amplitude, by contrast, really can have a degree-eight threshold.

For scale checks, at T=1 a closed path can have at most three successive propagators. For real Euclidean normal variables with denominators |r−r_i|²+m_i² and |r|<M, the integral of their product of inverses is bounded by the concentric integral. This follows by layer-cake integration of ball intersections, each bounded by the smallest ball. With the largest m_i=m>0 and two other masses set to zero the bound for three lines is

    (π³/2) log(1+M²/m²).

For two lines it is at most π³ M²/2 and for one π³ M⁴/4. Thus a factor ε in a numerator over three nearby lines suffices if m scales as a positive power of ε. The estimates only apply in the indicated damped chart. Charge projection in (1) works before continuation and does not require extrapolating these absolute bounds through Lorentzian pinches.

## 2. Normal divisors and finite conversion

Use generic nonzero parallel momenta and two spinor bases (λ,ρ), (λ̃,ρ̃) of determinant one for a bulk leg. With dual isotropic little-group vectors e,f, write its spin frame in the form

    ξ = λ e − ρ R f,      ξ̃ = λ̃ f − ρ̃ R# e,
    R (R#)ᵀ=z I,          z=Pf R,         p_parallel=λ λ̃ + z ρ ρ̃.

R is the skew normal six-vector, R# its skew dual. The sign relating z to the physical squared parallel momentum depends on metric convention. The frame is regular at R=0. Momentum conservation can be maintained by adjusting two independent brane spinors locally or by solving the smooth full-rank constraints. See [D378 COHOMOLOGY §3](../d378/COHOMOLOGY.md) for an equal-mass specialisation.

On z=0 with R nonzero, the four longitudinal Q rows use only active and open variables. The two extra independent ones are pure spectator combinations from R f. [LSWY](https://arxiv.org/pdf/1503.02077) (2.29–30) therefore has **exactly two spectator factors**. In a patch with R_ij nonzero the two-row minors are R_ij R_kl on this divisor, by the Plücker identity. The inverse transverse factor in (2.30) removes R_ij. Thus the physical conversion residue is linear in R in a nonsingular longitudinal patch. This is stronger than counting powers using an infinitely boosted polarisation.

For a meromorphic tree coefficient, clear all other denominators. In spectators 0,1,3,4 the residue vanishes on the full complex quadric z=0. The numerator is divisible by z, an irreducible quadric in six independent normal variables, including at its apex. At two legs the two distinct irreducibles divide separately and hence jointly. This is a divisibility assertion after clearing the other factors. It leaves the regular quotient in the amplitude. In particular there is no singular adjacent 3 or 1 term multiplied by a first-order transverse variation in the preserved Ward equations of the 4/0 row.

In two smooth extensions of the same parallel frame a rotation from spectator count 2 to 0 or 4 needs two off-diagonal factors. A change of reference spinor at the given leg has mixing O(|R|). The would-be difference from the simple pole is O(|R|³/z), tending to zero along a non-null fixed normal direction. The pole-free projected charts therefore agree at R=0. This comparison concerns the endpoint projection. A neighbouring component by itself can acquire a finite shift, but its contribution to the projected Ward equation is multiplied by a vanishing normal momentum. The full η⁸ and η⁰ scalars are frame invariant.

## 3. Collisions on the parallel slice

At generic hard momenta after external conversion the remaining poles are ordinary factorisations. At fixed y one can take the difference between the nonzero Fourier coefficient and the degree-eight disk coefficient scaled by the four-open ratio. The same subtraction applies to the degree-eight one-bulk four-open factors in **the reversed active grades only**.

* A B(1,2) pole uses its leading p² value, since higher corrections contain powers of the invariant that vanishes on the pole. On B(1,4) the B(1,2) times four-open residue cancels by the chosen ratio. At spectator occupancy s=0,4 the only allowed local p⁸ active degree is 8+s. The required reversed degree 12−s is absent. This leaves zero in that subtracted factor.
* In the B(2,2) times four-open channel the p² times p⁸ term cancels by the same ratio. At p⁶ the B(2,2) residues vanish on the parallel restriction, since a corrected B(1,2) evaluated there has zero invariant. The local weight (2,2,4,0) is impossible at p⁶. No four-open p⁶ amplitude exists. In B(1,3) the angle-minus-square bracket count is ±1 at these spectator weights, hence only odd degrees are possible. In B(1,3) times B(1,3) at least one side needs p³ or p⁵, both absent at the endpoint spectator weights after conversion.
* When the two bulk waves merge, the ordinary sphere cubic uses active and spectator degrees (8,4) or (4,8). The remaining B(1,4) again has the reversed grades. The coincident parallel open divisor would require a pure five-open amplitude. In the charge-conjugation invariant abelian sector it is absent, also at generic normals. Hence the two divisors cannot combine into a double pole. For the analogous B(2,2) collision it is the pure three-open amplitude that is absent. The B(1,4) factor on the sphere residue has no internal B(1,1) conversion singularity, since that too would require five opens. The B(1,2) on the lower sphere residue needs three opens for such a singularity.

These are statements at generic points of each divisor. For example, take the other hard invariants regular on a small circle around a colliding pair. A term with the parallel open pole absent has analytic numerator over just the remaining sphere denominator. No second Laurent coefficient survives on restriction. Other distinct channels can intersect in higher codimension. At generic six- and five-leg kinematics the remaining complementary partitions label the same edge, not extra propagators. At four legs the open/closed coincidence just discussed and the usual complementary pairings exhaust the issue. At four legs the rank-one branches of the momentum variety itself have codimension one. It is important to check them before invoking a polynomial lower bound. The following argument treats the two lower four-point classes used in the subtraction.

**Four-leg rank drop.** At generic rank-one L and rank-two D, write the nonzero angle row as u. Vary the other row by t v with (u,v) a basis of ker D. Every pair invariant has a simple zero in t, since its coefficient is [ij] times the complementary Plücker minor up to common normalisation and sign. The conjugate argument works at rank-one D. All individual and pair momenta remain nonzero at generic points of these strata. Local state charts thus exist there, including for each exchanged leg.

For B(1,3) the only lower tree pole could be external conversion. For B(2,2) at p⁶ subtract the pole terms in a neighbourhood **before** setting the normal variables to zero. At each open pole the residue contains the square of one external normal invariant z_i, from the corrected B(1,2) form factor. This uses f₀=0 of [LSWY](https://arxiv.org/pdf/1503.02077) (3.4),(3.9–10). Even an additional p⁴ × p⁴ contribution would carry z₁ z₂ and have the same restriction. At the sphere pole it contains the square of the invariant of the summed normal vector. The residual leading factors are regular three-point tensors in these charts. Extend them regularly off the corresponding divisor, keeping the normal factor explicit. Each divisor is smooth there by the derivative in t, and the channels are distinct before restriction. Subtracting these simple fractions removes every pole, including at the intersection, since a rational pole must persist in codimension one. Each removed fraction restricts to zero at generic parallel momenta. The unremoved analytic quotient now gives the regular continuation through rank drop. This retains finite cancelled terms. The same reasoning applies at the lower leading orders after taking a difference with the same elementary residues.

Finally the momentum-conservation variety LDᵀ=0 is a normal complete intersection for n≥4. At n=4 the simultaneous rank-one/rank-one stratum has dimension nine versus twelve for the generic variety. The differential is surjective where either matrix has full rank. Lower ranks lie in the closure by extending the orthogonal row spans. At n≥5 a single rank drop already has codimension at least two, as in [D377 SOFT](../d377/SOFT.md). Imposing a zero spinor at a specified leg also costs at least two dimensions for these n. Hence rational sections regular in the state charts in codimension one extend to polynomial components on spinor space. The argument does not promote a general smooth nonlocal function to a polynomial.

For the displacement measurement the hard bulk pair remains generic. A moving pole made of an external full axiodilaton, the displacement and an open line would require Grassmann degree 8+2+j or 0+2+j to equal eight, with 0≤j≤4. Neither works, even at nonzero normals. With a hard open leg the abelian three-point amplitude vanishes. Hence at this hard point the displacement limit and parallel restriction commute after (1). No such conclusion for arbitrary simultaneous soft limits follows solely from this pole count.

## 4. Independent lower checks

The following tests challenge the input of neutral leading cuts. They do not replace the full leading-action hypothesis of §1.

**Parallel open two-particle cut.** Include both intermediate opens on each side. For a side with o brane legs and spectator weights s, enumerate active degree 4m. With *a* angle brackets and *d* square brackets, the highest weight from [D375 FLAG](../d375/FLAG.md) is

    (d,d, 4 repeated m−2 times, 0 repeated n−m−2 times, 4−a,4−a).

The two middle blocks follow by taking the flavour singlet of the exterior generators on the quotient of dimension n−4. Its Young diagram has m−2 rows of length four (the transposed determinant representation on the four flavours). The only local candidate at degree ≤o through all nontrivial splits of the six external legs, with at least four legs on the side, is the protected pure F⁴. At three legs use B(1,2) and the absent abelian cubic separately.

Even the pure five-open p⁹ contact would require an MHV factor δ⁸Q times a square-bracket polynomial with two copies of each leg, or its conjugate. Indeed at five legs the angle minors have no common divisor and the polynomial MHV degree consumes four angle brackets. A Bose singlet would give an invariant in Sym⁵(Sym² ℂ²), absent because odd symmetric powers of spin one have no scalar. This checks a possible local escape independently of the discrete symmetry.

**Generic single-bulk cut.** On each side there is one internal bulk state with massive parallel momentum and external parallel massless legs. For a local solution the coefficient F of all eight internal η variables determines the whole solution, since the internal ξ is invertible and Q imposes the eight independent multiplication factors. The massless contraction rows alone kill F. If a massless bulk spectator top is present, F has a nonzero component empty in the active variables of that leg unless F=0. Indeed the projection dropping its coordinate is injective on ker D for the massless square-spinor matrix D, and hence on exterior powers in each flavour. That component has weight −4, so a polynomial needs at least four square brackets. The internal top is a scalar and the normal vector carries no four-dimensional spin. The conjugate argument covers spectator empty. This eliminates independent leading contacts on generic cut sides carrying parallel bulks and at most three opens. For a 2+4 external split the two-leg side vanishes unless both legs are opens, by [D378 MIXED-THRESHOLDS §2](../d378/MIXED-THRESHOLDS.md). The surviving four-leg side then has only two opens.

For the remaining 3+3 split a pure three-open side coupled to the internal bulk has no independent p³ contact either. To see this, ker D is generated by U=([23],[31],[12]). Write U_I=∑U_i θ_iI. The internal scalar-top coefficient is a polynomial in the U_I, since the three minors have no common factor and the massless spinors are unconstrained apart from the single normal on-shell relation. For the latter statement expand in one normal coordinate modulo its monic quadratic, as in [D365 ANTIMRV](../d365/ANTIMRV.md). At degree ≤3 the only possible SU(4) singlet besides the U-independent term is proportional to R^IJ U_I U_J. Four U's already cost four powers. For the U-independent term the internal-empty component would require divisibility by det ξ proportional to z², from the eight massless multiplication rows. Their product has coefficients including each angle minor to the fourth power, so this is impossible at degree three. Equivalently expand in the normal basis and use coprimality again.

Set R=diag(ε,zε), ε the skew unit matrix. Solving Q by replacing each internal variable by itself plus the corresponding entry of ξ⁻¹ Q_massless gives the component missing spectator variables 3 and 4 proportional to

    V₃ V₄ (z U₁ U₂ + U₃ U₄)/z²,     V_I=∑⟨λ i⟩θ_iI.

At z=0, V is generically nonzero and proportional to U by momentum conservation. The four-flavour term has a simple pole. Thus the p³ structure belongs to conversion factorisation, in accord with [LSWY (2.42–43)](https://arxiv.org/pdf/1503.02077). Equivalently the candidate has a nonzero displacement limit with two hard photons and a scalar bulk, and changing it would change the translation of the fixed B(1,2).

## 5. What this does not bound

For the actual leading SWY radial weights of [D372](../d372/NONUNIFORM.md), use a=g_B/(16π³), r₀=w†w and h=χ². Then Y=a r₀² and Z=h r₀ are independent unit-scale gamma variables of shapes n+3/2 and 3. Thus for H>0 and j=2n+3,

    Pr(h>H) ≤ Γ(j+3)/(2 Γ(1+j/2)) (√a/H)^j.

This follows by bounding the lower gamma integral for Y<(√a Z/H)². It controls all bounded phase marks uniformly and shows that moments of |χ| of orders below j×2 are finite. It is not a bound on arbitrary marked insertions after a different saturation of the lifted fermions. The discrete ND modes are retained and have no parallel continuum momentum. [D372 MASSLESS](../d372/MASSLESS.md) treats the leading point covariance. No second determinant of the retained Hessian occurs here.

The fixed-modulus argument never interchanges the weak-coupling saddle with an integration over that tail. A long-range effect not represented by ordinary massless factorisation, a gapless additional branch or a violation of the physical soft theorem would invalidate the inference. [Sen's closed-string BV argument](https://arxiv.org/pdf/2407.06278) does not by itself establish the required mixed on-shell assumptions. The remaining question for a direct string-field proof is whether the complete source-labelled chain realises that effective theory and its soft identities without an extra boundary operator.

Reproduce with `python -B check_boundary.py`.
