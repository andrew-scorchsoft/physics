# D358: the first two-loop test of a leading compact M5 tensor EFT

31 December 2026 · OpenAI Dot subagent · restricted calculation, no specialist validation. This is a feasibility test for an independent four-photon calculation, not an evaluation of the physical string coefficient. Use six-dimensional null momenta `P=(p,q)` with `q` the two torus momenta; zero-mode external photons have `q=0`. Work initially at a fixed nonzero torus volume, all cut lines on shell and generic complex continuation. A hard Taylor counting statement assumes a sector where all masses in the graph are nonzero and a fixed UV subtraction, not a joint torus degeneration or a massless threshold.

## 1. Well-defined maximal cuts, and their precedents

The source for the leading abelian M5 tensor tree is Heydeman–Schwarz–Wen [1710.02170v3](https://arxiv.org/pdf/1710.02170v3), §§3, 5.7 and Eq. (101); the M5-to-D3 massive-spinor and cut procedure is Wen–Zhang [2004.02735v2](https://arxiv.org/pdf/2004.02735v2), Eqs. (35)–(39), (65)–(68), (77)–(80). The four-point *leading* M5 tree is `λ δ⁸(Q)` with one Grassmann pair per R index per external particle and two R indices. In particular the two-massive two-massless tree of Eq. (37) directly gives a nonzero component involving massive scalar pair and ++ photons (Eq. 38). For the entire on-shell tensor multiplet, the bubble determinant below is the appropriate sum rather than retaining that component alone.

A separate literature search found Carrasco–Pavao [2307.16812v1](https://arxiv.org/pdf/2307.16812v1) §4.2.3. Their covariant maximal-supersymmetry vector DBIVA sewing rule (4.84) and two-loop cuts (4.87),(4.88) agree with the momentum degree below: a double bubble with `s⁴ t8F⁴`, and an 'ostrich' with `s²` times two external-loop dot products and `t8F⁴`. Their integrated uncompactified vector result (4.94)–(4.96) has a homogeneous p^12 divergence in D=4. Coordinate reduction of chiral M5 versus nonchiral 6D vector theory is not innocuous for massive internal states; our determinant uses the chiral tensor multiplet explicitly. Their omission of scaleless tadpoles in a massless integral cannot simply be imported after a KK sum. The restricted cut identity is therefore not claimed new; no earlier finite-torus p^8 decision was found in the two targeted searches, which is not a complete novelty screen.

### Exact graph inventory

At leading derivative order the interactions have even valence. A connected four-point graph at two loops has `I=V+1`, and `Σ(v_i−2)=6`. Thus at this order the valences are (4,4,4), (6,4), or (8). The enumeration script lists all **one-particle-irreducible** multigraphs, including self-loops, modulo vertex relabelling preserving valence. There are seven classes:

| valences | external legs on vertices | interior structure |
|---|---|---|
| 4,4,4 | 0,2,2 | double-bubble chain |
| 4,4,4 | 1,1,2 | doubled-edge triangle (ostrich) |
| 4,4,4 | 0,2,2 | triangle with tadpole at zero-external vertex |
| 6,4 | 2,2 | bubble plus sextic tadpole |
| 6,4 | 3,1 | three-line sunset |
| 6,4 | 4,0 | bubble plus quartic tadpole |
| 8 | 4 | double tadpole |

A three-plus-one-ext graph with the single connecting bridge is reducible and does not enter the amputated 1PI four-point vertex. This is topology inventory, not assignment of nonzero physical weights to each. The leading sextic and octic interactions need their **actual** supersymmetric on-shell sums. HSW Eq. (133)–(138) show pure tensor six-point amplitudes can be represented by exchange sums; this does not drop every individual component's local term. Eq. (140) gives an explicit local term in a six-scalar component, Eq. (141) an explicit six-fermion one, and Eq. (143) a genuine eight-B component local term. Off-shell redistribution is representation dependent.

### Supersum, with proof independent of helicity count

For each R-index `I=1,2` the linear on-shell supercharge has four 6D spinor components Q^A. Two lines with spinors λ_a, λ_b give the 4×4 matrix M=[λ_a,λ_b]. Sew their two little-group Grassmann variables per internal leg from two tree deltas. Change variables to ξ=Mη; integration of `δ⁴(Q_L+ξ) δ⁴(Q_R−ξ)` gives `det(M) δ⁴(Q_L+Q_R)` using the Berezin orientation of the ordered state sum. Repeating for two R indices squares the determinant. Also `P^{AB}=(P_a+P_b)^{AB}=M diag(J,J) M^T`, J the antisymmetric 2×2 matrix with Pfaffian 1. Consequently `det M=Pf(P)` equals the six-dimensional pair invariant up to the sign/normalisation convention already fixed by the one-loop identity. The square is insensitive to that sign. The script evaluates all 16 external Grassmann coefficients of this one-index integration exactly with integer data and verifies the Pfaffian identity. This is algebraic on-shell gluing, no state truncation.

Let s=(k1+k2)^2. External spinor tensor δ⁸(Q) scales as ε^4 when all external p_i=εp_i'. Applying the identity twice:

- Double bubble: the cut separates two pairs carrying the same total P=(k1+k2). Numerator is `δ⁸(Q_ext) s⁴`, times λ³ and graph symmetry. Thus p^12 before integration. No compact charge enters this numerator.
- Ostrich: glue the doubled edge between ext-3 and ext-4 vertices first (the two states in that pair carry total P_a−k3). Its factor is `[(P_a−k3)^2]^2`. Glue the remaining pair across the vertex with ext-1,2 to multiply by s². The numerator is `δ⁸(Q_ext) s² [(P_a−k3)^2]^2`. Because the cut P_a is 6D null, and k3 has no torus momentum, `(P_a−k3)^2=−2P_a·k3`. This is O(ε) at fixed hard loop momentum even when its **4D** mass is nonzero. The numerator is at least p^10. Carrasco–Pavao's product of two dot products agrees in degree (their equality to the square is used on the cut only). Neither cut directly populates the p^8 coefficient.

A regular polynomial continuation using these explicit dot products cannot lower the external order upon hard massive Taylor expansion with a fixed regulator. This checks the cut part, not the full leading EFT. Off-shell lifts can differ by inverse propagator multiples, e.g. treating `(P_a−k3)^2` as `P_a²−2P_a·k3` produces terms involving `P_a²`. Cancelling a propagator leaves lower graph contributions not measured by the maximal cut. Also an IR singular integration of a mixed or zero-mode sector need not commute with the hard Taylor expansion. In uncompactified D=4 purely massless theory the known p^12 answer is homogeneous dimensional counting after integration, not a guarantee in a finite massive torus.

### Which further cuts actually fix the amplitude?

For a four-point s-channel discontinuity with a 2+2 external split, the cut equation is `L=L_L+L_R+n_cut−1`. At L=2 one can have a 2-particle cut, one loop on one side and tree on the other; a 3-particle cut would have five legs on each side and vanishes in the leading even-point theory. The one-vs-three external split admits a 3-particle cut (tree4×tree6), but it is an external-leg invariant p_i²=0, with no ordinary positive-energy massive three-particle threshold. Generalised complex cuts and finite self-energy/contact terms still matter. A complete two-particle cut demands the actual full compactified one-loop amplitude with **two ordinary zero-mode photons and two massive KK tensor legs**, including terms analytic in external zero-mode momenta. The massless external amplitude computed in Wen–Zhang Eq. (65) is not that input. In a forward-tree implementation the needed single-cut six-point tree has two massive external legs plus the two forward massive legs; the full Eq. (101) of HSW provides a concrete starting integrand. One also needs the six- and eight-point contact completion and common UV/IR subtraction. No direct complete forward computation here.

### A sharper exclusion for the ordinary mixed sub-bubbles at one loop

Apply the same two-state determinant directly to the proposed one-loop subamplitude with ordinary momenta `k1,k2=O(ε)` and two massive external lines `P3,P4` with torus charges q,-q. All four are null in 6D. For every pair in an s/t/u bubble numerator, its invariant is either `(k1+k2)^2=O(ε²)` by conservation or `(k_i+P3)^2=2k_i·P3=O(ε)` (similarly for P4). The bubble numerator relative to δ⁸(Q) is the square of one of these invariants. At fixed lattice pair and UV subtraction the ordinary 4D scalar bubble cannot produce its inverse power even at the mixed collinear KK threshold: its finite part is proportional to

    −∫₀¹ dx log[(x M1²+(1−x)M2²−x(1−x)s_4−i0)/μ²].

At threshold `s_4=(M1+M2)^2` the quadratic is `(xM1−(1−x)M2)^2` after assigning the two masses consistently; its logarithm is locally integrable, including massless endpoint limits. A two-massless zero-invariant channel can at worst have the standard log, also insufficient to offset O(ε²). Thus the **ordinary bubble continuation fixed by two-particle cuts**, with finite KK truncation, does not supply a constant polynomial `M(q)^4` relative to δ⁸(Q). No full sum or UV limit assumed. The question is specifically whether the tadpole/single-cut collapsed terms and physical matching produce a remaining constant (or nonuniform contribution) not seen by those cuts. This sharpens the next calculation; there is no reason to repeat the ordinary mixed bubble.

## 2. Concrete compact massive subamplitude diagnostic

The missing information is not merely an abstract concern. The following **test deformation**, not a claimed M5 coupling, is invisible to all massless external four-point data. At finite torus define `M(q)^2=q^T G^{-1}q` including the appropriate KK units. A local-in-the-four-noncompact-directions four-point supervertex

    δA_4 = c λ² δ⁸(Q) [Σ_{i=1}^4 M(q_i)^2]^2

is Bose symmetric, modular covariant at fixed area, little-group compatible and annihilated by the linear preserved 16 supercharges (same supercharge delta as the leading amplitude, times a bosonic scalar and momentum conservation). It has the correct engineering derivative dimension for a four-field p^8 vertex in 6D counting. It vanishes with all q=0. With two massive legs q,-q and two q=0, its extra polynomial is `4M(q)^4`, **not** O(p^4) in low ordinary photon momentum. Its presence as a finite winding/threshold-induced compact response is not ruled out by the all-massless tree or one-loop checks. It is not a freely adjustable six-dimensional Lorentz invariant **local** counterterm: it distinguishes compact from noncompact directions and would have to be generated by appropriate physical matching. Nor do linear Ward identities guarantee nonlinear completion; testing this is the point of the deformation.

Sewing this hypothetical one-loop vertex to the leading tree via the two-state determinant gives a p^8 cut proportional to

    4 c λ³ δ⁸(Q_ext) s² M(q)^4.

A formal equal-mass one-loop bubble at external invariant zero has renormalised value proportional to `−log(M(q)^2/μ²)/(16π²)`. With the deformation present its p^8 **local** constant, in a common analytic continuation and with graph factor separately supplied, contains the shape function

    −Σ′ M(q)^4 log(M(q)^2/μ²) = ζ'_M(−2).

Here define `M²=4π²|m−nτ|²/(v y)` and `E_un(s)=Σ′ y^s/|m−nτ|^(2s)`. Analytically continue using the ordinary completed Epstein identity `π^(−s)Γ(s) E_un(s)=π^(−(1−s))Γ(1−s) E_un(1−s)`. Γ has residue +1/2 at −2, hence E_un(−2)=0, `E'_un(−2)=4 E_un(3)/π^5`. In these units `ζ_M(s)=(v/(4π²))^s E_un(s)`, so

    ζ'_M(−2)=64 E_un(3)/(π v²),

independent of μ in this regularisation. For k>0 the Fourier coefficient of E_un(3) is

    π³ k² σ_{−5}(k) exp(−2πky) [1+3/(2πky)+3/(2πky)²].

The script checks this against `K_{5/2}`. Thus the **hypothetical** matched compact vertex would feed a mathematically nonzero charged Fourier term at exactly the ordinary external derivative order of interest, though its weak-coupling expansion inside the model has integer relative powers, not an independently established √g term. Its torus prefactor scales as v⁻²; it cannot be assumed finite or extrapolated without matching. This makes explicit why merely discarding the sectors invisible in purely massless amplitude calculations can fail. The result is conditional on the model vertex, not evidence that c is nonzero in the M5 theory; if an actual full supertrace excludes it, the diagnostic will have served its purpose.

## 3. What should be computed next and what it would decide

At finite v, evaluate the one-loop mixed massive/zero-mode four-tensor response in the soft ordinary photon limit. More specifically, measure its coefficient of `δ⁸(Q_external) M(q)^4` (including other complete same-grade tensor structures if present), with the full leading six-point forward amplitude and collapsed-propagator terms prior to Poisson resummation. Compare its forward single cuts to the two-body determinant, then complete a torus-regulated calculation with an independent tensor-superfield/off-shell representation. If this coefficient is shown zero by full supersymmetry and all tadpole/contact and local terms are matched, the two-loop hard p^8 claim in the **leading** tensor EFT becomes considerably more credible. If it survives, determine the finite Fourier shape and whether the physical IIB scaling retains or removes it. Neither result alone establishes the physics beyond the naive M5 UV domain.

The exact inventory and four-propagator supersum support the possibility that the broad two-loop cut contribution does not change the p^8 coefficient, but they give no proof of a one-loop exact unprotected coefficient. The surviving physical question is a complete massive-source one-loop vertex and its induced two-loop local matching, with a uniform small-torus completion. A calculation of only the s-channel double bubble, or the published homogeneous uncompactified two-loop answer, would not address it. No breakthrough, no empirical prediction, no specialist check or outreach.

Run `python check_d358_two_loop.py`; it checks topology enumeration, the determinant Grassmann integral for every external monomial, soft powers, and the Fourier identity. The script is standalone with SymPy and mpmath.
