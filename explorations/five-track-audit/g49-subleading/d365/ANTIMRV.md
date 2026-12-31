# D365 — the same-top six-point anti-MRV source and its first nonlinear scalar completion

**Status:** exact classification of the regular local homogeneous supersymmetry vertex at p8 under the stated polynomial on-shell hypotheses, its first nonlinear scalar-soft completion, and separate ordinary tree calibration. Neither a physical charge-one amplitude nor all-multiplicity nonlinear completion has been calculated. AI research, no specialist validation.

## 1. Exact classification

In the notation of Lin–Shao–Wang–Yin (LSWY) [1503.02077v3](https://arxiv.org/pdf/1503.02077v3) Eqs. (2.5)–(2.12), the 4D open multiplet has four θ variables of little-group weight t^-1, and amplitude weight t^-2 per open leg; the bulk multiplet has eight η variables, bottom τ and top τbar. The four neutral photons with two of each helicity and two top scalars have total degree 24 (four open multiplets plus two bulk have total 32 Grassmann variables). Thus it lies in the maximal-degree anti-MRV sector, related by CPT to degree-eight MRV with bottom scalars, and opposite instanton charge.

At generic finite on-shell momenta, rank(Q)=8, and annihilation by all Q implies the degree-eight MRV is δ⁸Q F, with F Grassmann-independent. Its derivative order p8 leaves momentum degree four in F. At every open leg t^-2 demands at least two dotted spinors; the resulting eight spinors already use the full degree. Thus if F is polynomial it has exactly two dotted spinors per open leg, nothing from bulk momentum and no undotted spinor. Lorentz invariance pairs the dotted indices. Introduce X=[12][34], Y=[13][24], Z=[14][23] with X−Y+Z=0. All pair contractions with degree two on each leg reduce to the span of X²,Y²,Z² using Schouten. The two transpositions (12),(23) show aX²+bY²+cZ² is fully Bose symmetric iff a=b=c. The two bulk scalar positions are automatically symmetric. Therefore up to overall normalization the unique F is

```
F = [12]²[34]² + [13]²[24]² + [14]²[23]².
```

This conclusion does not merely assume polynomiality of F. In the scalar-bottom MRV, the two photon-helicity components with all degree from open legs are A12=<12>⁴F and A34=<34>⁴F. Both must be local polynomials in open spinors and bulk vectors (the closed scalars require no polarization denominators). Use the complexified on-shell ring: eliminate p6_parallel by parallel momentum conservation, and choose six Cartesian transverse components v5,v6. Adjoin v51 and v61 by their monic independent null-shell quadratics over the polynomial ring B in all open λ,tildeλ, p5_parallel and the remaining ten transverse components. This is a free B module with basis 1,v51,v61,v51v61. The equality A12<34>⁴=A34<12>⁴ holds as a polynomial identity on generic on-shell momenta, hence in this reduced ring. Expanding in the free basis, coprimality of <12>,<34> in B implies A12 divisible by <12>⁴ coefficientwise. F is polynomial as required. This argument is specific to generic four-open plus two-bulk kinematics; it must not be applied to the four-open momentum-conserving special case where LSWY (2.19) has a harmless rational F.

CPT (LSWY Eq.2.12) gives

```
A_anti = (Σ_pairings <ij>²<kl>²) Qbar^8[θ1⁴ θ2⁴ θ3⁴ θ4⁴ η5⁸ η6⁸].
```

Here labels/helicity signs follow LSWY conventions, and the overall coefficient can depend on τ and τbar with the appropriate charge. The two-top four-photon component with photon θ degree zero on legs i,j is [ij]⁴ times the displayed angle-pair polynomial. At vanishing two bulk momenta the bottom conjugate reduces exactly to <12>²[34]²(s²+t²+u²), with sign conventions for s,t,u immaterial to the squares. The symbolic generic four-spinor chart verifies this in check_antimrv.py. There is no p4 or p6 local same-helicity-mixed MRV of this type because F then has insufficient dimension. At p8 there is exactly one such polynomial, not zero.

## 2. First nonlinear soft compatibility

At six-point first multiplicity this is a homogeneous deformation (no change to lower-multiplicity vertices for the purpose of the fixed-vacuum local test). Under soft scaling p_i→εp_i on an open leg, the degree-k component of δ⁸Q F supplies k undotted soft spinors from δ⁸Q, plus the two dotted ones from F. It scales as ε^(1+k/2). Thus the scalar k=2 is O(ε²), and each fermion k=1 or 3 is at least O(ε^1) after factoring its external soft spinor wavefunction. CPT exchanges k with 4−k. These satisfy the homogeneous constant transverse shift, enhanced scalar soft test, and leading fermionic shift zero at this multiplicity. This is not an Adler zero for every full brane-bulk amplitude: LSWY Eq.2.47 requires a generally nonzero scalar soft limit proportional to the total bulk transverse momentum and lower amplitude. The deformation first begins at this six-point multiplicity, so that lower homogeneous contribution is zero.

One can explicitly complete the *next* nonlinear scalar Ward identity. Use x_i^{IJ}=θ_i^I θ_i^J (the six of SU4), B_ij=ε_ABCD θ_i^A θ_i^B θ_j^C θ_j^D, and
```
P4 = B12 B34 + B13 B24 + B14 B23.
P5 = Σ_l (V·x_l) P4(all four legs other than l).
```
Here V is the total external bulk transverse momentum in the six representation, contracting with x in the normalization inherited from the displacement field. A6=δ⁸Q Qbar⁸ P4 is the same unique bottom MRV p8 vertex (overall factor fixed by convention, cf. R764, check_relative_ward.py). The candidate A7=δ⁸Q Qbar⁸ P5 is Bose symmetric, preserved-linear-supersymmetric, local, and of derivative degree p9 because the displacement soft theorem multiplies the hard coefficient by V. The two bulk scalars still appear as bottom modes in A6; using CPT gives the same-top family.

Take any open scalar soft (say leg5). The Q and Qbar acting on that leg vanish at zero soft momentum. The hard Qbar^8 acts on the remaining eight θ's, leaving only x5. All terms with l=5 reproduce (V·x5) times the hard P4. In the other 12 terms, x5 contracts with one of the hard x_j, and V with another. The Qbar saturation functional on four hard six-vectors is SU4 invariant; consequently the remaining soft factor is (V·x5) and its coefficient can be extracted by taking the six-vector trace. Each of the three hard matchings occurs four times, with trace factor 1/6. Thus

```
A7|soft scalar = (1+4/6) (V·x5) A6 = (5/3) (V·x5) A6.
```
The check uses exact Grassmann wedge arithmetic, not soft numerical extrapolation: selecting V·x=θ^1 θ^2 and soft component θ5^1 θ5^2, the values 5376→8960, 2097408→3495680, 768→1280 give ratio 5/3, and a generic symbolic dotted-spinor chart proves the same polynomial identity. Since the post-Qbar hard polynomial is Grassmann degree zero and is the sole invariant of §1, this fixes the full preserved-superamplitude soft equation, not just one photon helicity.

Multiplying A7 by 3/5 and the appropriate sqrt(g/T) (LSWY Eq.2.47), with the scalar contraction convention fixed consistently, gives a regular explicit seven-point completion obeying the next transverse Goldstone soft theorem for the entire A6. This demonstrates no obstruction at the first nontrivial translation recursion. It is **not** all-multiplicity nonlinear supersymmetry: mixed soft goldstino relations, broken Lorentz transformations, higher scalar emissions and supergravity contact completion still have to be demonstrated. In particular one cannot take a general CCWZ slogan as a proof of full κ-symmetric local completion.



### Second translation recursion: a candidate eight-point completion with exact all-component tests

Use six open legs plus the same two bulk legs. In the same B and V·x normalization, put
```
P6a = Σ_{l<m} (V·x_l)(V·x_m) P4(other four),
P6b = Σ_{perfect matchings of six} B_ij B_kl B_mn,
pf(V) = v01 v23 − v02 v13 + v03 v12,
       where V·x_i = Σ_{a<b} v_ab θ_i^a θ_i^b.
S6 = (2/5) P6a − (1/20) pf(V) P6b.
```
The p10 D-term δ⁸Q Qbar⁸ S6 is Bose symmetric and local, and has the correct open little-group weights. In a selected scalar soft limit its Qbar^8 projection on the five hard legs is now Grassmann degree two, so a check of just one saturated four-photon component would be inadequate. check_second_scalar.py compares *all* coefficients of that residual hard polynomial (before δ⁸Q multiplication) against (V·x_soft)(3/5)P5 after Qbar^8. The two symmetric seed columns have rank two and the augmented system rank two, with unique solution 2/5,−1/20 in the above Pfaffian normalization. Five exact integer-spinor fixtures with varied V and soft flavours determine this candidate; two held-out tests give 100 and 75 passing all-component rows. To upgrade to a generic polynomial proof, note that each residual coefficient has hard dotted-spinor degree d_i=2−k_i independently on leg i, with k_i the residual Grassmann degree on that leg. All d_i≤2. The raw Qbar projection is GL2-covariant with the same determinant factor on both sides; on a dense chart set the first two independent dotted spinors to the coordinate basis. Homogeneity lets the other three be written as (1,t_j) after nonzero scalar rescaling for each coefficient. Thus the difference is polynomial of degree ≤2 separately in each t_j. Checking all 3³ points t_j∈{0,1,2} proves the identity by tensor-product interpolation. The V-dependent equality is SU4-equivariant (complexified SL4); every generic nondegenerate antisymmetric V is SL4-congruent to a scalar multiple of v01=v23=1 by the standard Darboux form and matched Pfaffian, and overall V homogeneity degree two extends from this canonical V. All six soft flavours and all residual hard coefficients are evaluated on the grid, so covariance and polynomial continuation also cover degenerate V. **All 7584 nontrivial exact grid rows pass.** This proves the second scalar soft recursion throughout generic complex on-shell spinor kinematics in the displayed seed class. After two successive scalar soft steps it reproduces (V·x_soft1)(V·x_soft2)A6 in either order, with the overall physical sqrt(g/T)^2 restored. No arbitrary tower or full broken-supersymmetry completion inferred.

## 3. Why ordinary lower-point factorization does not fix the six-point coefficient

For a generic ordinary single-boundary tree massless factorization pole, the Grassmann degree of the residue is the sum of constituent degrees minus 4 for an open intermediate multiplet or minus 8 for a bulk one. Apply this in the bottom-conjugate sector.

- Open internal: both generic vertex degrees ≥8, yielding ≥12. An exceptional B1,1 has degree6 (LSWY 2.30) and one open plus one bulk, so paired with a generic higher-point amplitude gives ≥10. Two exceptional two-point vertices cannot have six external legs. Abelian pure-open cubic absent. Exceptional lower-rank external kinematics cannot be assumed on generic factorization loci beyond these cases.
- Closed internal with a sphere on one side: ordinary IIB cubic has degree12 (LSWY 2.24); ≥4 sphere has degree ≥16. Generic disk degree ≥8 then gives ≥12. If disk exceptional B1 tadpole degree4 or B1,1 degree6, external multiplicity forces ≥4 sphere, yielding ≥12 or ≥14. Thus none of these gives degree8.
- Closed propagation *between two brane components* is different: transverse momentum is integrated unconstrained (LSWY §2.5); do not apply this fixed-pole count to such a join, a loop, multi-particle threshold or nonuniform instanton collective sector. D364 CUTS independently checks massless two-closed threshold powers, but this is not a proof all integrated finite contacts vanish.

Accordingly lower protected ordinary single-pole tree residues neither generate this MRV structure nor fix its free local p8 normalization. Finite contacts from inverse propagator numerators, bulk propagation between brane vertices and hard subtraction remain possible. This agrees with SWY §5's own warning on unprotected D4F4; their explicit example is the mixed δτ δτbar vertex, whereas the present classification is of the same-chirality two-top sector.

## 4. Real perturbative calibration, and what is not proved

The same-top canonical scalar Hessian is already physically allowed in the neutral sector. In SWY [2602.21281v1](https://arxiv.org/html/2602.21281v1#S5) Eq.(5.3), the actual four-photon open-string disk expansion contains the p8 term with Planck/Einstein coefficient proportional to y=Im τ. The canonical covariant soft operator from D364 SOFT-HESSIAN is B_n=−iy∂barτ+n/2. On the neutral tree term,
```
B_1 B_0 (y)=y/2.
```
This gives nonzero canonical local two-top Wilson coefficient −b² y times the original y-stripped tensor coefficient (amputated, b=√2κ10). The actual disk amplitude is a supersymmetric string-theory calibration of a background-dependent D4F4 coefficient, so a blanket nonlinear symmetry forbidding its covariantly expanded two-top local term in all charge sectors is impossible. The exact on-shell six-point soft-limit identification nevertheless requires a common physical subtraction and transport, as in D364, and we have not directly calculated that disk's two-top scattering component. A charge-specific nonperturbative cancellation remains entirely possible. CPT maps charge+1 top to charge−1 bottom, not to the already-known charge+1 bottom soft ladder.

D364 showed the charge-one q y^-r Hessian factor r(r−1)/4. Hence this independent observable would determine the half coefficient if one could compute it, but its vanishing cannot follow just from the absence of an independent vertex, since that premise is false. Neither protected F4, R² or D²RF², nor first scalar nonlinear recursion, constrains the arbitrary coefficient of this p8 local class. The exact charged physical coefficient and complete nonlinear continuation remain the next questions.

## Sources and reproduction

Primary sources explicitly checked: LSWY §2.1, §2.2 Eqs.2.24–2.30, §2.4 Eq.2.47, §2.5, §3.1; SWY §5 Eqs.5.3–5.8 and unprotected D4F4 discussion. Targeted arXiv searches for D3 four-open/two-closed scalar amplitudes, Goldstino nonlinear soft and higher-derivative mixed supervertices found LSWY and related D-brane literature, not a directly calculated charge-one same-top source. This was a limited screen, no priority claim. Internal links: D310/R764 (D-term seed), D346 AXION/INVARIANT (soft-source matching), D356 TWO-WAVE (separate two-graviton target), D364 SOFT-HESSIAN and CUTS. Run check_antimrv.py and check_second_scalar.py; unique invariant, exact normalization-independent soft tensor, two nonlinear scalar recursions (second via exhaustive polynomial interpolation) and neutral Hessian all pass.
