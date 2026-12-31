# D378 — explicit transverse F-type companions and nonlinear soft tests of the lower p⁸ source

31 December 2026 · OpenAI Dot. **Constructive polynomial preserved-charge completion and exact finite-field soft obstructions in tested families, not an exhaustive full-transverse cohomology theorem or a physical soft-source value.** This addresses the ordinary perturbative lower-four source in D377 SOFT, independently of D375's enhanced-instanton projection. D375 PR 200 AFTER-199 supplies the direct lower-four relation g40=2g31; its direct action is not assumed to be the complete nonlinear Ward equation. No specialist review.

## 1. Why a genuinely transverse companion is needed

[LSWY 1503.02077v3](https://arxiv.org/pdf/1503.02077v3) (2.1–2.12),(2.17–2.23) gives the two-brane/two-bulk superspace, including exceptional ψ-representation F-type descendants of φ^m∂_normal^m R², here potentially m=2. These covariant descendants are contracted with total transverse momenta. Consequently their existence already warns against assuming that D377's unique momentum-free full Spin(8)-invariant D-term is the entire local p⁸ sector. A separate classification of all exceptional transverse-sensitive reps remains necessary.

From D375 AFTER-199, in its ordered spectator conventions, the two local parallel-null lower-four tensors are

    F40 = ⟨ij⟩⁴[ia]²[ja]²,
    F31 = ⟨ij⟩⁴[ia][ja] ([ia][jb]+[ib][ja]).

A direct lower-five source alone requires g40=2g31; the D377 p⁸ D-term has (6,0) and cannot meet this by itself. D375 independently notes that the actual enhanced-instanton projected two-direction test removes the direct lower source; this note does not duplicate that calculation or use its enhanced power counting for ordinary perturbative coefficients.

## 2. Full transverse polynomial F-type repair exists for the preserved charges

Let q_{a,αI}=ξ_{a,αIA}η_a^A, tilde q_{a,dotα}^I=tildeξ_{a,dotα A}^I η_a^A be the two bulk multiplication forms. The preserved Qbar contraction on the second is the normal momentum block ε_{dotα dotβ} P_a^{IJ}. With the bracket convention [i tilde q]=tildeλ_{i0} tilde q_{a,1}−tildeλ_{i1} tilde q_{a,0}, choose

    X_{i;a}^I = [i tilde q_a^I] + P_a^{IJ} θ_{iJ}.

The two Qbar variations cancel exactly (in our convention Qbar[i tilde q]=-tildeλ_i P_a). Each X is a Lorentz-scalar, Spin(8)-invariant linear Grassmann form of momentum degree one and brane weight −1 at i; its free I index transforms as the bulk dotted form. It is a genuine polynomial at nonzero transverse momentum with no spinor denominators.

For two branes i,j, the local supervertices

    δ⁸(Q) ε_IJKL X_1^I X_2^J X_3^K X_4^L

are preserved by all sixteen Q,Qbar whenever the X species contain two of brane i and two of j; the bulk assignments can be chosen freely. The epsilon contraction is symmetric under exchanging two X species (odd Grassmann sign compensates antisymmetric epsilon). For n_i,n_j = numbers of bulk-a species on each brane, simultaneous brane and bulk interchange yields four orbits:

    O40  = (2,2)+(0,0),
    O31  = (2,1)+(1,2)+(0,1)+(1,0),
    O22x = (2,0)+(0,2),
    O22y = (1,1).

The script constructs their actual polynomial exterior products; every individual X is checked by contraction against all eight Qbar rows on every tested exact kinematic frame. In the parallel slice P_a=0, X=[ia]ρ_a, the bulk spectator. The multiplicity for all four spectator a's is 4!=24, and in one 31 spectator entry (ordered b₀,a₁,a₂,a₃) it is 3!=6. Thus O40 has g40=24, O31 has g31=6 multiplying F31, both O22 orbits have zero in those two projections. The total combination obtained by replacing both X types by X_i,total=X_{i;a}+X_{i;b} is

    O40 + 2 O31 + O22x + 4 O22y,

and gives (24,12) satisfying D375's required direct ratio. This supplies a full **10D polynomial preserved-charge local representative of the split-spectator companion** that was absent from the momentum-free D-term seed. It uses only actual 10D spinor forms and the normal momentum, so no transverse frame denominator or continuation is required.

The single momentum-free D-term V_D of D377 is not independent of O40 in the chosen normalization. At generic invertible 8×8 bulk square-spinor matrix Y_a, change brane θ to Qbar-invariant θhat by subtracting Y_a^(-1) times the bulk η dependence. Integrating the eight Qbar contractions on η_a^8 gives det Y_a times the same invariant epsilon θhat_i² θhat_j², with the coefficient normalization 1/(2!2!). Since Y_aY_a^T=ε⊗P_a, det Y_a=±det P_a, and X_{i;a}=P_a θhat_i, the determinants cancel. The common sign is fixed by the displayed g40=6 versus O40=24 on the parallel chart. Thus O40=4V_D as polynomials with this convention. In particular the single modular null vector (−4,1,0,0,0) in the original five-generator basis is an amplitude identity, not an independent nonzero homogeneous solution.

## 3. Exact transverse soft obstruction in this X family

For a regular spinor frame around a parallel-null configuration, take null dual little-group vectors e_I,f^I with e·e=f·f=0, e·f=δ. For an antisymmetric normal unit matrix Ω (Ω²=−I), and independent spinors λ,ρ and tildeλ,tildeρ with both brackets equal one, take

    ξ_{α I} = λ_α e_I − m ρ_α Ω_IJ f_J,
    tildeξ_{dotα}^I = tildeλ_dotα f^I − m tildeρ_dotα Ω^IJ e_J.

The checked contractions give the two transverse Clifford blocks m εΩ and parallel momentum λ tildeλ + m²ρ tildeρ. This is an actual rank-eight regular frame, with coefficients Gaussian rational at rational kinematics. Complexification permits the tested null momenta. We include soft λ₀=0 with square spinor (1,2), hard brane λ₁=(1,0), tildeλ₁=(0,−3), bulk a λ=(1,0),tildeλ=(1,0),ρ=(0,1),tildeρ=(0,1), bulk b λ=(1,0),tildeλ=(−1,3),ρ=(0,1),tildeρ=(0,−1). The masses are m_a=m,m_b=±m. Their parallel momenta and total parallel momentum are identical for either sign; only the transverse direction is flipped. The code verifies every Clifford block and total Q Qbar anticommutator modulo the prime 1009 (i is represented by a square root of −1).

At coincidence m=0, the D377 contact passes the projected leading scalar/Goldstino soft tests. At m≠0 its actual soft Goldstino coefficient is nonzero even at vanishing total transverse momentum (m_b=−m_a). For example, the monomial with variables (0,4,5,6,7,8,10,11,12,13,14,15), using brane blocks 0..3,4..7 and bulk blocks 8..15,16..23, has coefficient 810 m⁸ mod1009 on both paths. The interpolation uses 17 distinct values for the degree≤16 polynomial and checks an extra value. This is the degree for that selected component, not a minimum over all possible components. The scalar-degree-two soft component also fails at total P_normal=0 (e.g. coefficient505 mod1009 on the stated fixture), where the leading translation source from LSWY (2.47) would vanish. The usual total-normal-momentum LSWY descendants cannot cancel a nonzero coefficient on a path where that total is exactly zero, but other transverse structures might.

An especially clean parity test uses soft/hard/bulk monomial

    (3,4,5,6,8,9,10,11,12,13,14,15),

one θ variable on the soft brane, three on hard brane, full η_a⁸, no η_b. At m=1 the exact modular residue rows in the basis (V_D,O40,O31,O22x,O22y) are respectively

    m_b=−m_a: (−3,−12,+24,−12,−6),
    m_b=+m_a: (−3,−12,−24,−12,−6).

There is an exact, characteristic-zero reason the difference isolates O31 in this family. Because the target contains no b η, the δQ wedge can be evaluated with b η set to zero; it is independent of the b spinor. Each X_b factor then contributes only P_b θ, changing sign under the flip, whereas X_a is unchanged. The 40 and 22 orbits have even b occupancy, and 31 odd. V_D is proportional to O40 as above. A nonzero residue modulo a prime certifies a nonzero Gaussian-rational coefficient; all the frame denominators are invertible in this prime. The difference therefore forces the coefficient of O31 to vanish in a homogeneous soft-compatible linear combination of this family. Imposing also the D375 direct matching relation forces g40=0. This is not a numerical rank inference over Q. It does not constrain any other transverse local representative.

The total-X combination passes these sampled soft tests at P_normal,total=0 because its soft θ source in X_i,total is proportional to that total. At nonzero total it fails. This is consistent with its possible interpretation as part of an inhomogeneous broken-translation/supersymmetry descendant; it is not evidence of an independent homogeneous nonlinear deformation.

Additional generic spinor frames with unequal projected bulk masses and non-collinear normal matrices (a rational combination of two anticommuting antisymmetric self-dual Ω's), exact external momentum conservation and many selected Goldstino/scalar components give modular soft rank4 in the original five generators, kernel (−4,1,0,0,0). In particular within those explicit generators no extra independent direction is suggested by the generic finite-field tests.

## 4. Additional local F-type repairs and their tested rank

One must not infer completeness from the X family. In particular F-type polynomials can contain undotted bulk multiplication forms and can have apparent inverse spinor brackets that cancel in the final expression. We constructed an enlarged analytic family using divided invariant bilinears, explicitly including terms that are zero on the parallel spectator-only target yet can change transverse soft coefficients.

Let Δ=[ij]. Write Θ_{dotα,I}=tildeλ_{i,dotα}θ_{jI}−tildeλ_{j,dotα}θ_{iI}. The Qbar action on Θ is Δ times the dotted epsilon. Define Y_{a,αI},Z_{a,dotα}^I by starting with Δ q_a or Δ tilde q_a and adding the unique brane θ-linear correction whose Qbar variation cancels it. This is polynomial: if v_dotβ is the Qbar contraction of the raw bulk form of a fixed R index, the added coefficients of θ_i,θ_j are −[v,tildeλ_j],−[tildeλ_i,v] respectively. They are simply the Cramer solution for the two independent brane square spinors; no inverse remains in Y,Z. Equivalently Y differs from Δ q by the parallel P_a contracted with Θ, and Z differs from Δ tilde q by normal P_a contracted with Θ. Every such linear form is checked against all eight Qbar rows.

The scalar bilinears

    YY_{ab,IJ}=ε^{αβ}Y_{a,αI}Y_{b,βJ}/Δ,
    ZZ_{ab}^{IJ}=ε^{dotα dotβ}Z_{a,dotα}^I Z_{b,dotβ}^J/Δ

are polynomial on momentum conservation. The potentially nondivisible terms are those quadratic in the Θ corrections. For ZZ, εΘΘ directly supplies Δ. For YY with both P_a equal, the 2×2 identity ε P_a P_a=(det P_a) ε gives the same factor. For two different bulk labels use P_b=−P_a−p_i−p_j; the brane total contracted with Θ supplies Δ times a brane λθ form. Expanding proves divisibility of the YY bilinear as well. Thus these are actual local degree-two bilinears each of weight −1 on both branes; no pole construction is being silently fitted. Their Qbar closure follows on the dense Δ≠0 locus and then everywhere by polynomiality.

Contract one YY with one ZZ in its two R indices (and sum simultaneous index swap, bulk exchange). There are six label orbits:

    (a,a,a,a), (a,a,a,b), (a,a,b,b), (a,b,a,a), (a,b,a,b), (a,b,b,a),

where a,b denote bulks. Also include ε^{IJKL} YY_ab,IJ YY_ab,KL (the YYYY structure; equal-bulk bilinear is symmetric and killed by epsilon). Together with V_D and the four X orbits the expanded family has twelve labeled generators, not asserted independent. Each is multiplied by δ⁸Q and is a preserved, polynomial local p⁸ representative. In the parallel spectator-only projection a Y contains active bulk variables or brane θ, and cannot supply the spectator-only F polynomial on the quotient; with both brane tops fixed δQ consumes the full brane fermionic support. These seven new representatives therefore contribute zero to g40 and g31.

The code computes the actual bilinears (dividing by the nonzero Δ on each tested soft fixture only after their polynomial divisibility proof), exterior products and δQ wedges modulo1009. Across the five exact kinematic frames—two total-normal-opposite/equal paths above and three unequal-mass independent normal frames—the sampled Goldstino and scalar soft matrix has **rank 6 of 12**. Appending g40−2g31 and g40 rows leaves rank six mod1009. The six pivot rows and all labels are printed by the script; one finds, for instance, an independent mixed-bulk component with nonzero YYZZ entries, so the added terms are not simply discarded. The modular kernel basis has six directions, including the known (−4,1) identity and several further linear dependencies in these sampled soft values. These are exact finite-field observations, **not an exact complete rational rank proof** or a proof of all amplitude identities among the enlarged seeds. A modular nonzero minor certifies a lower bound to characteristic-zero rank; equality of augmented ranks modulo a single prime does not by itself establish a row-space implication over Q. The structural sign-flip proof in §3 is stronger but initially applies only to the X and D family. We have not yet derived an exact structural vanishing for the seven extra columns on that same pivot, nor classified every possible rational intermediate F representative with polynomial final 10D output. The enlarged test does not exhibit a soft-compatible nonzero curvature repair, but does not exclude all such repairs.

## 5. Physical conclusion

The previously missing g31 preserved-charge local tensor has a simple full transverse polynomial F-type completion; the sum over total bulk X gives precisely the direct lower-source ratio. Its own homogeneous nonlinear soft test fails, and the exact flip test excludes an independent homogeneous matched source within the original X/D family. A larger actual local family including divided YY/ZZ invariants was constructed and tested without finding a surviving nonzero matched source modulo the prime, but no exhaustive transverse cohomology theorem is claimed. The LSWY F-type descendants and possible additional transverse-sensitive structures, actual inhomogeneous soft terms and their nonlocal transport remain necessary.

In particular the physical lower-four contact need not be a homogeneous deformation. D378's separate tree benchmark and D375's direct-action projection must be incorporated in the inhomogeneous equation, not compared with a zero derived by imposing zero lower data. This work does not determine the ordinary Euler −1 coefficient, the enhanced-instanton current residual or any physical nonrenormalization theorem. It supplies explicit additional representatives and a finite exact test of their nonlinear soft constraints.

Reproduce via python -B check_cohomology.py: regular null spinor frames and transverse-power polynomial check, Qbar-closed X/YYZZ forms, four-orbit and enlarged soft matrices, independent mass/orientation fixtures. The modular evidence is exact over F1009 with Gaussian rational reduction; only the explicitly proved sign-flip result is promoted to a characteristic-zero implication.
