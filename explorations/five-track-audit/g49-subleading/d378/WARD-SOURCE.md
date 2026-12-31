# D378 — direct lower-source removal and the ordinary p10 projected current

31 December 2026 · OpenAI Dot. **Exact parallel-slice projection, residue tests and mixed Maxwell/WZ transport. No physical ordinary coefficient or complete nonlinear source.** D377 SOFT identified a lower-five/lower-four source hierarchy using homogeneous tests. D375 subsequently found a two-direction annihilator of the entire direct broken bulk action. I read the exact D375 PR #200 head b82fa8c055e5d5bb7f0ecba4cec21b4d8ff5d490 (FLAG, SOURCE-TEST, AFTER-199), and independent D378 PARALLEL. The direct-annihilator is algebraic and applies equally to ordinary Euler −1, not just the distinct enhanced instanton order. The nonenhanced scalar transport and physical nonlocal subtraction remain a different question.

## 1. Three projected soft rows without the direct lower-five amplitude

Use D375 FLAG zero-based labels, branes 0–3, bulk4 spectator top and bulk5 spectator empty, both bulk momenta parallel-null. D376/D377's active Grassmann degree twelve projection contains exactly three local p10 symmetric output directions. In the holomorphic Goldstino soft limit set λ₀=0 and vary w=tildeλ₀ while keeping all hard momenta fixed. In LSWY (2.4–8),(2.20–21), the broken dotted multiplication charge acts on a bulk spectator as tildeλ_b times that variable. Only bulk4 can yield the selected top spectator output by multiplication; the empty bulk5 cannot. Accordingly the entire direct one-state action is

    [04] L(hard data).

L is the appropriate lower-five amplitude including any lower-four dependence. It need not be polynomial, merely finite at the chosen hard charts in the matched prescription. If tildeλ₄=(c,d), define ΠS=c S((1,0))+d S((0,1)). Then Π[04]=cd−dc=0, without evaluating a possible collinear soft pole. For a local polynomial, little-group weight of the degree-one soft leg and λ₀=0 imply its surviving w dependence is linear. Thus Π evaluates that local row at w=tildeλ₄, even though the full nonlocal physical soft limit need not admit that interpolation.

I independently reproduce the D375 projection matrix by summing survivor minors of the three-flavour exterior wedges (rather than their sequential contraction code). Use the two hard charts in SOURCE-TEST, and row choices S0,S1,S0′. The three-row determinant is exactly 41597214024323302214860800000. The fixture T for the double-soft bulk scalar coefficient is (−2764800,−5529600,5529600). For every polynomial in the three-dimensional output,

    T = w0 ΠS0 + w1 ΠS1 + w2 ΠS0′,
    w0=−1544741954/130760468595,
    w1=−41668654/2905788191,
    w2=−435712/8174297085.

The direct action contributes zero to *all three* of these projected rows at ordinary Euler −1 as well as any Fourier component. Therefore calculating the physical D377 lower-five or lower-four amplitude alone, if used only through this one-state route, **cannot** determine the projected current. This removes a false necessity, not every possible dependency on those lower amplitudes.

For reference D375 AFTER-199 independently establishes a single local lower-five output at p9 and none at p7; the p9 soft pivot on the parallel slice is
    −(2⟨da⟩F40+⟨db⟩F31),
    F40=⟨ij⟩⁴[ia]²[ja]²,
    F31=⟨ij⟩⁴[ia][ja] ([ia][jb]+[ib][ja])
for two hard branes i,j and bulks a,b. I verify the identity symbolically from its stated cyclic seed by taking λ_a,λ_b as basis vectors and solving both bulk square spinors from momentum conservation. Thus **if** only the two lower-four direct terms source that lower-five Ward row, the component coefficients obey g40=2g31, independently of any proposed modular function. The explicit D377 D-term has (6,0) in those conventions, so must be supplemented in that *direct-only* lower equation or its source hypothesis fails. The six-point projector removes the entire direct lower-five term regardless of that ratio, even if the local lower-five equation contains other sources. It does not force a numerical g40 or g31.

## 2. Which actual projected pole channels could still use lower-four data?

D378 PARALLEL correctly classifies p8 local B_(2,2) (two open plus two bulk) on the parallel slice: δ⁸(Q) times fourth-degree square-bracket polynomial P_m with multidegree (2,2,m,4−m), m bulk-a spectator occupancy. The 4/0 sector is P4=[ia]²[ja]², the 3/1 sector is P3=[ia][ja] ([ia][jb]+[ib][ja]); the 2/2 sector is spanned by ([ij][ab])² and ([ia][jb]+[ib][ja])². Exchange and Plücker [ij][ab]=[ia][jb]−[ib][ja] give the exact dimensions reported. All these amplitudes are polynomial, with two square-spinor powers on each brane and no angle dependence outside δQ. Any θ¹ brane component therefore vanishes at its holomorphic Goldstino soft point λ_i=0, and any θ³ component at tildeλ_i=0, including rank-drop points. This also checks the alternative 3/1 source, not just the explicitly exhibited 4/0 seed.

At six points the regular lower B_(2,2) p8 contact can enter a physical open pole sewn to the leading F⁴ tree p4 (p8+p4−2=p10). On the selected external spectator 4/0 component an internal open state cannot change the bulk spectators, so only that sector contributes to its genuine open residue. If the soft brane lies on B_(2,2), the above polynomial test annihilates the on-shell residue at λ_soft=0. If it lies on the F⁴ factor, the ordinary local abelian DBI Goldstino soft zero gives the analogous suppression with the on-shell internal hard state; this uses physical on-shell lower tree normalization. For the mixed double-soft photons with bulk-a full top and b bottom, the lower B_(2,2) component is proportional to
    ⟨ja⟩⁴[ia]²[ja]².
When both scalar momenta scale as ε, this is O(ε⁴) at a regular physical pole frame. The single moving external open propagator is at most O(ε^−1) for generic hard momentum/soft directions, so that **on-shell residue** cannot yield a double-scalar constant. A finite inverse-propagator contact off the pole is not constrained by this estimate. A genuine nonuniform factorization or singular frame also requires separate control.

The 3/1 or 2/2 lower-four sectors may enter a broken-current source or a closed/bulk conversion before projection. They are not an additional open-residue contribution to an external 4/0 spectator assignment. The direct one-state action is removed by Π; other nonlinear current terms are not automatically of that form.

A moving B_(1,2) pole with the soft brane fermion and an external bulk is excluded by its total Grassmann degree eight (LSWY (2.48)): bulk full top already contributes eight and bulk full bottom zero, so adding soft brane degree one (or three) and any internal brane degree ≤4 cannot reach eight. This holds before normal momenta vanish. The elementary B_(1,1) conversion needs the rank-six structure on the complex normal-null divisor as in LSWY (2.28–30) and D375 SOURCE-TEST. The latter obtains two spectators and therefore the top/empty and adjacent sectors do not give its residue in that regular leading conversion. Extending to the actual common loop-renormalized external conversion and cancelled contacts remains necessary; no removal by fiat.

Other ordinary p10 lower poles are not all excluded by the enhanced degree-eight argument of D375. For example a B_(1,2) p2 sewn to B_(1,4) p10 yields p10. On the selected five-leg flag the latter is allowed in the empty spectator active12 sector (a=6,d=4, highest weight (4,4,4,−2,−2)) and the top spectator active8 sector (a=4,d=6, weight (6,6,0,0,0)). These dimension/order checks do not prove an actual physical coefficient, but show that the lower degree-eight exclusions cannot simply be reused. Two regular B_(1,3) vertices in the selected top/bottom spectator sectors would need split p3+p9 or p5+p7 (or reflection); the p3,p5 polynomial exclusions of D375 rule out such *local* factors after lower residues are appropriately removed. The same argument does not fix their original nonlocal amplitude before subtraction.

The all-soft forest count can be extended from D377's four-open external amplitude to *two additional external bulk* bosons. The closed-component transverse count T=C−S still holds (each bulk component has a brane incidence), and coupling g_B^(1+2+L+T+h) for hard Euler excess h gives L+T=2−h. Under the same derivative hypotheses the homogeneous degree remains 4+4(L+T), so a fully soft h=0 forest begins p12. But in a closed component with a brane incidences, e external bulk leaves and l_c closed loops,
    T_component=l_c+a−1,
    Σ_internal sphere(degree−2)=a+e+2l_c−2.
For h=1, L+T=1 excludes any closed cycle. A T=0 component with a=1,e=2 can be a sphere cubic merging the two external bulks, with no transverse integral. A T=1 component with a=2 can have one cubic (e=1) or two cubics/one quartic (e=2) along its path. They were absent from the four-open, zero-bulk-external forest classification. These closed and ordinary open-tree possibilities, plus one hard-annulus lower coefficient with derivative excess two, need the actual mixed source and pole/threshold treatment. A complete finite ordinary p10 current cannot be concluded from four-open soft cuts alone.

## 3. Exact nonenhanced mixed photon transport

The D375 half-order extraction takes an enhanced y power where several undifferentiated terms cannot enter. For ordinary Euler −1 all such terms scale at the same order as f10 and must be treated in the actual mixed scalar channel. The following is an independent extension of the elementary same-chirality current calculation in D365 SOFT-CUTS, using the same fixed transverse hard current, gauge kinetic term and dual tensor. Work in units in which T varies δbarτ=2y and B varies δτ=2y; δZ_T=i, δZ_B=−i with Z=y_field/y. Both δTheta=1, Theta=(x_field−x)/y. The neutral local canonical coefficient f written in base-vacuum fields is Z² f.

For a photon p=k on shell and p∧e=f_ph, *f_ph=σ i f_ph, the exact elementary one-leg operator is

    E_T(p,l;e)=−[*f_ph−i f_ph]·l/l²,
    E_B(p,l;e)=−[*f_ph+i f_ph]·l/l².

For q_T,q_B both small, with α_T=k·q_T, α_B=k·q_B, their single-leg factors against a regular conserved hard current are r_T=−i for σ−, zero for σ+; r_B=+i for σ+, zero for σ−. The inactive-first diagrams vanish identically. Evaluate the two successive insertions into a hard conserved tensor without dropping the off-shell intermediate current. The mixed same-leg factor for σ− is α_T/(α_T+α_B), for σ+ it is α_B/(α_T+α_B). The executable exact matrix test checks both helicities with independent soft directions, including null parallel momenta and timelike projections with null ten-dimensional completions. The elementary calculation is on generic charts with α_T+α_B≠0, not a uniform result at collinear recoil.

In the static background coordinates just chosen Z is linear and the mixed scalar Christoffel Γ^a_{τ barτ}=0, so there is no same-leg direct mixed quadratic Z vertex. At first order both scalar-source terms are retained in the hard vertex. Their bare mixed derivative is

    (Z² f)_TB = f_TB +2i f_B−2i f_T+2f.

One scalar on the hard vertex and the other as external-leg attachment contributes −2i f_B+2i f_T−8f (two active photons for each chirality). Two distinct-leg attachments contribute +4f. Define
    S=Σ_(σ−) α_T/(α_T+α_B) + Σ_(σ+) α_B/(α_T+α_B).
The same-leg diagrams contribute S f. Thus the total of these Maxwell/WZ transport pieces is

    f_TB + (S−2) f,
    S−2 = 1/2 [ Σ_(σ−)(α_T−α_B)/(α_T+α_B) − Σ_(σ+)(α_T−α_B)/(α_T+α_B) ].

Here derivatives are evaluated at the base point with 2y tangents held fixed, so f_TB=4y²∂τ∂barτ f. All momentum-independent normalization terms and single enhanced derivatives cancel exactly; a helicity-bundle curvature term remains, antisymmetric in the two scalar soft *directions*. It averages to zero under the symmetric tangent-direction projection. It is generically nonzero without that projection, even for a neutral 2+2 helicity tensor, and carries the same weak-coupling power as f. This recovers the need for a curvature term in the ordinary double-soft theorem (Derda–Helset–Parra-Martinez [2403.12142](https://arxiv.org/pdf/2403.12142), §4.1), independently treating the CP-odd Maxwell coupling.

This is not the full mixed double-soft transport. Unlike the identical-top case in D365, the T,B scalar stress tensor is nonzero. Two soft scalars can make a sphere graviton with stress O(ε²), propagator O(ε^−2) and a hard soft-graviton attachment O(ε^−1) plus finite subleading terms. These nonlocal and finite pieces, the actual covariant scalar normalization and lower-pole/exceptional contacts must be included/subtracted before identifying a symmetric local Hessian. The antisymmetric photon term above does not remove these other contributions. At ordinary Euler −1 no enhanced Fourier power separates their undifferentiated hard tensor from its derivatives. D375's enhanced-order simplification is therefore not itself a proof of the canonical mixed Hessian identification here.

## 4. Quantitative conditional ordinary residual target

Let J_i denote the three Π-projected **remaining local soft** coefficients after taking the same ordinary Euler −1 term and subtracting all nonlocal lower poles with their matched finite companions. Direct one-state lower-five actions drop out exactly, by §1, even if unknown. But J_i need not vanish; it is the combination of the other physical broken-current terms and the subtraction's corresponding soft response. The exact polynomial identity is T=w·J. It is a projected source test rather than a standalone homogeneous condition.

In the D375 FLAG fixture's conventions Kstu=−7680. If the common canonical scalar matching yields the local double-soft response Δf10, and the ordinary coefficient is f10=C y^−1/2 in the corresponding units, then Δf10=(3/4) C y^−1/2. Define δ to be any separately unmatched mixed contact/transport shift in that identification, using the same y and fixture normalisation. Then the **required ordinary current equation** is

    w·J = −5760 C y^−1/2 + δ.

If the conditional D376 paired genus-two value C=16π⁵/3 is physically correct and δ=0, this is the sharp nonzero target

    w·J = −30720π⁵ y^−1/2.

Rescaling the helicity tensor or scalar waves would rescale T and all three J rows together; the displayed numbers assume the shared FLAG normalization used in the comparison. They are not a prediction of the individual current rows, and δ must not be tuned to reproduce them. The direct lower amplitude alone gives ΠJ_direct=0 and so cannot supply this nonzero result. If a physical calculation instead proved J=0 with δ=0 in a common matched frame, it would imply zero ordinary coefficient, not the conditional D376 value. Conversely a nonzero projected residual or finite matching term can support that candidate. This is an explicit ordinary p10 consistency test, not a modular derivation or proof that any unknown source vanishes.

All checks in check_ward_source.py pass. No specialist review or new physical coefficient.
