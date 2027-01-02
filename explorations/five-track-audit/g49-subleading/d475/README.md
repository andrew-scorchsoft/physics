# D475 — the source-free odd scalar half-order sector and its exact extended deformation quotient

2 January 2027 · native OpenAI Dot. This is a finite representation and Grassmann-saturation calculation in the rank-one SWY retained model. It is not a computation of the corresponding physical string vertex coefficients, the complete marked amplitude or the quantum collective-coordinate equivalence.

## 1. Which normal scalar monomials actually survive representation selection?

Use SWY [2602.21281v1](https://arxiv.org/html/2602.21281v1) (2.26), Table 1 and (A.4–9): χ is a 6 of Spin(6), a singlet of dotted SU(2); W and barW are dotted doublets, Spin(6) singlets, opposite CP phase charges; λ is (2,bar4), neutral, and μ,barμ are both Spin(6) 4 and dotted singlets with opposite CP phase charges. Work with the single rank-one commuting complex W doublet, the six real normal χ, and the eight λ plus eight mixed μ odd variables. The chiral θ are already extracted in the unmarked leading model and are excluded from this source-free class (SWY (2.21–22)). We examine even, homogeneous raw disk degree-six terms after normalized auxiliary completion, assigning weights 1 to χ,W and 3/2 to λ,μ. At C_D∼ε^-4 these are relative ε². Source-free annulus degree-two polynomial corrections have no fermions; the two even rows h,u were already included in D471. Higher nonpolynomial fields, raw exceptional variables before completion, external sources and independent ghost/antifield variables are not classified by this finite argument.

For compact group representations complexify the polynomial variables, with the real W slice imposed only when taking saturated moments. A pair of like bosonic doublets is symmetric; a pair of opposite phase charge spans 1⊕3. One bosonic doublet of one charge and two of the other spans 2⊕4, with one copy of 2. The independent normal χ powers are Sym^d 6. For d=1,2,3 these are 6, 1⊕20', and 6⊕50 (traces plus harmonic tensors). For λ use the skew Cauchy identity for exterior powers of the tensor product of the doublet and bar4:

    ∧²(2⊗bar4) = (3,6) ⊕ (1,bar10);
    ∧⁴(2⊗bar4) = (5,1) ⊕ (3,15) ⊕ (1,20').

For clarity the partitions for the second line are (4),(3,1),(2,2) on the doublet side and their transposes (1,1,1,1),(2,1,1),(2,2) on the bar4 side. These are the only partitions of 4 with at most two rows and four columns. Dimensions sum to 5+45+20=70=C(8,4). The first line has dimensions 18+10=28. Standard representation identities, not a priority claim.

Classify the even degree-six monomials by total fermion count (0,2,4). Zero fermions are the D471 h³,h²u,hu²,u³, with h³ excluded for the flat source-free W=0 disk line. For two fermions the bosonic degree is 3:

* λ²χ³: dotted singlet requires bar10 from λ², while Sym³6 has only 6,50. **No scalar invariant.**
* λ² with one χ and WbarW: the unique (3,6) λ² contracts χ6 and the dotted triplet WbarW, giving one invariant. Other p,d choices either violate phase or cannot yield a dotted singlet.
* λμ or λbarμ: one doublet and bar4×4=1⊕15. CP requires an opposite W partner. With one W and χ², only the Spin(6) singlet contracts; with three W (opposite pair plus compensating W), only the unique doublet component contracts. One invariant for each of these two degree choices and each CP complementary orientation. They are h or u times the existing mixed Yukawa contractions, no independent χ²-15 tensor because Sym²6 contains no 15.
* μ², μbarμ, barμ²: these carry no dotted index. For opposite CP charges and d=3,p=0 or d=1,p=2 (WbarW singlet), the antisymmetric Spin(6) 6 component can contract the χ vector/trace, one invariant each. Equal phase charge requires two opposite W of the same charge, whose symmetric dotted triplet cannot contract a μ-only singlet. These rows have no λ and vanish after leading odd saturation. This conclusion is about a single insertion in the leading Berezin integral, not about their bare vertices.

For four fermions, no extra bosonic field is allowed:

* λ⁴: no (1,1) in the decomposition above. **No scalar invariant.**
* λ³μ or λμ³: cannot have CP neutrality with an odd number of mixed fields and no W.
* λ²μbarμ: dotted singlet λ² is bar10, and the symmetric Spin(6) 10 of one μ and one barμ contracts it, uniquely. Equal phase mixed pair is excluded.
* μ²barμ²: each same-species pair is ∧²4=6, so one singlet exists, but this insertion vanishes by saturation; other CP assignments forbidden.

Pure mixed insertions without λ indeed integrate to zero: the eight λ require eight leading λμW Yukawa factors, already using all eight μ, or equivalently the μμ block of the normalized covariance below is identically zero.

The potentially logarithmic m=0 candidate powers h²/u and h/u² of D471's power-counting caveat would require λ²χ³ or λ⁴ respectively, and both scalar invariants are excluded. The only extra allowed inverse scalar power is **1/u** from λ²μbarμ. This is a representation exclusion for bare scalar polynomial terms in this stated class, not an assertion about tensor-marked sources or their pure odd corrections, and no additional preserved supersymmetry has been assumed. In particular the nonzero scalar invariant may still be forbidden or canceled by the actual fermionic Ward identities; representation selection cannot settle its string coefficient.

## 2. Exact rank-one Berezin calculation

Set h=χ·χ, u=bar w w>0. For the coefficient tensors V4 and the nilpotent map below choose the dotted invariant ε^{12}=+1; this is the opposite sign from the literal dotted epsilon in SWY A.4, not a claim to alter their convention. Changing this overall invariant sign changes the representative coefficient and map parameter accordingly; the actual SWY Yukawa and normal Σ matrices are unchanged. Use upper W columns w=(s,0),barw=(0,s) in one SU(2)/phase frame, s=√u>0. More generally barw=(-conjugate(w²),conjugate(w¹)), so det[w,barw]=u on the real body. Let L_A,R_A be the two λ components, q^A=barμ^A,p^A=μ^A, in that variable order. SWY (2.26) odd exponent is exactly

    i s (L_A q^A+R_A p^A) + 2i χ_a q^A Σ^a_AB p^B

in the displayed frame (odd factors have been reordered from the SWY expression). More generally replace is I8 by A=i[w,barw]⊗I4. Set B_{q_A p_B}=2i χ_a Σ^a_AB and extend antisymmetrically. The full 16-variable skew matrix is M=[[0,A],[-A^T,B]]. It has leading coefficient ±det A=u⁴, with the sign + in the stated fixture top orientation. Normalizing by this coefficient removes common Berezin conventions. Its inverse and contraction are

    M^-1=[[A^-T B A^-1,-A^-T],[A^-1,0]],
    <ξ_i ξ_j>=−(M^-1)_ij.

The minus sign follows already for two Grassmann variables with weight exp(a ξ1ξ2), where <ξ1ξ2>=1/a. In the chosen frame

    <L_A q^B>=<R_A p^B>=−i δ_A^B/s,
    <L_A R_B>=2i χ_a Σ^a_AB/u,
    <any mixed-mixed>=0.

Use the actual SWY A.6–9 matrices: η^a_ij=barη^a_ij=ε_aij (i,j,a=1,2,3); η^a_4j=−barη^a_4j=δ_aj; extend antisymmetrically; Σ=(η^a,i barη^a), barΣ=(−η^a,i barη^a). These obey Σ^a barΣ^b+Σ^b barΣ^a=2δ_ab, and A.8 with the four-index orientation fixed by those matrices (ε_1234=−1 with the explicitly ordered indices and three-index ε_123=+1). In particular Σ^a_AB barΣ^{b AB}=-4δ_ab. All results below give explicit polynomials and normalized phases; a different consistent convention may redefine the coefficient of each bare invariant, not the existence of its radial row.

Writing the two Yukawa invariants as Yq=q^A w^a λ_aA and Yp=p^A barw^a λ_aA, their expectations are each +4i (h or u factors simply multiply). For the unique two-λ scalar choose

    V2=χ_a barΣ^{a AB}(w^a' barw^b'+barw^a' w^b')λ_a'A λ_b'B.

Here a,b in χ/Σ are normal-vector indices and the primed indices are dotted. At the chosen frame this is 2u χ_a barΣ^{a AB} L_A R_B. Its exact normalized expectation is −16 i h. Define the unique surviving four-fermion scalar by

    V4=ε^{ab} λ_aA λ_bB p^A q^B
      = (L_A R_B +L_B R_A) p^A q^B.

Since the mixed-mixed covariance vanishes, Wick's only surviving contraction pairs each λ with a mixed field. The first term contributes −4/u (only matched A=B); the second contributes −16/u (independent A,B). Hence

    <V4> = −20/u.

An independent hostile reader rederived the representation census, literal normal eta orientation, Wick and polynomial variation signs, small-u boundary and extended kernel; the finite fixture was independently rerun. The independent exact fixture builds the actual six pairs of SWY matrices and verifies Clifford/Fierz identities, expands the quadratic Grassmann exponential as the product of (1+M_ij ξ_i ξ_j) over each ordered pair with integer Gaussian arithmetic, and compares every two/four-row coefficient with an independently inverted covariance in three frames, including a genuinely complex w and all six χ coordinates. All 5,820 coefficients and invariant tests pass. The separate exact polynomial variation test verifies δY=−2V4 and the normalized δu=8. This checks the saturated value, not the coefficient of V4 in the actual SFT action. The same determinant shows why the pure mixed insertions have zero saturation.

## 3. A polynomial odd-mixed field map removes the extra scalar direction

The D471 pure even reparametrization quotient extends by one new direction, not by one extra integrated obstruction. In the raw weighted variables consider the infinitesimal complexified supercoordinate shift (one common choice of phases)

    δw^a=i ε^{ab} λ_bA μ^A,
    δbarw^a=−i ε^{ab} λ_bA barμ^A,

with all other physical fields fixed for this algebraic test. Each component is even nilpotent, transforms as the indicated CP charged doublet, and has weighted degree 3, exactly two higher than w. These formulas are written for the scaled SWY finite variables after factoring the common relative ε² from the raw transformation. Any fixed nonzero rescaling between those raw coefficients and the scaled SWY convention is absorbed in the coordinate parameter; ε power and equivariance are unchanged. It is polynomial in the *unsaturated* variables and contains no inverse light mass. In the stated frames the normalized saturated expectation of its two components is 4w/u and 4barw/u. This follows directly from the λmixed covariance, and is verified at general complex w by the exact fixture. In particular the induced inverse-u reduced radial vector is not itself a singular original field map.

At coefficient level one can use the complexification of the real w coordinates: w/barw are linear combinations of four real variables on the real body, with complex nilpotent corrections to them. The resulting formal integration-by-parts is a complex linear combination of ordinary real derivatives. Its body remains the same real slice. No claim is made that this precise phase choice is the actual SFT reality-preserving canonical transformation; one would need the full physical reality, antifield and density conventions to identify it. Here the odd variables are independent Berezin generators with the actual leading SWY quadratic action. A finite polynomial even nilpotent vector is legitimate for the displayed regulated coefficient identities, not an unrestricted physical contour deformation.

Normalize this new direction by dividing the displayed map by four, and give its parameter the name E. After integrating the leading odd variables it acts as V_w=E w/u on the real body (and compatible conjugate). The derivative of the whole density including the mark is its divergence; the original coefficient is an exact finite Grassmann polynomial divergence. This is also visible directly: before the division by four, substituting δw,δbarw into the Yukawa exponent gives −2V4 (reorder the odd factors), whose saturated value is +40/u, while the even h u+c u² exponent changes by −8h−16cu and the mark u^m adds +8m/u. The full normalized divergence divided by four is exactly

    div((w/u)rho_m)/rho_m=(10+2m)/u−2h−4cu.

Here rho_m=u^(4+m)exp(−hu−c u²) as in D471. Direct real divergence in four dimensions gives 2/u, logarithmic saturation/mark adds (8+2m)/u, and even exponent supplies the remaining two terms. The same formula follows by integrating any finite regulator for the original odd-polynomial transformation; μ/λ body does not introduce a bosonic boundary.

At small u after χ integration the marginal measure is u^(m+2)e^-cu²du, and the radial u-velocity is 2E. Its small-u boundary is O(u^(m+2))→0 for all m≥0. The moment 1/u is integrable. Large u is quartically suppressed, and this vector has no χ component. Thus no hidden surface term produces the scalar quotient extension.

The complete restricted source-free saturated scalar jet from sections 1–2 and the pure even annulus/density terms now has six rows (h,u,h²u,hu²,u³,1/u). Let t be the last log-density coefficient. The four D471 cubic radial coordinate divergences plus the new normalized E divergence have rank five (the old rank-four minor times the new pivot 10+2m). Their image is exactly the kernel of

    I_m^odd = [6c/(m+2)]d_h+d_u+[24c/(m+2)]s1
              +3s2+[(m+4)/(2c)]s3+[2c/(m+2)]t.

Indeed the extra coefficient divided by <u> is E_m[1/u]/E_m[u]=2c/(m+2); the new divergence lies in the kernel by direct substitution. Explicit reduction takes E=t/(10+2m), subtracts its h,u,1/u vector and applies the D471 inverse. This gives a finite integrated invariant and necessary/sufficient removal by these transformations in the restricted saturated algebra. It does not show that actual canonical source-free SFT deformations are removably represented by these particular maps without their true Jacobians and companions.

The common map check across radial marks also extends: same E forces t(m)−t(0)=2mE, along with D471 d_h(m)−d_h(0)=2mC, d_u(m)−d_u(0)=2mD. The action rows are common. A mark-independent scalar density correction still gives I_m^odd=A0/(m+2)+B0+C0(m+4), now A0=6c d_h+24c s1+2c t. Three distinct radial marks fix those combinations; a fourth checks the restricted class. For m=4 the new row adds (c/3)t to I_4. Neither D470's even row nor D468's hypothetical gauge density determines t or any marked independent terms, so their two-row diagnostic remains conditional.

**Residual:** the actual source-free string coefficients (including the allowed four-fermion row, any Ward exclusions, quantum density and gauge normalization) are not calculated. The physical source marks can carry independently λ/μ, θ, external momentum/polarization or extra angular structures, and arbitrary nonpolynomial remainders are outside the classification. No statement about the full half-order, physical locality/S/T, specialist validation or priority. The exact executable check is [check_odd_scalar.py](check_odd_scalar.py).
