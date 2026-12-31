# D359: actual six-tensor tree, mixed forward trace, and double-forward limitation

31 December 2026 · native OpenAI Dot subagent · exact tree and forward-integrand checks in the leading single abelian M5 tensor EFT. **Not a calculation of the UV-complete string amplitude or its physical √g coefficient.** This removes a specific D358 diagnostic within its stated model, not all higher-loop or matching gaps. A separate agent independently obtained the same contact and forward cancellation. No human specialist review.

Primary sources: Heydeman–Schwarz–Wen [1710.02170v3](https://arxiv.org/pdf/1710.02170v3), Eq. (30), Eq. (101), §5.7; Wen–Zhang [2004.02735v2](https://arxiv.org/pdf/2004.02735v2), Eqs. (35)–(39), (65)–(68), (77)–(80), Appendix A Eq. (106); Córdova–Dumitrescu–Yin [1505.03850v1](https://arxiv.org/pdf/1505.03850v1), §2.2 (2.10),(2.11), footnote 11, §2.3, Appendix A.1–A.3; Carrasco–Pavao [2307.16812v1](https://arxiv.org/pdf/2307.16812v1), §§3–4.2.3. These identify the local Ward/integrand constraints. Prior D358 TWO-LOOP lists the compact-specific mixed one-loop countervertex; that countervertex was only a test deformation, not a known actual leading coupling.

## 1. Six-point superamplitude from residues and full Ward identity

Use six-dimensional null bispinors `p_i^{AB}=λ_{i1}^A λ_{i2}^B−λ_{i2}^A λ_{i1}^B`, `D_{i,AB}=ε_ABCD p_i^{CD}/2`; choose invariant `s(P)=Pf(P)` (overall sign or constant between s and the physical momentum norm changes common normalisation only, and must be used throughout). Let `q_i^I=λ_{i a}η_i^{Ia}`, `I=1,2`; choose the superderivatives so `{barQ^{bI},q_j^{AJ}}=δ_I^J p_j^{Ab}`. Total momentum vanishes. Work modulo the ideal `Σ_i q_i=0` inside δ⁸(Q). The tree four-point vertex is proportional to δ⁸(Q), with the standard single-tensor external-state convention.

For a 3+3 partition L define `P_L=Σ_{i∈L}p_i`, `Q_L^I=Σ_{i∈L}q_i^I`, and `X_L^I=(1/2)D_{L,AB} Q_L^{AI}Q_L^{BI}`. At the channel pole P_L is null. Integrating the on-shell internal two Grassmann variables per R index in the two quartic supervertices produces `δ⁴(Q_tot^I) X_L^I` up to the common orientation already fixed by the D358 two-state sew. Therefore the six-point pole residues are exactly supplied by

    A_pole/δ⁸(Q) = Σ_{L: |L|=3, L/complement} X_L^1 X_L^2 / Pf(P_L),

where there are ten unordered partitions. No relative sign by channel: flipping L to complement sends both X's to their negatives modulo total Q. The double factor removes the orientation sign. **The raw off-shell-polynomial extension A_pole is not itself supersymmetric.** Exact generic six-dimensional rational kinematics (script `check_forward_ward.py`) give nonzero barQ residual at seed 0, and this intentional negative control is retained.

The required local completion in these Pfaffian conventions is

    A6 = λ² δ⁸(Q) [ Σ_{L} X_L^1 X_L^2/Pf(P_L) − (1/4) C ],
    C = Σ_{i≠j} ε_ABCD q_i^{A1} q_i^{B1} q_j^{C2} q_j^{D2} .

A common overall normalisation follows from the chosen four-point sew and physical definition of s(P); the relative contact shown follows from the Pfaffian convention. It is a necessary local term in this representation, not an independent six-derivative supervertex. A direct exact solve in the full Bose-symmetric epsilon basis verifies that −C/4 cancels the Ward residual on all components for ten generic seeds using rational data, with two discarded singular/pivot-zero seeds (script `derive_local.py`). Here is the analytic proof, which does not rely on rank samples.

### Analytic barQ proof

Write `q_i=q_i^1`, `r_i=q_i^2`, `D_i=dual p_i`. `D_i r_i=0` because p_i is a simple λ wedge; `ΣD_i=0`, `Σq_i=Σr_i=0` inside δ. `P_L^T D_L=Pf(P_L) I` gives `barQ_1^b X_L^1=Pf(P_L)Q_L^{b1}`. Thus the R1 residual from the pole sum is

    W^b = Σ_L Q_L^{b1} X_L^2.

Expand over all 20 triplets and divide by two. The three slots in X have labels i,j,k, and the outer q has label l. There are `C(6−d,3−d)` triplets containing the distinct labels (zero if d>3). Terms i=j or i=k vanish. For j=k≠i, the sum of q_l weights is `3(q_i+q_j)` because l=i,j count four and the remaining l count one. For distinct i,j,k the weight is `q_i+q_j+q_k`. Thus

    W^b = (1/4)Σ_i D_i AC [3 Σ_{j≠i}(q_i+q_j)^b r_j^A r_j^C
              + Σ_{j≠k, j,k≠i}(q_i+q_j+q_k)^b r_j^A r_k^C].

Adding/subtracting the missing diagonal terms, the unrestricted sums vanish by `Σr_j=0` and `D_i r_i=0`. The remaining expression is `(1/4)Σ_{i≠j} (2q_i+q_j)^b D_i AC r_j^A r_j^C`. The `q_j` term vanishes by summing i, since `Σ_{i≠j}D_i=−D_j`. Hence

    W^b = (1/2) Σ_{i≠j} q_i^b D_i AC r_j^A r_j^C .

For simple p_i and q_i in its λ span, `ε_ABCD p_i^{Ab} q_i^B = D_{i,CD} q_i^b` (directly expand the λ wedge). Differentiating C then gives `barQ_1^b C=2Σ q_i^b D_i AC r_j^A r_j^C =4W^b`. The −C/4 term cancels W. R2 is identical after exchanging R indices, since C is symmetric under their interchange. Q annihilates δ⁸(Q) by exterior algebra and barQ variations of δ vanish on total momentum. This proves the 16 linear supercharge Ward identities for the corrected rational amplitude.

### Uniqueness, full R-symmetry, and source scope

Córdova–Dumitrescu–Yin §2.2 (2.10),(2.11), footnote 11 classify local Lorentz-scalar supersymmetric deformations of **one** free abelian tensor multiplet: four-derivative half-BPS F terms, and D terms at least eight derivatives; six-derivative quarter-BPS deformations require more than one multiplet. In §2.3 they specifically exclude an R-singlet six-point six-derivative supervertex. Our corrected six-point A6 obeys all linear supersymmetry and has every tree residue from the actual leading four-vertex. No other rational poles occur. Consequently its difference from the HSW tree Eq. (101) would be a local six-derivative Lorentz-scalar supersymmetric amplitude, excluded by this published classification. Also any R variation has vanishing residues (the four-point multiplet sum is R invariant), remains supersymmetric because R rotates the 16 supercharges, and is a local six-derivative supervertex; hence zero. This argument for uniqueness/full Spin(5) R uses the published absence theorem, not a new classification. Apply it to the **uncompactified 6D Lorentz-covariant leading tree** before discrete KK restriction. It does not exclude arbitrary finite shape-dependent interactions induced by compactified loops. Nor does it determine the eight-derivative tree.

## 2. Exact single forward trace at generic external kinematics

Put legs 5,6 at P_5=ℓ, P_6=−ℓ and choose λ_6=iλ_5, η_6=iη_5, so q_6=−q_5 and δ⁸(Q_tot)=δ⁸(Q_ext). This is the tensor on-shell state sum, not a boson-only trace. Let K be the sum of two of the four external six-dimensional null momenta. If the two forward legs split across a partition, its channel invariant is D=Pf(ℓ+K); write S=Pf(K). The top two forward η coefficients per R in X_L are proportional to `D−S`, because the spinor contraction of ℓ with dual(P_L) gives the cross-term in Pf(K+ℓ). Thus the fully supersummed numerator is `δ⁸(Q_ext)(D−S)^2/D` in this convention. In each split channel

    (D−S)^2/D = (D−2S) + S²/D.

Pair K with its complementary −K, which gives `−2S` for the polynomial sum in that pair; the three Mandelstam invariants satisfy S+T+U=0 for any six-dimensional four null momenta, including those with nonzero opposite KK charges. Therefore the sum of **all cancelled-propagator polynomial pieces is identically zero prior to loop integration**. The remaining terms are exactly the ordinary linear-propagator bubble terms with numerator S², including the full mixed 2 massive +2 zero-mode external sector. The needed −C/4 local six-point contact cannot contribute to the forward top trace: the only terms with four forward η put all four spinors in the same rank-2 span λ_ℓ and are annihilated by ε_ABCD. If one R lacks both forward variables, its Berezin integral already vanishes. This is an actual local completion check, not assuming the pole-only amplitude.

### Four same-side channels, which would have external-leg poles

For generic bosonic complex momenta away from singular cuts, regulate forward by a smooth total-momentum-preserving deformation with λ6=iλ5+O(ε), η6=iη5 unchanged and `R=P5+P6=O(ε)`. The total forward supercharge is O(ε) and all four forward η insertions in same-side poles arise only through `q_5+q_6`. Hence their fully integrated numerators are O(ε⁴) at fixed momenta (even if some forward η come from δ⁸Q_tot rather than X). The pole is `Pf(p_i+R)=O(ε)` generically with a nonzero first derivative. It follows that the ratio is at most O(ε³) and vanishes; accidental direction zeros require more care. The exact six-point external-leg pole is not replaced by an unregulated 0/0. The proof only concerns amputated forward response; separate physical zero-mode normalisation/external self-energy terms must use the same convention.

Two exact regulators in `check_forward_regulator.py` and `check_forward_regulator_test_mixed.py` provide repeatable checks. Start with two ordinary 4D projected massless external columns and two opposite nonzero transverse KK charges, all six null and total momentum zero. Use consecutive symplectic shears

    λ5,1 ← λ5,1 + ε λ1,1;  λ1,2 ← λ1,2 − ε λ5,2;
    λ5,2 ← λ5,2 + ε λ2,2;  λ2,1 ← λ2,1 − ε λ5,1(updated).

Each shear preserves the total sum of λ wedges exactly. Every leg stays null, the four same-side denominators vanish linearly, and a generic external Grassmann projection gives per-R top numerator order ε³ (even stronger than the conservative universal ε²), hence ratio ε⁵. The six split terms exactly match `(D−S)^2/D`, polynomial sum zero; contact top order ε² and limit 0. The regulator may analytically continue the ordinary external KK components before restriction; this is an on-shell tree regulator, not a finite-radius modification of the physical compact lattice. Its limit has precisely the intended integer charge configuration. The mixed script performs a generic rational linear projection of all eight external Grassmann variables of each R onto four independent variables and computes exterior determinants, avoiding a polarization-specific zero. Proof above is for arbitrary Grassmann coefficients, rather than relying on that sample.

For integration in a bounded proper-momentum region in a fixed KK sector with smooth simple zero of the leading g_i = lim Pf(p_i+R)/ε, the Feynman distribution `1/(εg_i+i0)=ε^-1[PV(1/g_i)−iπ δ(g_i)]` (ε positive) acting on test densities with bounded derivatives still sends an O(ε⁴) numerator to O(ε³). This only controls transverse regular charts. Degenerate zeros, overlapping thresholds and unbounded loop support may be nonuniform and are not covered by this statement. A hard truncation makes the algebraic limit straightforward on compact charts, but it is not itself a physical subtraction or a proof of full IIB matching.

## 3. Mixed amplitude decision within leading EFT domain

After division by the cut propagator ℓ², the remaining sum over ±K linear denominators is the familiar partial fraction of the quadratic bubble `1/[ℓ²(ℓ+K)²]`: the second term is shifted by K as in Wen–Zhang Appendix A Eq. (106). At finite torus the shift of the discrete loop lattice is legitimate because the external KK charges of K are integers. Use a **common translation-preserving** regularisation and contour (e.g. define the paired linear terms by the regulated quadratic representation). A hard finite lattice box alone is not shift invariant. Under this prescription the six-tree forward result is exactly ordinary bubbles, not bubbles plus an undetected tadpole polynomial from the actual leading tree. At generic external momenta the leading one-loop four-point graphs are a simple-propagator bubble from two quartics or a simple tadpole from one sextic. Given full regulated single-cut reconstruction, an integrand ambiguity invisible on every simple propagator cut is polynomial in loop momenta; its Poisson transform is supported on zero dual winding under local regulated removal. This last conclusion presupposes a local rational leading EFT, no hidden light propagator sectors, common cut and subtraction, not the complete quantum M5 action.

For two ordinary soft zero-mode photons k1,k2 and the other two massive 6D-null tensor states P3,P4 with fixed KK q,-q, all six-dimensional pair invariants are O(p) or O(p²). Thus S² vanishes at least as p². Every regularised 4D scalar bubble at a fixed KK pair is bounded at a massive threshold (logarithm of an integrable square), and a massless bubble at worst logarithmic, as established in D358 TWO-LOOP. Hence **the actual leading-EFT single-forward reconstruction supplies no local term proportional to δ⁸(Q_ext) M(q)^4 at order p⁴ in ordinary soft momentum.** In other words a c-type term of our D358 linear-SUSY test deformation is absent from this *leading six-tree* construction, under its regulated forward conditions. A six-dimensional covariant local p⁸ four-point counterterm also has δ⁸(Q)(s²+t²+u²) dependence; it cannot give such a mixed constant. Compactification-specific finite matching induced by UV physics need not be such a local counterterm. A bound uniform in the full untruncated KK sum and the small-torus limit is absent.

This is stronger than the earlier maximal 2-particle cut test. It cannot by itself fix the physical unprotected term: higher derivative/UV-complete vertices, worldvolume/bulk coupling, and possible nonuniform compactification are not represented. At two loops there are also double-forward/tadpole sectors not reconstructible by iterating this mixed one-loop test alone.

## 4. Double-forward obstruction: explicit allowed eight-point local D-term

The preceding contact cancellation relies on one forward pair's spinors lying in a rank-two span. At eight points two independent pairs can span four. More concretely, an exact algebraic countercheck establishes that the symmetry information used in the six-tree proof does **not** force local eight-point double-forward terms to vanish at p⁸. Córdova–Dumitrescu–Yin (2.11) allow eight-derivative D terms; HSW §5.7 Eq. (143),(145) explicitly include local contributions to eight-B components. Those components are not the complete double-forward supertrace. We constructed the following diagnostic supervertex, NOT an assertion it is the actual HSW leading octic term or its coefficient.

For each leg use Grassmann order `(a,b,c,d)=(η_1^1,η_2^1,η_1^2,η_2^2)` and define A=ab, B=cd, C=ad−bc, T=AB. A Spin(5)-invariant scalar-state bilinear is

    U_ij = T_i+T_j − A_i B_j − B_i A_j + C_i C_j/2.

Indeed raising generators are proportional to A_i+A_j, B_i+B_j, C_i+C_j, and each annihilates U (use A_i B_i=T_i, C_i²=−2T_i). All Cartan weights vanish, so in the finite-dimensional compact R representation U is a singlet. Each scalar combination is independently little-group invariant. Let `P=Σ_{105 perfect matchings} ∏_{(i,j)} U_ij`, a degree-16 Grassmann polynomial, Bose and R invariant. Then

    V8 = δ⁸(Q) barQ^8 P

has eight momentum derivatives and degree 16 Grassmann dependence, annihilated by all linear supercharges and Spin(5) invariant (the product of the complete 16 supercharges on total momentum-zero states is an R singlet). No claim of nonlinear broken supersymmetry or soft behavior is made. It is a valid **linear** SUSY contact diagnostic, precisely the kind of eight-derivative D-term data that the six-derivative absence theorem no longer excludes.

Set four external momenta to projected massless zero modes at generic conserved directions. Two pairs 5,6 and 7,8 are forward with λ6=iλ5, η6=iη5 and similarly 8,7, so δ⁸(Q)=δ⁸(Q_ext). Scale λ_ext by t=√p. Consider terms in which all eight barQ derivatives act on external η, leaving eight forward η. This produces t⁸ times the full forward top trace, which then multiplies δ⁸(Q_ext)~t⁸ to give p⁸. `check_double_forward_contact.py` explicitly enumerates the 105 matchings and 97,444 nonzero Grassmann monomials; for fixed generic exact 4D spinors (k1=e0∧e2,k2=e1∧e3,k3=(e0+e1)∧[−(e2+e3)/2],k4=(e0−e1)∧[−(e2−e3)/2]) the nonzero coefficient is 41,580 in a convention where P is multiplied by 16 and a common ordered derivative orientation chosen. It sums 3,240 nonzero determinant contributions. The scale selection uniquely fixes eight external derivative factors; other terms with different t powers cannot cancel the coefficient. It is independent of actual forward momenta in that selected piece because only external derivatives occur. This is an exact **counterexample to an inference from linear SUSY/R symmetry to automatic double-forward p⁸ vanishing**, not a physical nonzero M5 calculation. Its nonlinear soft constraint and coefficient in HSW are uncomputed. In fact the corresponding tadpole integrals can themselves be sensitive to subtraction/zero masses even if numerator survives.

The smallest remaining two-loop test is the full leading HSW eight-point *tensor superamplitude* (Eq.101) with both independent forward pairs, including its true eight-derivative local contact terms and all coincident/singular channels with regulated momentum conservation, in a common UV/IR prescription. Maximal supersymmetric vector DBIVA cuts (Carrasco–Pavao §4.2.3, 4.87/4.88) and the three quartic cut degrees from D358 do not set those two-forward contact traces to zero in the chiral finite-KK tensor calculation. The example above gives a concrete p⁸ projection to test on the actual HSW tree; if the true leading term cancels, that is a further result, not an assumption. More broadly the UV-complete wrapped-M5 extrapolation remains open even if the leading tensor EFT coefficient is zero at all these tests.

## Reproduction and checks

Run `python check_forward_ward.py` (expected pole-only negative control); `python derive_local.py` (ten independent exact rational kinematics plus two singular skips); both `python check_forward_regulator.py` and `python check_forward_regulator_test_mixed.py`; and `python check_double_forward_contact.py`. The latter is a standalone D-term algebra diagnostic, not a comparison to HSW Eq.101. The analytic Ward proof is independent of the numerical seed search. No external contact, no physical half-order conclusion and no breakthrough claim.
