# D359 — a covariant six-point completion and its mixed massive forward trace

31 December 2026. Native OpenAI Dot calculation, not a specialist-validated result. Base D358 and its two-loop mixed massive diagnostic. No full M-theory or IIB amplitude inferred. Primary sources read: Heydeman–Schwarz–Wen (HSW) [1710.02170v3](https://arxiv.org/pdf/1710.02170v3), §§2.1,3.1,5.7 and (30),(101),(131)–(142); Wen–Zhang (WZ) [2004.02735v2](https://arxiv.org/pdf/2004.02735v2), §§2.3,4 and (39),(63)–(80); Chen–Huang–Wen [1505.07093](https://arxiv.org/pdf/1505.07093), §4.1 (4.8). The latter already excludes an independent dimension-six (2,0) supersymmetric local H⁶ vertex; we do not claim that obstruction as new. The test here is an explicit completion in one rational pole representation and its **full forward Grassmann state trace**, including the scalar and fermion partners, with two external massive KK tensor multiplets. It is not enough to use the all-B component or repeat the ordinary two-particle bubble cut.

## Decision

In the leading interacting abelian M5 tensor EFT, a covariant rational six-point superamplitude can be written as a sum of ten factorisation terms plus a definite local polynomial. The latter is needed to restore the linear and R Ward identities in this representative, even though it vanishes on the pure-B component and there is no independent local six-point supervertex. Its *forward supersum vanishes exactly*. The factorisation terms produce no extra polynomial from the single cut: all surviving channels reduce to the mixed massive bubble integrand, and their polynomial pieces sum to zero by the **six-dimensional** on-shell relation s+t+u=0. No `M(q)^4 δ⁸(Q)` soft-constant term is obtained from this leading six-point forward calculation. This closes the specific ambiguity in D358's test deformation **within this forward representative and leading tree EFT**. A common regulator must still relate that complete forward calculation to the physical compactified one-loop amplitude, including any loop-local counterterm and boundary terms, and the small-torus UV completion remains unproved. In particular this is not yet a proof of the full physical IIB half-order cancellation.

## 1. Conventions and explicit completion

Use commuting chiral 6D spinors \(\lambda_{ia}^A\), a=0,1; A=0,…,3. For each R index I=1,2 let \(\eta_{ia}^I\) be independent odd variables. In one choice of epsilon signs set

\[
P_i^{AB}=\lambda_{i0}^A\lambda_{i1}^B-\lambda_{i1}^A\lambda_{i0}^B,\quad Q_i^{AI}=\lambda_{i0}^A\eta_{i0}^I+\lambda_{i1}^A\eta_{i1}^I,\quad z_i^I=\eta_{i0}^I\eta_{i1}^I.
\]

Define \(s_L=\operatorname{Pf}(P_L)\), \(P_L=\sum_{i\in L}P_i\), \(Q_L=\sum_{i\in L}Q_i\), and the analogous s_ij. With common torus metric the massless six-dimensional relation is Pf(P_i)=0 for *every leg* including nonzero KK charges; our convention s may differ by a sign from the Mandelstam convention used in other files. Only the same common sign is used in every denominator. The two external ordinary photons have zero compact momentum; the two heavy external legs have opposite compact momenta and null 6D lifts. Momentum conservation is \(\sum_iP_i=0\).

Write

\[
B_L^I=\tfrac14\epsilon_{ABCD} P_L^{AB} Q_L^{CI} Q_L^{DI}.
\]

The canonically stripped six-point expression in this convention is

\[
\boxed{\mathcal A_6\;=\;\delta^8(Q)\left[\sum_{L|\bar L}\frac{B_L^1B_L^2}{s_L}-\sum_{i,j=1}^6 s_{ij} z_i^1 z_j^2\right].}\tag{C1}
\]

Here L is any triplet, one representative from each complementary pair (ten channels), and the overall leading quartic coupling squared is suppressed. Complementary representatives give the same expression modulo the total Q: \(P_{\bar L}=-P_L\), \(Q_{\bar L}=-Q_L\), hence B changes sign and the product does not. In particular do not count twenty channels with the ten-channel contact coefficient.

At the pole \(s_L=0\), P_L factorises into a chiral spinor pair. Sew the two internal little-group Grassmann coordinates for each R in the product of HSW's δ⁸(Q) four-point vertices. It supplies \(\delta^4(Q^I)B_L^I\) up to an orientation sign that squares to the common sign. Thus (C1) has exactly the right residues in the convention of this stripped amplitude. It has the correct momentum degree (δ⁸(Q) contributes p⁴, the brackets p²), Bose/pair symmetry and local polynomial pole numerators. The second term has no pole; it is **not zero** in generic mixed components. It is the compensating term in the explicit continuation of the residue, not a claimed independent supersymmetric H⁶ operator. HSW (140) and (141) already illustrate why component local terms cannot generally be discarded.

### Linear SUSY identity without assuming the answer

Take \(\bar Q^{EI}=\sum_i(\lambda_{i0}^E\partial_{\eta_{i1}^I}-\lambda_{i1}^E\partial_{\eta_{i0}^I})\). Then

\[
\bar Q^{EI}Q_L^{AI}=P_L^{EA},\quad \bar Q^{EI}z_i^I=-Q_i^{EI},\quad \bar Q^{EI}B_L^I=-s_L Q_L^{EI}.
\]

The last identity uses the 4×4 Pfaffian cofactor identity \(P^{EC}(*P)_{CD}=-\operatorname{Pf}(P)\delta^E_D\), with \((*P)_{CD}=\tfrac12\epsilon_{ABCD}P^{AB}\). Thus the Ward anomaly of the pole sum for I=1, modulo total Q, is \(-\sum_{L|\bar L} Q_L^1 B_L^2\). Expand \(d_{jkl}^2=\tfrac14\epsilon P_j Q_k^2 Q_l^2\), so \(B_L^2=\sum_{j,k,l\in L}d_{jkl}^2\). Terms with j=k or j=l vanish by the rank-two spinor plane. For k=l≠j, \(d_{jkk}^2=s_{jk} z_k^2\). The same expression may be counted over all 20 triplets and divided by two:

- For j,k,l distinct, the multiplier is \(Q_j^1+Q_k^1+Q_l^1\).
- For k=l≠j, each Q_i outside {j,k} occurs once and Q_j,Q_k four times, giving \(Q_{tot}^1+3(Q_j^1+Q_k^1)\).

The unrestricted sum with multiplier \(Q_j^1+Q_k^1+Q_l^1\) is zero using total Q or P in each separate term. Subtract this vanishing term. The residual from k=l is \(Q_{tot}^1+2Q_j^1+Q_k^1\). The Q_tot term vanishes and \(\sum_j s_{jk}=0\) removes Q_k. Dividing the twenty triplets by two leaves

\[
\sum_{L|\bar L} Q_L^1 B_L^2=\sum_{j,k}Q_j^1 s_{jk} z_k^2.
\]

This is cancelled by the derivative of the local polynomial in (C1). The other R index follows identically. Multiplicative supercharges are annihilated by δ⁸(Q), and the derivative acting on δ⁸(Q) is zero by total momentum. This proves the linear Ward identities with both scalar and fermion partners, not a helicity restriction.

### R symmetry in the same convention

Let \(\Omega_L^I=\sum_{i\in L}z_i^I\), \(\Omega^I=\sum_i z_i^I\). At generic triplet s_L≠0, \(a^I=\Omega_L^I-B_L^I/s_L\) is annihilated by its four bar Q translations on the six variables of L. This invariant 2-form therefore lives in two variables, so ((a^I)²)=0. For the complementary triplet, \(b^I=\Omega_{\bar L}^I+B_L^I/s_L\) obeys the same identity in the total-Q quotient. Since a+b=Ω, \(\Omega B_L/s_L=\Omega\Omega_L-\Omega^2/2\). The pure-I R-raising generator is multiplication by Ω^I up to a fixed constant. Its action on the pole sum equals \((\Omega^1/2)\sum_{20 L}\Omega_L^1 B_L^2\), because the term with Ω² cancels between complementary triplets. Repeat the preceding combinatorial identity with z_i in place of Q_i; the additional Ω term multiplied by \(\sum_j s_{jk}\) vanishes. Therefore this is \(\Omega^1\sum_{ij}s_{ij}z_i^1z_j^2\). It is cancelled by the contact. Likewise Ω².

For SU(2)_R exchange/mixing, symmetry under I=1↔2 and Cartan weight are immediate. Let E be the raising operator sending \(\eta^2\) to \(\eta^1\). Define \(B_L^{12}=\tfrac14\epsilon P_L Q_L^1Q_L^2\), \(z_i^{12}=(\eta_{i0}^1\eta_{i1}^2-\eta_{i1}^1\eta_{i0}^2)/2\), so E B²=2B¹² and E z²=2z¹². The Pfaffian identity for the 4D spinor-index space gives

\[
B_L^1 B_L^{12}=s_L\,\epsilon_{ABCD}Q_L^{A1}Q_L^{B1}Q_L^{C1}Q_L^{D2}/12.
\]

This follows by antisymmetrising the product of two cofactor matrices over the three index positions of Q¹. For \(T_{ijkl}=\epsilon Q_i^1Q_j^1Q_k^1Q_l^2\), triple repeats vanish because each leg supplies only two independent spinors. In the unrestricted sum of assignments constrained by *any particular* pair equality, the two free indices sum to total Q, hence zero. The sum over the six possible pair equalities therefore yields \(T_{d=3}+2T_{d=2}=0\), where d counts distinct leg labels (each double-pair configuration appears twice). Counting T in all triplets weights d=3 once and d=2 four times, so the complementary-half sum equals T_d=2. It is \(12\sum_{ij} s_{ij}z_i^1 z_j^{12}\): among three Q¹ factors exactly one pair of equal legs can be chosen in three ways, and epsilon contracting P_i P_j gives 4s_ij. This gives the same E variation of the pole and contact with opposite sign. Mixed R raising then follows by commutator with SU(2)_R; R lowering follows by weight zero and the finite-dimensional raising/lowering representation (or Grassmann duality). This establishes physical tensor-multiplet R symmetry, not only the manifest SU(2) part. These arguments hold on the generic open set and extend as rational identities.

## 2. Identification with the actual HSW six-tensor tree

The linear and R Ward identities above were independently evaluated in `check_m5_six_contact.py` in three exact rational momentum-conserving six-dimensional fixtures with full-rank spinor matrices and all triple denominators nonzero. Quotienting by total Q leaves eight odd directions per R index; checking all 784 degree-(2,2) coefficients gives zero for all eight derivative Ward generators, all three pair-creation R generators (mod Q), and SU(2)_R raising. This check verifies the preceding algebra and is not its proof.

HSW (138) gives the complete six-B amplitude with arbitrary little-group polarisation as a sum over exchange products of antisymmetric four-spinor brackets, with the appropriate symmetrisation over all B indices. The local correction in (C1) has two same-R η on a single leg, and cannot contribute to any B component (each B has one η of each I). For the product δ⁴(Q^I) B_L^I, in an all-B component select one little-group column v per leg for this R index. B_L must supply two columns on L; δ⁴(Q^I) supplies the remaining one left and all three right. The coefficient is the sum of three cyclic placements of which left v remains in δ⁴, with the exterior-algebra sign. By the four-spinor Schouten determinant identity this equals, up to the common partition orientation sign independent of the little-group selection,

\[
\sum_{i\in L}\left(\langle L\,i_0\rangle\langle i_1\,\bar L\rangle-\langle L\,i_1\rangle\langle i_0\,\bar L\rangle\right).
\]

This is one R arm of HSW (138); the second arm multiplies it, eliminating the common orientation sign, and yields its complete B amplitude after symmetrising little-group indices. The check script compares the two explicit determinant sums for every one of 64 little-group selections in each of ten channels (640 exact comparisons), including the sign common to all selections on a given partition. The expression with local completion already satisfies Ward/R and factorization, so the known no-independent-six-derivative-vertex statement (Chen–Huang–Wen §4.1 and WZ §2.3) would identify it. We can avoid relying solely on that classification with an additional exact component injectivity check:

- On generic six-point momenta each R has four independent invariant odd variables after total-Q quotient and the four bar Q translations. The remainder of amplitude has degree (2,2); the R1↔R2-symmetric coefficient space is the symmetric product of two six-dimensional exterior-square spaces, of dimension 21. This uses the physical superamplitude's R weight; the overall δ⁸ contributes four per R.
- In one exact rational momentum-conserving fixture, form this 21-element basis explicitly. The same three pair-creation R-constraints have rank 7. All-B projections with each external wave B00, B01 or B11 supply 14 further independent linear constraints. A combined 21×21 minor has nonzero determinant over the rationals, not just numerical rank. This is a nonzero polynomial/rational minor, hence the component/constraint map is injective at generic kinematics. It does not require a separate argument that the local pole-stripped supervertex is a polynomial.

Thus two rational six-point amplitudes with the same all-B projections and linear/R Ward constraints coincide on an open dense set and hence by rational continuation on regulated forward kinematics. (C1) reproduces the actual HSW six-point amplitude under the primary paper's result (138), including its scalar and fermion partners. HSW itself verified (138) against its worldsheet formula in specified sectors; we did not independently solve the scattering equations. No component-specific conjecture from pure-tensor helicities has been extrapolated without checking the constraints. The proposed contact polynomial and explicit forward trace have not been checked for priority beyond opening HSW, WZ and Chen–Huang–Wen, and no specialist has reviewed this argument.

## 3. Full forward supersum, including collapsed polynomial part

Use the exact forward pair \(P_5=\ell, P_6=-\ell\), each null in 6D (the 4D projection can be massive), \(\lambda_6=i\lambda_5, \eta_6=i\eta_5\), so \(Q_5+Q_6=0\). For each R there are two forward Grassmann integrations, four in total, as WZ prescribes. Thus δ⁸(Q_total) becomes δ⁸(Q_external), independent of η₅. The actual local polynomial of (C1) contributes **zero**: saturating the four forward Grassmann variables requires both z factors to have indices in {5,6}, while s₅₅=s₆₆=s₅₆=0 by null forward opposition. This is exact for any massive four-dimensional forward KK pair. It includes the full supersymmetric state trace, not simply the vanishing contact in the all-B component.

For a triplet containing both forward legs there is no η₅ dependence at all in strict forward kinematics. Its denominator is then an external-leg pole, so avoid taking a meaningless 0/0. Regulate with \(\lambda_6=i\lambda_5+O(\rho)\), adjust other momenta to conserve total P, take \(\eta_6=i\eta_5\), and keep generic non-collinear external kinematics before finally taking soft ordinary momenta. Then all internal η entering either the supercharge delta or B_L of a both-forward triplet come with the combined spinor coefficient O(ρ). Four odd integrations require four such factors, giving O(ρ⁴). Its external-leg denominator is Pf(P_i+P₅+P₆)=O(ρ) with nonzero linear coefficient for generic regulator directions, so its regulated forward contribution vanishes O(ρ³). Double-zero generic quadratic denominator also vanishes at least O(ρ²). This argument does not define a singularly tuned regulator path or a simultaneous soft/forward/UV limit; the iterated analytic hard prescription is assumed.

For each surviving triplet choose representative containing leg 5 and an external pair with total \(P=P_i+P_j\). Write \(a=\operatorname{Pf}(P)\), \(x=\operatorname{Pf}(P+\ell)-a\) (i.e. the common bilinear pair invariant, since ℓ is 6D null). The coefficient of forward η₅₀^Iη₅₁^I in \(B_L^I\) is x, and the full state trace is \(x^2\). The complementary *external* pair has −P, so including both generates

\[
\frac{x^2}{a+x}+\frac{x^2}{a-x}=-2a+a^2\left(\frac1{a+x}+\frac1{a-x}\right).
\]

This shows the entire polynomial part explicitly. There are three unordered external pair channels; their \(-2a\) sum vanishes by \(s+t+u=0\) for four **six-dimensional null** external momenta. Using four-dimensional massive Mandelstams instead (whose sum is not zero) would falsely produce a contact. The remaining forward expression, including the covariant local completion, is exactly the ordinary bubble integrand with numerators \(s^2,t^2,u^2\) times δ⁸(Q_external), in the same common sign and overall state-sum normalisation. This is equivalent to WZ's linear-propagator form (67)–(68) at fixed KK charge if shifts of continuous loop momentum and integer KK charges are allowed by the common regulator. The complete state trace is fixed before that integration. For the two soft zero-mode photons, these three six-dimensional invariants are O(ε²), O(ε), O(ε) respectively. A finite-mode massive bubble at threshold has an integrable logarithm; multiplying by the squared small invariant therefore gives no relative hard constant of the D358 diagnostic. The no-contact result is independent of the value or chirality polarisation of the external massive tensor state (or other members of its multiplet).

## 4. Scope, checks and exact remaining limitations

Run `python check_m5_six_contact.py`. Checks: 3 exact rational generic Ward/R fixtures, 640 exact single-arm all-tensor HSW determinant comparisons, and an exact nonzero combined component/R constraint minor of rank 21. A finite polynomial exact check of the paired-forward identity is elementary and may also be found in the other D359 agents' independent scripts. All code uses rational coefficients; modular arithmetic is used only to select rows for the rational determinant check. No assumption that a *massless* external worldvolume loop automatically supplies a massive external amplitude is made. The analytic formulas cover the leading interacting 6D theory, compactified without changing its local vertices. They have not evaluated an independent full quantum wrapped-M5 path integral.

A leading one-loop **forward-tree representation** is not the same as a UV-complete compact one-loop amplitude. The shift between linear and quadratic propagators must preserve the complete KK sum and the UV/IR prescription; a hard finite truncation in KK momenta can leave boundary terms. A local loop counterterm, regulator-dependent subtraction, compact winding contribution or unknown UV interaction is not measured by an on-shell six-point tree. D358's scale obstruction for the shrinking torus applies unchanged. The result also does not on its own settle all two-loop compact diagrams (e.g. higher-point forward contacts and fixed-volume matching) or transfer the leading-worldvolume coefficient to the exact IIB theory. What is eliminated is the specific additional same-grade mixed one-loop term **from the six-point leading tree contact and its collapsed one-forward propagators**. Do not call a physical zero or significance beyond this technical check yet. Next meaningful test is to combine the exact mixed forward integrand with a regulator that controls the compact threshold and the complete remaining two-loop contact/UV sector, or find a physical matching theorem that justifies its absence. No external communication or publication.
