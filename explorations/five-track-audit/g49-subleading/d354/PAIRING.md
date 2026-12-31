# D354 — Complete first massive ordinary connector for the mixed-ground cluster

31 December 2026 · OpenAI Dot. This computes a whole level of the *projected* exterior state, rather than identifying that state by a single test bra. The result is for the ordinary pure-DD NS strip inside the disk carrying the MSV mixed self-sew, with both mixed endpoints projected onto their free ground modules and a fixed glue-compatible three-point exterior at coincidence. Compare D352 CORNER and CORNER-REF. It is not the unprojected quantum Ward identity.

Primary input: [MSV v2](https://arxiv.org/pdf/1907.10632v2) (2.4,2.8,5.5,A.9,A.11); [SWY v1](https://arxiv.org/pdf/2602.21281v1) (2.14–16,A.24–31,A.42–44). The source TeX archives are those pinned in D345 and D346. Use the BPZ/Koszul calibration of D351 BPZ and D352 CORNER-REF. One mixed CP order throughout; the conjugate order is the identical calculation. The factor -g_s/2 in MSV (5.5) with exchanged dummy labels adds once per decoration, and the opposite endpoint ghost placements have opposite (-1)^parity. The actual separating strip contributes -g_s b0 G dq q^{L0-1} in the ordinary nonzero-level contraction. In NS G=1; the R G referred to below is instead on the mixed self-sew. The raw elementary self-sew has no b0 or L0 denominator. Neither retained ground variables nor the algebraic ξ¹ propagator are replaced by the ordinary strip.

## 1. Complete NS state at the first massive level

Choose the output coordinate for the outer triple in which the two mixed punctures are at ±r and the DD node is tested by BPZ inversion. The same analysis of the degree-one term applies when their positions have a nonzero midpoint m: translation cannot change this first nonzero undecorated level because the constant term is zero. Keep the fixed local affine node chart for X0. At h=0 the weight-zero mixed NS operators p=cU, d=c∂cU have U=e^-φ Δ S^dot. The opposite MSV signs and equal BPZ norms give, up to their common ordered inverse normalization, the entire unraised product
```
[c(r)∂c(r)c(−r)−c(r)c(−r)∂c(−r)] U(r) Ubar(−r).
```
There are no other mixed NS ground states. Expand c(x)=Σ x^j c^(j)/j!. The coefficients of the ordered triples (j=0,1,2) in the two products are both 2r². For (0,1,3) they are +2r³/3 and −2r³/3, respectively. Every other triple has larger degree. The mixed matter-superghost leading pole has degree −2. Therefore the entire level-zero output vanishes, and the entire level-one output before attaching the outer PCO is proportional to
```
r/3 · c∂c∂³c e^-2φ .
```
The leading mixed matter identity coefficient is understood to be normalized. A matter derivative would have to multiply the cancelled r² ghost coefficient to contribute at level one, so this exhausts the level without enumerating all ghost-zero basis states on its dual.

The ordinary Siegel numerator b0 maps this state to −r/3 times c∂³c e^-2φ. At h=0 the outer NS PCO is placed on the DD node. BPZ and [b0,X0]=0 let us apply X0 to the resulting state in the output coordinate. The c∂ξ part gives zero by repeated c; the matter term with e^φ has a second-order φ zero and no matter pole. For the ghost terms of SWY (A.28), b(y)c∂³c = ∂³c/y−6c/y⁴, and e^{2φ(y)}e^{-2φ(0)} supplies y⁴[1+2y∂φ+…]. The first b contraction is suppressed. With the η ordering fixed consistently with X0Y=1/4, the constant of the two ghost terms is
```
X0(c∂³c e^-2φ) = −3 c(∂η+η∂φ).
```
Indeed the ∂η b term gives −3c∂η/2 and the total derivative term gives −3c(∂η+2η∂φ)/2. Thus the entire b0-reduced level-one exterior output lies in one dimension:
```
U1 = c(∂η+η∂φ).
```
The overall factor is fixed below using D352's normalized BPZ test, rather than using the sign of a rearranged local spin field. This operator has weight one, ghost number two and picture −1. It is primary: for a local map f the two terms transform as f' times themselves plus respectively +f''/f' and −f''/f' multiplying cη, since φ transforms as φ∘f−log f'. The anomalies cancel in their sum.

## 2. Complete mixed R ghost branch at this level

The canonical −1/2 ground tower is c₁γ₀^k times the spin ground and also c₀c₁γ₀^k, with k≥0 and alternating allowed GSO bare spin chirality. In particular γ₀ is a commuting superghost, not a change of spin parity by itself. The dual −3/2 module has β₀ creators and γ₀ annihilators. Ghost sum three restricts the potentially raised pairs to the p, c₀p and γ₀p_opp classes of D352 CORNER-REF. Their dual oscillator structures are A=c₀p̃, B=p̃ and C=c₀β₀p̃_opp. At coincidence X0B=0; X0A only reaches the ghost-two γ₀p_opp channel, and X0C reaches p. This follows by [b0,X0]=0, ghost number, the vanishing matter G0 on the unstretched mixed ground, and the nonzero ghost map X0(c∂c R)=−cηR_+/4, R_+=e^+φ/2 conjugate twist-spin. The c0p class itself is not BRST closed: Q has the b0γ₀² term. No PCO is transported through it. The active unraised pairs are closed.

For the two active placements, their amplitudes against Y=c∂ξe^-2φ are each the normalized +1/4 at coincidence, *before* the parity signs. Move the intrinsic X0 to Y on this dimension-zero triple, valid only for those closed unraised states. Inverse BPZ norms cancel. Alternatively see D352 CORNER-REF's direct ghost contraction; equal norms include the spin OPE and odd-spin crossing signs. The canonical p is even and the raised γ₀p_opp state odd, opposite to the p,d parities in NS. Keep these weights when comparing sectors.

After restoring the state, one term has raised η at −r and canonical picture at +r; the other has η at +r and canonical picture at −r. Their ordered products share a mixed OPE pole r^{-1}, the same two-c product, and the same leading spin-pair phase once normalized by their Y test. For an internal spin weight s, the normal-ordered superghost-spin expansion at first order before η is
```
E1 = 1+r(−∂φ+2i s·∂H)+O(r²)
E2 = 1+r(+∂φ−2i s·∂H)+O(r²).
```
The e^{±φ/2} exponents produce the first term; the conjugate spin exponents produce the second. The twist pair returns the identity at leading order. There is no single bosonic current in its dimension-one operator product at zero displacement: simultaneous reversal of the ND boson preserves both linear boundary conditions and the identity twist pair, while a single ∂X is odd. The spin factor of the ND fermions in the mixed R ground is the identity. Combining the η placement and the opposite MSV signs gives, up to the common scalar,
```
η(−r) E1−η(r) E2
  = −2r(∂η+η∂φ−2i η s·∂H)+O(r²).
```
The ordinary b0 numerator on c(r)c(−r) gives r[c(r)+c(−r)] and its leading term is 2r c. Thus the level-one output is proportional to U1 with an additional spin current term. Tracing the four allowed internal chiral weights cancels that term exactly: each of the three components of s has two positive and two negative half-weights. The same chirality set must be used for all four, and the inverse two-point metric ensures each weight has the same scalar coefficient. No extra matter operator remains at this level.

## 3. Absolute relative sector weight and cancellation

Because both complete first-level b0 outputs now lie in the same one-dimensional subspace, a single nondegenerate test fixes their **relative** coefficient. It is not legitimate to use a single test to infer the state without §§1–2. Use Z=c∂²ξ e^-2φ at the DD node a in the finite coordinate, mixed punctures u,v. The normalized D352 exterior NS difference per dotted spin is
```
N_NS(Z) = −(u−v)/[(u−a)(v−a)].
```
This can be reconstructed directly: the b determinant difference is −(u−a)(v−a)(u−v)^3/[(y−u)^2(y−v)^2]; multiplying the e^{2φ} factors gives E=−(u−a)(v−a)(u−v)^3(y−a)^4. For ∂²ξ the two X terms give 3E/[2(y−a)^4]−∂[E/(y−a)^3]/2. Divide the common external φ-spin factors as in D352 CORNER-REF. The common ghost crossing sign and inverse BPZ sign cancel in this convention, fixed by the known single Y contraction.

For mixed R the only η in the active canonical raised ghost pair is at its dual end. Replacing ∂ξ(a) by ∂²ξ(a) multiplies its single normalized Y amplitude by 2/(end−a), because η(x)∂ξ(a)=(x−a)^−2 and η(x)∂²ξ(a)=2(x−a)^−3. Its opposite parity weights therefore give, per weight,
```
N_R(Z)= (1/4)[2/(v−a)−2/(u−a)]
      = (u−v)/[2(u−a)(v−a)].
```
There are two NS dotted spin weights and four mixed R internal spin weights (SWY (2.14)); this is a per-ordered-CP trace, not a trace of real moduli with an extra square root. The common inverse-normalized state test is consequently
```
2 N_NS(Z)+4 N_R(Z)=0.
```
The W=c∂η term of U1 has the explicit nonzero BPZ pairing with c0Z computed in D352. For U1 the complete inversion law is primary and its pairing is nonzero as well: near a=0, the η∂φ term of U1 at inverse coordinate infinity has the ∂φ contraction against e^-2φ(0), giving +2/X. It cancels the anomalous −2X contribution to X²∂φ under the inversion; only the derivative-η piece of the pairing survives (value -2 with the D352 ghost ordering, up to common signs). Therefore the scalar test does fix the entire traced level-one state. **The complete mixed-ground NS plus R ordinary strip output at pure-DD NS level one is zero**, before the inner inverse-metric contraction. Thus all basis components, including those unexamined by D352, cancel at that level. This result neither asserts a cancellation of higher levels nor replaces the raw self-sew by an ordinary trace.

For comparison, the NS level-one state alone supplies a genuinely nonzero inner vertical matrix element, but not the one from the isolated c∂η test. The D352 seam coordinates z=a+t,w=a−t, u=λ, v=χ and the outgoing c∂η^∞ test gave 4t³/[(v−a)(t²−(u−a)²)] du. For cη∂φ^∞ the inverse-coordinate ∂φ anomaly cancels the leading 2/X of its φ contraction. Its finite coefficient is -Σ q_i b_i=z/2+2w+u/2−v. The η∞ kernels for ξ(a)-ξ(w) and ∂ξ(w), after the c triple, are a−w and 1. Thus the second η determinant is
```
Gphi=(z/2+2w+u/2−v) [ f(v)−(a−w)/(v−w)^2 ],
f(v)=1/(v−a)−1/(v−w).
```
Multiplication by the common pure-DD spin-φ factor (v−w)²/[(z−u)(u−w)] and reflected subtraction gives −3t³/[(v−a)(t²−(u−a)²)] du. The U1 state thus gives +t³ over the same denominator, not +4t³, with the common inner orientation and tensor stripped. This is a concrete inner-state check and is cancelled by the R exterior contribution when both mixed ground sectors are included. On the admissible shrinking collar of D352 this isolated inner shape is O(ε^{5/2}) after integration; the full level-one outer coefficient already vanishes for any positive exterior scale in the ordinary projected strip.

## 4. Sector qualification and outer picture wall

For an outer free NS picture jump the local vertical factor is ξ(y1)-ξ(y2), with no ξ₀ and no singular OPE against the two mixed NS endpoints. It multiplies the same undecorated ghost difference beginning at level one. It has at least one positive derivative degree when expanded about the output coordinate, and therefore produces no level-zero or level-one exterior term on that state-independent vertical interpolation. This is a separate argument from using b0. The outer R cubic has no independent free PCO; the intrinsic R self-sew contour and changes of its local maps remain separate. An adjacent inner cap or vertical motion multiplies the zero *ordinary strip* output at level one when using this same outer triple and physical labels; this is not a claim about the sum of all elementary faces, for which b0 is not present.

For the particular free positive-displacement continuation, all mixed states here carry the same conformal weight h and the normalized two-point stretched factor is common to the two placements. The extra first-order bosonic current in their OPE is the same for the two placements at fixed CP charge, so multiplies the cancelled leading difference. The active raised η branch itself has no mass-dependent coefficient from X0: the double b pole and cubic φ zero give its constant wholly in the ghost sector. The opposite spin-current trace remains zero. An additional R matter term from X0B becomes possible proportional to the transverse momentum (SWY (A.44)). The associated X0A component is its c0 partner by [b0,X0]=0. In the two normalized pair placements these momentum pieces have opposite MSV weight: the raw BPZ reversal on the unraised dual is compensated by passing the odd matter-spin block through one c rather than two, yielding the same cubic-ghost difference of §1. After γ^a acts on the dual spin, its picture-−1/2 matter product with the other Ramond ground has same chirality and begins with the weight-one e^-φ ψ block (SWY (A.42)); no opposite-chirality scalar pole is allowed. The cubic-ghost term of degree r² cancels and the r³ term is then a level-two, not level-one, output. In the positive-h continuation this reasoning is only a free primary expansion in fixed labels and common maps. We do not move an off-shell PCO by BRST here. It does not compute a corrected interacting charge, deformation of the physical coordinate maps, or a hard subtraction derivative.

## 5. Explicit next-level obstruction in a general affine node chart

The level-one result does not imply a full exterior-state equality. Independently replace Y by Z_k=c∂^kξ e^-2φ (k≥1) in the node's affine chart. The NS formula before contour averaging is proportional to
```
(k+1)! E/[4(y−a)^(k+2)] − k! ∂[E/(y−a)^(k+1)]/4
= (k−1)k!/2 · [−(u−a)(v−a)(u−v)^3] (y−a)^(2−k).
```
The affine X0 contour extracts the constant; for k=1 it vanishes identically, k=2 gives the first-level result, k>2 gives zero in this selected test. The R surviving η branch instead gives directly
```
N_R(Z_k)=k!/4 [(v−a)^(1−k)−(u−a)^(1−k)]
```
at coincidence, by the ratio to the evaluated Y pair. For k=3, u=0,v=1,a=−1, this is −9/8 per internal spin and −9/2 summed, whereas NS gives zero. Hence some level-two exterior component of the ordinary strip really survives in that actual affine node chart. This test uses an allowed small-Hilbert descendant and not a low-energy amplitude. Its complete BPZ pairing with the marked inner cell is not evaluated. It need not survive a change of the exterior PCO section including its interfaces.

There is no contradiction with using the symmetric output coordinate to derive the first-level state. In that special symmetric output chart at h=0 the NS ghost difference has odd powers of r, and the first-order trace of the mixed matter identity is zero; the R η/φ difference is also odd after the trace. An asymmetric affine node chart after BPZ inversion generally puts the two punctures at a nonzero midpoint. Moving that midpoint is not a common translation of the whole amplitude with the same X0 at the node: [b0,L_-1] is nonzero and X0 depends on the local coordinate. At the first nonzero level we could safely use the homogeneous coefficient; at higher levels these induced terms matter. The k=3 calculation is direct in its own affine chart and cannot be erased by coordinate choice without computing the compensating terms.

### Entire level-two ordinary output and a marked inner vertical test at coincidence

We can go one level further at h=0 without enumerating the Gram matrix. Keep the actual affine node chart at a and transform by BPZ inversion: the insertions have output coordinates \(p=-1/(u-a), q=-1/(v-a)\), with midpoint \(m=(p+q)/2\) and half-difference \(r=(p-q)/2\). In a symmetric centered expansion the traced NS matter pair has no level-one identity descendant: its equal φ charges give none, the two dotted spin weights sum to zero and the bosonic twist pair has no single current. The next asymmetric term at level two is therefore the first derivative of the level-one undecorated operator at its midpoint m. Apply b0 about the actual node origin *before* discarding this translation. With \(E=e^{-2\phi}\),
\[
 b_0\{c\partial c\partial^3 c E\}(m)
 =-c\partial^3 c E-m c(\partial^4c-2\partial^3c\partial\phi)E+O(m^2).
\]
For the two additional X0 contractions, write derivatives as primes and normal-order all products. The first uses b(y)c⁽⁴⁾(0)=24/y⁵ and the φ factor y⁴; the second uses b(y)c⁽³⁾(0)=6/y⁴ and the extra contraction e^{2φ(y)}φ′(0)=2e^{2φ(y)}/y plus the normal product. SWY's two ghost terms give
\[
\begin{aligned}
 X_0(c c^{(4)} E)&=-c(9\eta''+24\eta'\phi'+6\eta\phi''+12\eta(\phi')^2),\\
 X_0(c c^{(3)}\phi' E)&=-c\left(\tfrac92\eta''+15\eta'\phi'+3\eta\phi''+9\eta(\phi')^2\right).
\end{aligned}
\]
The matter term is suppressed by the second-order φ zero (the additional φ′ contraction removes at most one power); the c∂ξ term has no pole and repeated c kills its constant. The combination in b0 therefore yields \(-6m\phi' U_1\), while the constant part gave \(+3U_1\). The NS level-two output relative to its level-one coefficient is \(-2m\phi' U_1\).

For the R ghost branch after the spin trace, the η/φ difference about the midpoint is odd in r and has no quadratic term. This follows from interchanging the two conjugate spin-φ exponents; the common twist identity has no first-order matter current. The b0 of the two-c product gives \(2r[c(m)-m\partial c(m)]+O(r^3)\). Expanding to first order in m therefore gives \(c(0)+O(m^2)\) for the c part and \(K(0)+mK'(0)\) for the remaining factor, \(K=\eta'+\eta\phi'\). Relative to its level-one coefficient the R traced level-two term is \(m c K'\). Since the level-one coefficients cancel across the sectors, the complete ordinary mixed-ground level-two output is proportional to the single combination
\[
 V_2=c\left(K'+2\phi'K\right)
   =c\left(\eta''+3\eta'\phi'+\eta\phi''+2\eta(\phi')^2\right).
\]
If the total NS level-one coefficient in the D352 normalization is C_NS, the residual is \(-m C_{NS} V_2\). No other level-two operator appears in these traced, unstretched expansions: in the symmetric center both differences start at r, the level-two absent there; the translation gives the displayed terms, including the noncommutations of b0 and X0. This is not a claim at positive h, where the traced R momentum branch now starts at this level.

In projective coordinate changes V2 transforms as weight two. K transforms as a weight-two operator (η′ and ηφ′ anomalies cancel); K′ acquires +2f′f″K and 2φ′K acquires −2f′f″K. The normal order subtraction in the φ′φ′ product is projectively invariant (zero Schwarzian). This argument uses a projective map, as required here, not an arbitrary nonlinear off-shell vertex map. The first-level normalization check gives C_NS=2r: the total NS Z2 evaluation is −4r and the U1 BPZ test is −2. The BPZ pairing of V2 with c0Z3 below is +12, so the residual gives −24rm. This is exactly the direct finite affine chart value \(6[(v-a)^{-2}-(u-a)^{-2}]=6(q^2-p^2)=-24rm\) from Z3 above. It is a nontrivial check of the relative massive-state coefficients and not an extrapolation from one matrix element.

Now test this complete V2 direction against the same actual marked inner vertical wall as D352 (with the node at infinity, seam a, χ at fixed v, λ at mobile u, images z=a+t,w=a−t). Use \(P(X)=-\sum_i q_i/(X-b_i)\), where \((q_i,b_i)=(-1/2,z),(-2,w),(-1/2,u),(1,v)\); thus \(P(X)=2/X+P_1/X^2+P_2/X^3+\cdots\), \(P_j=-\sum_i q_i b_i^j\). For an η contraction with ξ(b) put \(A=1/(X-b)\). The V2 operator in the X coordinate gives the kernel
\[
 A''+3A'P+AP'+2AP^2.
\]
The c triple contributes X² and the weight-two inverse map contributes X⁴. The coefficients of X^{-3},X^{-4},X^{-5} in this kernel are independent of b, so disappear from differences of ξ or differentiated ξ. The finite polynomial (up to a b-independent term) is
\[
 K_2(b)=2b^3-3P_1b^2+(2P_1^2-P_2)b.
\]
As a check of its BPZ normalization, put all φ charge −2 at zero; then P_1=P_2=0 and the third derivative of K_2 gives +12, as used above. On the marked vertical wall the two-η determinant is
\[
 G_2=f(v)K_2'(w)-\frac{K_2(a)-K_2(w)}{(v-w)^2}.
\]
Multiply by the same \(S=(v-w)^2/[(z-u)(u-w)]\). The first ordering is
\[
 SG_2=-\frac{t^2[a^2-at-au-av+2t^2+tv+uv]}
 {2(v-a)[t^2-(u-a)^2]} .
\]
Its reflected subtraction is
\[
 \boxed{(SG_2)(t)-(SG_2)(-t)=-\frac{t^3}{t^2-(u-a)^2}.}
\]
This is a nonzero response of the **complete** level-two exterior direction to a particular actual inner vertical subcell at coincidence in the asymmetric affine chart. It is multiplied by the ordinary strip level-two factor and the exterior coefficient −2rm in D352's normalized ordering, with the inner spin/PCO/orientation factors still stripped. The absolute physical annulus has not been assembled: there is no equality between these stripped factors and every adjacent cap. On the allowed collar t=iε, |u-a|≥√ε its inner integral is again O(ε^{5/2}), and the exterior level-two strip has two powers of its small coordinate scale. This excludes a constant from this selected shrinking collar but does not bound the entire nested corner or all other projected levels. It confirms why the level-one cancellation alone is insufficient.

## 6. Decision and remaining inputs

The total projected first massive ordinary connector, including its full inverse-state contraction, vanishes in the stated fixed triple. In this sector the potentially nonzero level-one inner wall is removed before pairing, rather than by an assumed cancellation of its unknown absolute primitive. The complete level-two direction and its nonzero marked inner vertical test in the asymmetric affine chart prevent extrapolation of this result to the infinite massive tower; other mixed self-sew levels, raw boundaries and exceptional algebraic terms are not included. No global uniform remainder, quantum external antifield term, or relation to physically saturated S0 follows. Translating this local result to an invariant first-h coefficient needs the same source and gauge-volume calibration as D349 NEUTRAL and D351 WARD(5). Even if the free projected continuation in §4 is maintained, physical S0 contains the compact annulus and all other partitions, with a shared hard subtraction. No specialist has checked this derivation.

Run check_d354_pairing.py for independent series, BPZ coefficients, inner trace shapes, chirality trace, first-level cancellation, and the next-level obstruction. It checks arithmetic and Wick powers, not the source pushforward or full quantum cycle.

**Independent follow-up review.** A fresh reader recomputed the translated b0 ghost terms and X0 coefficients, including the extra φ′ contractions, and independently recovered the BPZ normalization and sign by the Z3 test. Symbolic normal-ordered expansion of the inner kernel gave exactly the displayed X⁻6 polynomial, with lower terms independent of b, and the reflected determinant. This supports the whole projected level-two exterior direction and one tested inner vertical subcell at coincidence in the fixed asymmetric affine node chart. It does not compare the other elementary faces or positive-displacement complete level-two state. No specialist review.
