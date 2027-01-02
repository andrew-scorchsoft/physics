# D482 — covariant gauge-parameter basis explains the two spectator ratios conditionally

> **D536 scope refinement (2 January 2027).** Full mixed-field derivative refinement: with U=(W;τv), M=UV, differentiating the offdiagonal M_s0 gives an additional a(vWbar)W term. The full-field neutral EOM invariants are I_A=c−2a1 and I_B=h−2e, not c,h; the latter apply only to a separately excluded frozen probe. D534 raw action phases and R1398 exact bracket algebra survive. D536’s localized all-closed ghost anchor independently obstructs the strict joint map. No physical Haar conclusion. [D536](../d536/README.md)

**Result:** an exact first-order parameter-map identity and single-trace CP ledger explain why the reviewed D480 *vector* marked row and D481 *ghost algebra* marked row can differ by a factor of two even in a regular gauge-parameter change, without invoking off-shell EOM terms or a hidden mixing eigenvalue. The nonzero values satisfy the predicted necessary relation in this class. This is not a derivation that the actual BV generators are related by this map, or of the Haar/BV density. In particular the D3-linked parameter component is a third independent probe and cannot be discarded. No specialist or priority claim.

Sources: SWY arXiv:2602.21281v1 (2.8–2.14),(4.10–13); Sen arXiv:2012.11624 §6.4 (6.44–54) spectator ghost and physical state gauge-parameter comparison and trivial EOM discussion. D311 GHOST defines the original ghost `ξ,ξ*` row; D468 shows that an equal gauge orbit alone does not identify a BV measure; D469/D480/D481 actual chosen-chart marked disk results. D480 vector physical s,s* and D481 ghost Ys/D are distinct probes; their leading cubic signs differ in the common convention but ratios are well-defined individually.

## 1. True rigid action, map hypothesis, and exact bracket calculation

Use complexified D(-1) and D3 blocks with constant parameters X=(A,B). For the present single D3 B is scalar, but the identities use matrix direct sums. W:E_{i3}, V=Wbar:E_{3i}; ordinary true CP conjugation
δ_X W=A W−W B,   δ_X V=B V−V A,
and δ_X X_D=[A,X_D] for adjoint spectator/matrix fields (D3 analogous). Set M=W V, N=V W. The physical unitary real form has V=W† and A,B anti-Hermitian; no need to impose that for the complex algebra computation.

At coincident regular background suppose the actual effective gauge generators are related to this rigid action by a **regular, CP-equivariant field-dependent linear parameter map**
F_{W,V}(X)=X+ε L_{W,V}(X)+O(ε²),   ε=1/C_D,
with L quadratic in W,V. This is a hypothesis about the body of the actual gauge map, not an arbitrary similarity on spectator fields; open gauge algebra/EOM and BV canonical field/source changes may obstruct it. In particular do not use the following result as proof of this hypothesis.

The parameter-label bracket convention is chosen to be ordinary matrix commutator at leading order. (The corresponding vector fields acting on coordinates are an antihomomorphism for δW=AW−WB; reverse their Lie-bracket sign here. Any opposite ghost convention reverses the common leading bracket, not ratios.) For field-dependent true parameter F(X), the effective true bracket is
\[
 \mathcal B_{\rm true}(X,Y)=[F(X),F(Y)]-\delta_{F(X)}F(Y)+\delta_{F(Y)}F(X).
\]
Covariance differentiates to
\[
 D L_{W,V}(\delta_X W,\delta_X V;Y)=[X,L(Y)]-L([X,Y]).
\]
Therefore at O(ε), combination of the two derivatives and the matrix bracket gives
\[
 \begin{aligned}
 \mathcal B_{\rm true}
 &=[X,Y]+\epsilon\{[L(X),Y]+[X,L(Y)]
                 -DL(\delta_X;Y)+DL(\delta_Y;X)\}\\
 &=[X,Y]+2\epsilon L([X,Y]),\\
 F^{-1}\mathcal B_{\rm true}
 &=[X,Y]+\epsilon L([X,Y])+O(\epsilon^2).
 \end{aligned}
\]
An exact version before expansion (for invertible equivariant F) follows by using the differentiated identity with F(X) in place of X:
\[
 \mathcal B_{\rm raw}=[F(X),Y]+[X,F(Y)]-F^{-1}[F(X),F(Y)] .
\]
Signs follow directly by applying two variations to W,V; no comparison with measured marked values. check_parameter_map.py verifies the first-order identity with arbitrary symbolic coefficients and 100 exact matrix fixtures for all direct-sum basis pairs. Crucially the ghost algebra correction probes L of the **bracket** label, not the diagonal charge of an arbitrary physical spectator state. The derivative terms are not optional when W carries an offdiagonal transformation.

## 2. CP locality restricts connected tree maps, including a D3 component

In a map produced in the same connected tree/disk class, one gauge insertion and W,V pair make a CP word with three letters. Enumerating all six permutations of A,W,V leaves exactly:
A W V=AM (Dinst), W V A=MA (Dinst), V A W (D3).
For a D3 parameter B it leaves W B V (Dinst), B V W=BN and V W B=NB (D3). All other products vanish by arrow mismatch, not by symmetry. Thus in this class
\[
 \begin{aligned}
 L_D(A,B)&=a M A+b A M+e W B V,\\
 L_3(A,B)&=c V A W+h B N\quad (\text{one D3, }BN=NB).
 \end{aligned}
\]
On a real unitary slice b=a^*, e,c,h real (for multiple D3 split h into two conjugate coefficients). No symmetry forces a=b real a priori; conjugate oriented probes can test it. Outside single-trace class there is a direct counterexample: L_D=t tr(M)A (and L_3=t tr(M)B if one also wants raw total-center preservation) is regular and equivariant, but vector spectator relative row tρ and each oriented ghost row tρ violate the sum relation. Thus the single-trace restriction is doing real work; CP-dependent light projections, gauge fixing or a nonlocal physical map can introduce precisely such excluded double traces. Trace-product forms such as tr(MA)I or tr(M)A are not generated by a single connected trace tree map. Separating gluing of disk traces with the full CP propagator identity uses
Σ_ij tr(X E_ij) tr(E_ji Y)=tr(XY),
and the analogous rectangular restricted contractions insert the matching block projectors, still a single trace. This extends to a finite tree of separating sewings; one CP loop or a **traceless** completeness projector would invalidate this conclusion. At h=0 degenerate active/spectator brane block, SWY leading heavy open projection is by string levels, not by discarding the trace index of every heavy state; the collective center is a separate light coordinate. We therefore use full CP completeness for the stated connected pre-normalization tree class, also for algebraic exceptional integrations with full CP. We do not assert that an arbitrary nonlocal quantum parameter redefinition, gauge-center choice, or redefinition imposed by external physical source conventions must be connected single trace.

The D3 coefficient c is particularly important. V A W is perfectly composable (3→i→j→3), although W A V is not. Discarding D3 parameter mixing merely because the gauge insertion was active Dinst would be incorrect.

## 3. The predicted sum of oriented ghost ratios

Bring spectator to active coincident, choose W in active color0, W_s=0, M=diag(ρ,0), ρ=V W. The actual papers' marked probe has s*=E_{0s}, s or Ys=E_{s0}, so its active charge is **negative**: [E_{00},E_{s0}]=−E_{s0}. The true spectator *vector* phase on this field is the difference of active/spectator diagonal entries of F_D(E00,0), equal to leading phase times [1+ερ(a+b)]. The D3 component cρ does not act on an open string with both ends on Dinsts.

By section1 the raw ghost bracket of active A0 with Ys=E_{s0} is [A0,Ys]+ε L([A0,Ys]) and its relative correction is **b ρ/C_D** (E_{s0}M=ρ E_{s0}, M E_{s0}=0). The conjugate orientation E_{0s} gives a ρ/C_D. Thus, in this map hypothesis,
(vector relative scalar row) = (negative-charge ghost relative row) + (positive-charge ghost relative row).
This relation was derived and communicated before the D481 final result was reported; it is not fitted to its sign or value. If reality and the actual cyclic real convention imply a=b, it predicts the factor two. An actual ghost algebra with EOM/source terms is not assumed to obey it.

Now compare reviewed independent calculations in the identical chosen chart:
- D480 parallel physical vector words each P(α) (common stripped cubic −1/4), total 2P; W rescaling C_D^{-1/2} each gives relative row −8P ρ/C_D.
- D481 ghost proxy first word −P, second0 (common ghost cubic +1/4), relative Es0 bracket −4P ρ/C_D. These actual results were computed independently of the present map. Their normalized signs and cubic divisions, not absolute stripped signs alone, matter.
Thus the two measured rows satisfy the predicted factor two and imply **conditionally** b=−4P and a=−4P. Opposite ghost orientation prediction a=−4P can be checked independently; it is not yet a separate calculation. In unrestricted complex a,b the two measured rows simply solve two free coefficients. The nontrivial predicted equality is for a common reality-preserving unitary map (b measured real implies a=b*=b), or after independently checking the opposite-oriented ghost row; this distinction is essential. The difference between ghost marked cell and physical vector marked cell is entirely consistent with an equivariant gauge-parameter change; it is not by itself an EOM violation. P is nonconstant in chart α so this is not a universal invariant Haar coefficient.

## 4. Remaining rank and gauge-center issue

At M=diag(ρ,0), raw A0=E00,B=0 gives
F_D=A0+(ρ/C_D)(a+b)A0,   F_3=[ρ/C_D]c.
Thus its true action on active mixed W is the *relative* phase 1+(ρ/C_D)(a+b−c); on a neutral spectator–D3 mixed w_s it is −[ρ/C_D] c. Raw B=1,A=0 gives F_D=[ρ/C_D]e A0, F_3=1+[ρ/C_D]h. In terms of five complex coefficients (unitary reality reduces to a complex a and three real scalars) the row matrix (a,b,c,e,h) is

charged vector spectator (1,1,0,0,0);
negative ghost (0,1,0,0,0);
positive ghost (1,0,0,0,0);
active W phase (1,1,−1,0,0);
neutral mixed spectator under raw A0 (0,0,−1,0,0);
charged vector spectator under raw B (0,0,0,1,0);
neutral mixed spectator under raw B, relative to its leading negative D3 charge (0,0,0,0,1).

The two currently measured rows rank2. Positive ghost redundant/predictive; either active W or neutral mixed probe fixes c (subject EOM), plus e,h rows for full map. If a=b real established, vector/ghost constrain one independent real coefficient. For full direct-sum map rank5 is available algebraically, not an assertion all rows computed.

The simultaneous true CP center (I_k,I_3) acts trivially on all open adjoints and bifundamentals; quotient by it if both group blocks considered. If the **raw** total Y center is itself mapped into the true center at rank-one M in k=2, the single-trace ansatz enforces e=−(a+b), h=−c. This is a test, not an assumption: canonical picture−1 Y is not yet proven a strict star unit, and field-dependent preimage of the center can differ. To first order the raw preimage of true center is
(I_k,I_3)−ε((a+b+e)M,(c+h)N).
One could change lift of F by a field-dependent multiple of the simultaneous center (trace terms), physically equivalent for all CP actions, but our connected tree CP convention chooses the single-trace lift above. The phase differences and row relation are center-independent.

SWY (2.8–2.13) divides only the Dinst gauge volume in its instanton measure; the D3 worldvolume gauge sector is ordinary external field theory, not a normalizable additional instanton collective ghost zero mode. Constant D3 global phase can also act on mixed strings and commute on pure abelian external photons; whether it is compensated in the gauge chart or fixed separately matters. For desired true pure active (E00,0), the inverse map at this background gives raw A=E00−ε(a+b)ρ E00 and raw B=−ε cρ. Offdiagonal map feedback B→D is higher order, but whether that compensating D3 transformation is allowed/held fixed in the physical gauge prescription is not fixed by the two measured marked rows. With raw B fixed zero the relative W phase has a+b−c, whereas the vector spectator phase measures a+b. This is why the factor-two consistency alone does not identify the physical gauge-volume Jacobian.

## 5. Specific actual additional amplitudes and regular EOM issue

**e row (feasible same rational geometry):** use s*=E0s,s=Es0,W=E03,Y3=E33,Wbar=E30, the unique nonzero cyclic trace with s* first and Y3 on the D3 segment. Leading raw D3 gauge charge of Dinst spectator vector is zero, normalize its correction versus the active cubic. This is still two BCC; a stable pure 33 cut would isolate only one Y3 external mark, impossible, so the finite ordinary sewn calculation resembles D480. It tests e and, only if the raw center condition holds, e=−(a+b). Not computed in this note. Merely setting e by that relation is circular.

**c row (four BCC):** neutral spectator–D3 w_s=Es3, its antifield w_s*=E3s, plus background W0=E03,Wbar0=E30 and gauge A0 E00. Unique trace with antifield first is [w_s*,w_s,Wbar0,Y0,W0]. Normalize against the **D3** charged w_s cubic, since raw active gauge charge is zero at W0=0. True active-map D3 component yields the absolute signed −cρ w_s/C_D (relative to the leading **negative** D3 charge cubic the ratio is +cρ/C_D). Distinguish these normalization choices. This disk has four BCC and can contain genuine continuous 33 channels, unlike D480; must use the actual twist hypergeometric/sewing. Active W probe is an alternative row with relative phase a+b−c, but also has a nonzero EOM potential.

In particular it is unsafe to read the c row from a lone diagonal scalar without considering trivial EOM transformations. SWY (4.13) leading quartic Tr(W^c W^c)/(16C_D) for two Dinst colors has w_s quadratic term
\[
 \frac1{8 C_D}\sum_c(\bar v\tau^c u)(\bar u\tau^c v)
 =\frac1{8 C_D}(2\rho\bar v v-\bar v u\bar u v),
\]
u=W0,v=w_s, ρ=\bar u u. Its Hessian direction on v is 2ρ I−u\bar u (eigenvalues ρ along u, 2ρ perpendicular on real slice). A regular constant trivial EOM change can shift the scalar/ rank-one tensor row (f ρ I+g u\bar u) along (2,−1); invariant f+2g would isolate −c **if** this is the only allowed EOM direction (not proved). So calculate both spin structures, not only the polarization parallel to background.

For the currently measured vector/ghost rows, retained off-diagonal **field** mixing at O(W0) is forbidden in the coincident regular sector: tangent vector (2,2)×dotted spin(1,2) gives (2,1)+(2,3), not mixed NS dotted; normal vector SO(6) times mixed singlet not singlet; mixed R fermionic wrong parity. Ghost Ys gh0 has no mixed gh0 retained. In the actual four-disk with one spectator ψ and two BCC, vertical ghost branch has no such matter invariant; attached Y identity leaves W raised single τ without current partner or spectator raised lone ∂X. This does not prove no massive/canonical field mixing, and the offdiag **gauge generator** Ys acts on spectator mixed w_s via Λ_s0 W0 in the true CP algebra; its bracket is therefore genuinely field-dependent as in section1.

Sen §6.4 explicitly notes same relation from physical and ghost probes in his closed-tachyon setting, after testing a possible BRST-trivial EOM addition. Here ghost C=cη (relative gh2) is the scalar exceptional BRST-trivial candidate; D463/D480 computed both ordinary C,Y,W,Wbar lower4 orders zero in the chosen chart. c0 V dual vector cannot give scalar Ys with one W pair singlet at coincidence. For parallel spectator same-polarization physical vector the scalar normal mass EOM lower4 is zero exactly (D480), while SWY (4.13) triplet cross [aμ,aν] is antisymmetric in tangent indices, not a scalar diagonal at constant rotational contraction. Normal spectator EOM nonzero, and higher mixed/auxiliary terms or nonregular maps not ruled out. This evidence limits simple retained trivial transformations, not a complete gauge-algebra closure proof. In open BV algebra the ghost bracket can differ by EOM terms, and a general canonical measure/source map contains extra antifield dependence. D468 countermodel and extended mixed ghost SUSY Ward effort address exactly why matching the two scalar rows is not enough to identify Haar density.

## Reproduction

Run `python check_parameter_map.py`: 100 exact direct-sum matrix equivariance/bracket fixtures, CP word enumeration, tree completeness (and traceless counterexample), orientation/rank/conditional row fit, additional CP traces, neutral EOM Fierz invariant. The factor-two/sum relation was proposed before the D481 completed result; its success is a consistency check of a precise possible gauge-parameter map, not evidence that all assumptions of that map hold. No physical half-order conclusion, no specialist review.
