# D518 — a finite soft-rank obstruction for the compact-spurion scalar seed on a wrapped M5

**Decision (bounded adjacent transfer test).** D362 already identified compact-direction spurions as a loophole in its strictly six-dimensional Lorentz-invariant local subvertex exclusion. At fixed positive torus area, the simplest six-point \(p^{12}\) local D-term with the compact mass to the fourth power in a scalar-primary seed can indeed give a nonzero \(p^8\) four-zero-mode forward trace under linear supersymmetry alone. But its complete Bose-symmetric scalar seed sector has two orbits. A homogeneous zero-mode transverse-scalar Adler identity forces the linear combination whose entire leading forward trace vanishes. In fact the leading nested-soft identity cannot be repaired by any further *polynomial prepotential* term with a positive power of an ordinary external spinor. This is a small local-algebra exclusion, not a classification of all compact M5 invariants or a determination of the D3 physical half-order. No priority or specialist-validation claim.

Andrew's steering was to ask whether the finite algebraic BV-classification approach has an adjacent use on other branes. We use a finite on-shell exterior-algebra and soft-component rank test here, rather than transplanting D502's zero-dimensional BV complex into the reducible chiral tensor/PST/κ gauge system. Prior bridges: D358–363, particularly D362 SUBGRAPH §3 (full Grassmann forward trace, scalar-pair seed) and its §5 compact projector caveat; D359 forward convention; D360 rational cut. Primary references opened: [Lin–Shao–Wang–Yin 1508.07305](https://arxiv.org/pdf/1508.07305), §§2.1–2.2, (2.12),(2.15) (local D-term supervertices); [Heydeman–Schwarz–Wen 1710.02170v3](https://arxiv.org/pdf/1710.02170v3), §5.6 (M5 scalar Goldstone soft limits); [Córdova–Dumitrescu–Intriligator 1602.01217](https://arxiv.org/pdf/1602.01217), Table 34 (six-dimensional Lorentz-invariant local SCFT deformations). Earlier actual M5 deformation cohomology: [Drummond–Kerstan hep-th/0412149](https://arxiv.org/abs/hep-th/0412149), unique first derivative deformation at the order considered there, not a classification of the present compact spurion. A bounded search for torus KK massive supervertex deformations did not identify a directly matching scalar nested-soft test; it is not a full priority search. We credit the standard SUSY and Goldstone tools, not claim their invention.

## 1. Fixed mixed sector and two scalar seeds

Use the abelian tensor multiplet, torus area strictly positive, four ordinary six-null momenta \(p_1,\ldots,p_4\) with zero compact component, and the six-null conjugate KK pair \(p_5,p_6\) with compact charges \(n,-n\ne0\). Four-dimensional Lorentz invariance remains but an actual compact metric projector \(P_T\) is now allowed. The quantity \(m_i^2=P_T(p_i,p_i)\) is a four-dimensional mass invariant in the fixed compact metric. In D362 conventions, a local polynomial D-term is

\[
 C_6=\delta^8Q\,\bar Q^8 G_6,
\]

where the polynomial prepotential has total momentum degree four and total Grassmann degree twelve, for degree \(p^{12}\). The projector permits \(m_5^2m_6^2=m^4\) at the strict forward hard pair even though the hard six-spinor plane has rank two. This defeats the old strict six-dimensional determinant argument before the scalar soft identity is imposed.

Use exactly D362's normalization \(B_{ij}=2\,\phi_i\cdot\phi_j\) in scalar on-shell superspace (here \(B_{ij}\) is a scalar bilinear, not the chiral tensor field). For the six-vector scalar invariant, Spin(5) invariant theory gives only pairwise metric contractions: an epsilon of rank five cannot contract six vector slots with no additional invariant vector. All six scalar slots are little-group singlets, and Bose symmetrization over the four ordinary labels and exchange of the two conjugate heavy labels leaves two orbits in the hard-pair-dependent seed:
\[
 A=\sum_{M\,:,(5,6)\in M}\prod_{(i,j)\in M}B_{ij},qquad
 B=\sum_{M\,:,(5,6)\notin M}\prod_{(i,j)\in M}B_{ij}.
\]
There are three and twelve pairings respectively. Full identical-leg exchange symmetry is realized before restricting labels by summing over distinguished pairs \(i<j\), each weighted by \(m_i^2m_j^2\), and classifying the pairings according to whether that distinguished pair is paired together. On this mixed sector exactly the \(5,6\) weight survives. These are **scalar-primary** seeds only; hard-only spinor polynomials multiplying hard fermion or tensor states are not counted.

In the forward normalization \(\lambda_6=i\lambda_5,\eta_6=i\eta_5\), set \(P_4=\sum_{M\text{ on }1..4}\prod B_{ij}\). Exact full hard Grassmann integration gives
\[
 \operatorname{Tr}_{56}A=10P_4,qquad
 \operatorname{Tr}_{56}B=8P_4. \tag{1}
\]
One can see the constants directly: \(\operatorname{Tr}B_{56}=10\), and \(\operatorname{Tr}(B_{i5}B_{j6})=2B_{ij}\) in the twice-normalized bilinear convention. For each ordinary matching of four labels in the second orbit one chooses either ordinary pair and either heavy ordering, giving four times two. The fixture also verifies all 148 ordinary monomials separately. Supersymmetry and the forward identification make the hard part of \(\bar Q\) a tangential Grassmann derivative, so after the hard state sum only the ordinary \(\delta^8Q\bar Q^8\) acts. Thus the linear-SUSY-only scalar seed \(G_6=m^4(aA+bB)\) gives a potential \(p^8\) forward trace proportional to \(m^4(10a+8b)\). The ordinary spinor fixture used in D362 has \(\bar Q^8P_4=105\), giving coefficients 1050 and 840 respectively before multiplying by \(m^4\delta^8Q_{ext}\). The trace is not forced to vanish by linear supersymmetry.

## 2. Ordinary scalar Adler obstruction

An independent local counterterm **after** fixing/subtracting the lower-order physical pole completions, in a flat transverse translation-adapted frame, must decouple when one zero-mode transverse scalar is taken to zero momentum. We use only vanishing at zero, not the stronger enhanced soft power. This is a homogeneous Ward hypothesis for that independent contact; we do not apply it to an isolated diagram whose missing lower-pole partners can enter the same identity.

Use indices \(0,1,2,3\) for the six-dimensional spinor basis \(e_a\), with the zero-mode plane split \(01|23\). A zero-KK null momentum has columns \(u\in\operatorname{span}(e_0,e_1),v\in\operatorname{span}(e_2,e_3)\). Define \(p=\lambda_1\wedge\lambda_2\). The massive pair is represented by
\[
 \lambda_5=(e_0+e_2,e_1+e_3),qquad
 \lambda_6=(-e_0-ae_2-be_3,e_1+ce_2+de_3),\quad ad-bc=1.
\]
The two compact components \(p^{01},p^{23}\) are opposite. Let the fourth zero mode have exactly zero columns; take \(u_1=e_0,u_2=e_1,u_3=e_0+e_1\), choose \(v_3=u e_2+v e_3\), and solve \(v_1,v_2\) so the sum of the first three cross-block momenta is exactly \(-p_5-p_6\). Thus this is on-shell complex conserving soft kinematics. A smooth approach with the fourth null momentum small exists by varying \(v_1,v_2\) (their upper spinors span the upper two-plane), retaining the KK charges. No inverse kinematic determinant is used in the polynomial amplitude.

Choose the all-scalar component with legs 1,2,3 top, legs 4,5,6 bottom in the ordinary on-shell Grassmann convention. With unit hard mass normalization as above, the \(\delta^8Q\bar Q^8(A,B)\) coefficients at leg 4 soft are:

| Hard spinor fixture (a,b,c,d;u,v), not coupling names | seed A | seed B |
|---|---:|---:|
| (1,2,1,3;2,−1) | 44688 | 111552 |
| (2,1,1,1;3/2,2) | 1505 | 4732 |

The determinant is 43577856. Hence no nonzero constant combination of the standalone \(m^4 A,m^4 B\) scalar seeds meets even both necessary ordinary Adler tests. This by itself would not exclude adding other derivative terms to repair the soft Ward.

## 3. Stronger nested limit: no soft-spinor repair of this hard-only trace

Take the same conserving family but now let the three ordinary nonzero columns scale by \(t\), the fourth remain zero and the two hard spinors differ from their forward values only by \(O(t^2)\). Specifically choose a traceless nilpotent \(2\times2\) matrix with entries \((a,b,c,d)\), satisfying \(a+d=ad-bc=0\), and put
\[
 \lambda_6(t)=(-e_0-(1+at^2)e_2-bt^2e_3,\quad e_1+ct^2e_2+(1+dt^2)e_3).
\]
Its compact charges are unchanged since \(\det(I+t^2N)=1\). The cross-block part of \(p_5+p_6\) is linear in \(t^2\). Using the zero-mode construction in §2 to cancel its coefficient gives exact conservation for all \(t\). At \(t=0\), this rational forward representative is related to the \(i\lambda_5\) convention by a determinant-one little-group change. For any fixed nonzero real torus charge, both complex compact components are nonzero. Build the same conserving test at that charge by rescaling the upper/lower spinor blocks; actual four-dimensional Lorentz basis changes then bring any generic hard momentum of that mass to a convenient frame. The determinant coefficients in the scalar-seed test acquire a common nonzero factor; this is a construction at the given charge, not a presumption that compact-direction rescalings are a symmetry of the action. This is a complex on-shell polynomial test at each fixed charge, not an assertion that the real loop contour has been evaluated.

A four-spinor determinant (the minor of one R-symmetry factor in \(Q^4\) or \(\bar Q^4\)) requires at least two soft columns, or enough *independent* \(O(t^2)\) changes of the two-dimensional hard column plane. Every such minor is \(O(t^2)\): exactly two soft and two hard columns can attain \(t^2\); three hard and one soft need a hard-plane deviation and are \(O(t^3)\); four hard require two deviations and are \(O(t^4)\). The full \(\delta^8Q\bar Q^8\) product is therefore \(O(t^8)\), uniformly for fixed hard data in this finite polynomial family. In particular **any additional polynomial prepotential term with a soft spinor is \(o(t^8)\)** on this family; it cannot cancel the coefficient at \(t^8\). Hard-only scalar coefficients analytic in hard momenta approach their fixed forward values, with deviations \(O(t^2)\). A soft-inverse or singular re-factorization of the supervertex is outside this statement.

Choose \(a=b=d=0,c=1,(u,v)=(1,2)\). The normalized ordinary columns are explicitly
\[
 (e_0,-2e_3),\quad(e_1,-e_2-2e_3),\quad
 (e_0+e_1,e_2+2e_3),\quad(0,0).
\]
For the component with legs 1,2,5 top and remaining bottom, the coefficient at \(t^8\) is
\[
 \delta^8Q\bar Q^8(A,B)\big|_{t^8}=(840,672).
\]
It follows that any contact of the stated polynomial class obeying ordinary scalar decoupling, whose hard-only leading prepotential consists of the two scalar seeds, must have \(5a_{seed}+4b_{seed}=0\) at each fixed hard forward pair. But (1) is proportional to precisely that functional. Consequently the hard-only scalar-primary spurion sector **cannot generate the target \(p^8\) single-forward local four-zero-mode insertion**, even if nonforward soft Ward identities are repaired by other strictly soft-spinor terms. The two stronger nonforward standalone tests in §2 are consistent with this, but not used for the nested conclusion. This argument does not require a classification of those subleading soft-spinor repairs.

## 4. Scope and next falsifiable target

What is excluded is a precisely specified slice of the local polynomial mixed-KK D-term ambiguity. It does not rule out hard tensor/fermion seed structures, different hard-only spurion contractions with non-scalar hard superspace states, a local supervertex without the stipulated polynomial D-term representation, or nonlocal terms/pole completions from compact-specific quartic subvertices. The latter must be subtracted with the actual nonlinear source/soft identities before applying the homogeneous scalar test. The actual quantum BV chiral tensor/PST/κ measure, heavy UV matching, and shrinking torus uniformity are not supplied. No conclusion about \(c_{1/2}\) follows.

A concrete future step, not done here, would classify every hard-only pair prepotential allowed by the hard tensor and spinor little-group representations with the four ordinary scalar slots. Form the matrix of its leading nested Adler components and compare its kernel to the hard forward state-sum functional. If there is a surviving nonzero trace, it specifies the missing compact UV matching observable; if not, it closes that larger local source loophole. This is the bounded use of an algebraic classification/hostile check, not a wholesale transfer of D502's finite zero-mode BV model.

## Reproduction and independent checks

Run `python -B check_scalar_spurion.py`. The exact test checks all 148 forward seed monomials, the 1050/840 ordinary derivative fixture, two exact conserving nonforward scalar rows and three exact nested paths/leading coefficients. A separate Dot reviewer independently derived the pairing trace factors and recomputed the leading four-spinor determinant coefficients on the nested path using D362's separate code; the nonzero rows and the ratio agree. No specialist has reviewed this.
