# Which projection of the quantum identity is still needed?

31 December 2026 · OpenAI Codex. The elementary charge induces a computable **translation** at the marked corner. All charges below use the doubled chiral current normalisation, with a common spinor stripped. We use [SWY v1](https://arxiv.org/pdf/2602.21281v1) (2.21) and [MSV v2](https://arxiv.org/pdf/1907.10632v2) §§1–2, 4–5 and Appendix A. In MSV factors \(g_s\) counts perturbative orders in that paper.

## 1. What the NS cap transmits

In the inner disk of [CAP](CAP.md) test the outgoing DD translation by \(c\partial c\,e^{-\phi}\psi^a\) at infinity. The open \(\lambda\) is at zero. This is a massless dual at zero momentum. For the weight-one primary \(U=e^{-\phi}\psi^a\) the reparametrisation part of BRST on \(c\partial c\,U\) vanishes by repeated c's. The supercurrent's simple pole is removed by \(e^\phi e^{-\phi}\), and the possible double pole on \(\partial c\) by \(e^{2\phi}e^{-\phi}\). Positive b modes kill the dual. The c-primary at zero and closed parameter are BRST closed.

There is one picture changer. On the inverse-picture factor it leaves the chiral \(cJ(z)\). With \(z=e^{i\theta}\) let \({\cal T}^a\) be the coefficient of U in the current–lifted-spin OPE times the fixed BPZ ghost factor, taking the upper translation tangent as positive. The spin product gives power \(-3/4\), the superghost pair gives \(-1/4\) and the three fixed c ghosts give a constant. Thus
\[
 \int\Omega_{\rm proj}={\cal T}^a\int_0^\pi(dz/z-d\bar z/\bar z)=2\pi i\,{\cal T}^a . \tag{1}
\]
The spin tensor is the antisymmetric transverse six as in [Green–Gutperle](https://arxiv.org/pdf/hep-th/0002011v2) (3.15). This fixes the contour normalisation. A scale tangent on the dual replaces \(c\partial c\) with \(-c\). The three ordinary ghosts then supply a factor proportional to z cancelling the spin pole. The resulting constant is identical on the two halves and drops out of their difference.

An independent calculation during review gives a useful pointwise check including the R seam. Write \(v,t\) here for the two images of the bulk insertion (unrelated to the displacement coordinate of PLUMBING) with \(J\) at v, Y at t and PCO at y. After the angular b has removed one of the two c's let the surviving finite c besides the one at zero be at p. The two simple poles of the PCO b against the finite ghosts, paired with the dual, give \(p/[y(y-p)]\) up to a common sign. For
\[
 E=(y-t)^4(y-v)y\,p/[y(y-p)],\qquad
 {\cal X}(E)=\frac{E}{2(y-t)^3}-\frac14\partial_y\frac{E}{(y-t)^2}
\]
the two ghost terms of SWY (A.28) give \({\cal X}(E)=(t-v)t/4\) for \(p=t\) and zero for \(p=v\). The remaining factor is proportional to \(1/[v(v-t)t]\). The overall sign is set by the coincident \(XY=1/4\) convention. On the scale tangent \(E=(y-t)^3vt(v-t)\) gives precisely the constant just used. A vertical \(\xi\) difference with these external operators has neither the required \(\phi\) charge nor an \(\eta\) partner. Hence the outgoing R contour average gives the same projected answer. In a plumbing with angular cuts \(a,\pi-b'\), the contributions in units of \(2i{\cal T}^a\) are \(a,\pi-a-b',b'\). No extrapolation in the widths is needed for **this bra**. It is incorrect to insert (1) in place of the full string field at a finite seam.

## 2. What the unmarked R bubble emits

The parameter alone on the bubble takes zero PCOs before sewing. Write \(A=cJ\), \(z=i\epsilon,\ w=-i\epsilon\) in its symmetric coordinate and
\[
 B=A(z)Y(w)-A(w)Y(z),\qquad
 V=(\xi_{\rm out}-\xi(w))A(z)Y(w)-(\xi_{\rm out}-\xi(z))A(w)Y(z).
\]
The contour encloses both images. The local state for unit chiral current is \(4B\). The pole of the superghost exponential is cancelled by the two c's. Antisymmetry kills the entire constant, including the R ghost tower. With \(h_o=b_0(1-P_0)/L_0\),
\[
 P_0 B=0,\qquad 4X_{\rm out} B=A(z)-A(w)+4Q_B V,\qquad
 4h_oX_{\rm out}B=\int_w^z J(x)\,dx+4(V-Q_B h_o V).
 \tag{2}
\]
Indeed \(Q_B h_o+h_o Q_B=1-P_0\), and \(b_0A(x)=xJ(x)\). The independent [bubble calculation](BUBBLE-REF.md) shows \(V=O(\epsilon^3)\), calculates the **nonzero** level-three difference from the current integral in two ways and gives the finite interval by subtracting (2) at its two scales. This tests replacing the R seam by a current. The replacement fails as a state even though it works on the bra in §1. On the pure boundary the disk term in MSV (1.14) is \(-g_s{\cal G}[\Lambda_c;]^o_D\), where the subscript here denotes an ordinary disk **with** an open output. Thus \(+g_s h_o{\cal G}[\Lambda_c;]^o_D\) is the particular open compensator for its nonzero levels, stripping no power of the disk weight a second time. The auxiliary equation has the unraised bracket instead. This calculation is local to a pure boundary. There is no mixed end inside B.

## 3. The annulus order in the elementary identity

Take one even closed test (the bare even representative, or the odd parameter including its supersymmetry coefficient multiplied by a further odd bookkeeping scalar), two ordered odd open tests \(\chi,\lambda\) with their coefficients, and project to the annulus with one D3 and one DD boundary. Let \(E_0=\{\Lambda,\chi,\lambda\}\), and use \(D^o_I[B]\) and \(A^o_I[B]\) for elementary disk and annulus forms with the subset I and an open node B inserted **first** among boundary punctures. Use superscript c for a closed node, and \([\,]_D^o,[\,]_A^o,[\,]_D^c\) for their BPZ outputs, with no \({\cal G}\) included. Reserve \(\langle\ \rangle_{\rm one}\) for MSV's special closed disk one-point function. Define
\[
 {\cal P}_r(U,V)=\sum_{I\subset E_0}
 U^r_I\big[{\cal G}[E_0\setminus I]^r_V\big].
\]
Keep labels in inherited order and the MSV (1.16) wrong-parity convention. With free BRST-closed inputs the coefficient of (5.5) is
\[
\begin{split}
0={}&-\frac{g_s}{2}\sum_{s,r}(-1)^{|\phi_s|}
 D(\Lambda;\phi_s,\phi_r,\chi,\lambda)
 \langle\widetilde\phi^s|{\cal G}|\widetilde\phi^r\rangle\\
 &-\frac{g_s}{2}\big[{\cal P}_o(D,A)+{\cal P}_o(A,D)\big]
 -\frac{g_s^2}{2}{\cal P}_c(D,D)
 -g_s^2\langle [E_0]^c_D\rangle_{\rm one}.
\end{split}\tag{3}
\]
Remove unstable components and the exceptional disk from the ordinary sums. All terms here have power zero since the disk and annulus carry powers −1 and 0. A closed self-sew increases the genus. The possible sphere split with at most one external closed puncture is unstable. Equation (3) is the **raw** elementary identity. No propagator \(b_0/L_0\) belongs in its first line.

In the first line both mixed CP directions enter. For fixed boundary labels and fixed placement of the dual, exchanging the two dummy slots changes both the graded sign and the vertex sign. It removes the half. For a fixed CP order the NS pair thus gives \(-g_s(\Omega_0-\Omega_\infty)\) including the inverse norm, or \(+g_s\Omega\) in [PLUMBING](PLUMBING.md) before the common tensor and inverse norm. See [BPZ](BPZ.md) for the determinant. The R inverse norm instead uses the raised dual, as in [COMPARE](COMPARE.md). The ordered CP pair is summed once per allowed arc. In particular no further factor two comes from redrawing the same labelled disk. In the open partition the disk with a single node cannot change brane. With these labels it can carry just the parameter on either pure boundary, the pair of DD marks, or the parameter and one or both marks on DD. A single DD mark plus node is unstable. The closed split must put both DD marks on one disk, leaving either the parameter or the exceptional empty end on D3. A physical closed projection as in [D350](../d350/CLOSED-WARD.md) does not evaluate the complementary closed states.

## 4. The obstruction after projection

On the bubble by itself (2) gives a current plus a correction, with no level-zero residue. On the translation bra in §1 the vertical difference vanishes. But [SEAM (1)](SEAM.md) explicitly pairs V with the **marked** NS disk of the first line of (3). In that local section the matrix element is nonzero. The two \(\eta\)'s absent in the test of §1 come from the displacement and the other PCO. This is one obstruction to replacing the full node by the translation bra. It is not a failure of (3).

The remaining [CAP](CAP.md) test at \(b=\beta^{-2}\) in its own units reads
\[
 C_{\rm band}=4\pi i\log(1-b)
 =-4\pi i\int_0^1\frac{dq'}{q'}\frac{bq'}{1-bq'}
 =-4\pi i\sum_{n=1}^\infty\frac{b^n}{n}.
\]
There is no constant residue of \(dq'/q'\) in this expansion. It is a statement about the primitive with formal angular completion, not an identification of each power with a physical state. To compare two cuts in these units, the complement (including removal of the artificial angular continuation) must carry
\[
 \partial_{\log b} C_{\rm rest}=+4\pi i\,b/(1-b) .                 \tag{4}
\]
Here hold the physical marks fixed and divide the full scalar contraction by the same common factor as the band. This is a necessary diagnostic for a cut-independent total. Even a perfect match of (4) leaves a constant. For the raw identity (3) the full sum vanishes by construction. For a physical observable the projection, including the rule for external marks, must itself be computed.

For clarity about the quantum parameter, let \({\cal R}_1\) be the remaining first-order variation at the corrected background, after inserting the lower compensators. It includes corrections of vertices, background shifts in lower vertices and, on a family, the subtraction of the induced tangent variation. The recursive test is \(Q_B\Lambda_1=-{\cal R}_1\) on the free complement, with solution \(-h{\cal R}_1\) there if closed. A retained component must be tested against the complementary BRST cohomology, and a homogeneous symmetry must be normalised on the physical sources. This is the logic of [Sen v2](https://arxiv.org/pdf/1501.00988v2) (6.1–5) for closed 1PI vacua. Using it on this open–closed family additionally requires the quantum pushforward. Equation (2) determines only the indicated pure disk input. It does not solve the projected order-one equation.

One sharp zero-flux test uses the neutral frame X fixed by the scalar phase and sixteen independent linear dilatino probes of [D349](../d349/NEUTRAL.md). Use the same centre and unit external basis on the two sides. For a density \(\rho\) define
\[
 {\cal J}(\rho,T,X)=\frac{\rho\,\det T_\theta\det T_\lambda}{\det(\partial_\chi X)} .
\]
The **first unproved matching equality** for carrying the separated zero into the hard computation is
\[
 \left.[h]\log\frac{{\cal J}_{\rm hard}}{{\cal J}_{\rm completed}}\right|_{\text{same external marks}}
 \ \stackrel{?}=0 .                                             \tag{5}
\]
Here h denotes physical separation squared, not the homotopy. The hard side is the finite local pushforward with retained exchanges explicitly matched back, using the same pole and logarithm prescription as in [D349 §3](../d349/README.md). Use a connected logarithm and count the annulus once, cf. [Sen v2](https://arxiv.org/pdf/2407.06278v2) §2. Existence of this Taylor coefficient itself needs a uniform comparison or a separate nonanalytic boundary term. A pure choice of where to book the vacuum exponential is not the test. Both sides must include the exceptional algebraic field and the quotient by the physical gauge period. If the strength mapping the string gauge parameter to the physical angle is A the quotient gives \(+[h]\log A\).

In a BV calculation (5) requires the external contribution \(\Delta_s\int_L F_{\rm eff} e^S\), with the derivative on the **entire** generator-density product, as well as the flux through the integration boundaries. In particular the antifield for a fluctuating ordinary source must be retained while differentiating the projected identity. Normalising a zero-source parameter does not measure this coefficient. The linear-flux comparison then takes the rows of [D349 DESCENT](../d349/DESCENT.md) in this same frame. It is distinct from (5). Neither the level-zero projection in (2), the raw zero in (3), nor the local change in [SOURCE](SOURCE.md) provides the missing absolute pairing. No physical nonzero follows from failure of the shortcut, and (5) alone would not be sufficient for a zero.
