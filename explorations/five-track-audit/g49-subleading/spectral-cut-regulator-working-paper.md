# Spectral-cut bounds and regulator continuity for framed D-instanton matrix integrals

**Working manuscript — 2 January 2027.** Andrew Lee Ward, research direction and orchestration; drafted and checked by AI research agents. Not peer reviewed. This manuscript concerns a specified finite-dimensional real-cycle model and a conditional application to a D-instanton integral, not an unconditional statement about the open-string-field-theory integration cycle or a physical scattering amplitude.

## Abstract

Cubic commutator traces arise in supersymmetric matrix integrals whose nonnegative quartic action has commuting flat directions. We give a short spectral-cut proof of a sharp inequality implicit in the work of Alekseev and Petrov (2003), recorded explicitly by Monnier (2005). The proof also applies when just one of the three matrices is Hermitian and the other two are arbitrary complex matrices, with the same sharp constant \([k(k^2-1)/12]^{1/4}\). We do not assert priority for this extension or proof. We use the bound, together with a quantitative framed-matrix chart and Pfaffian estimate, to control the actual equivariant deformation before Gaussian replacement in Appendix C of *D-instanton Effects on a D3-brane* (SWY). On a prescribed corrected real Hermitian cycle with fixed charge \(k\), its complex deformation parameters admit a common integrable majorant on compact sets. Crucially, the mass terms affect only certain fermionic rows; their deletion costs leave strictly negative powers in all dyadic charts. This yields continuity when the deformation vanishes, and a scaled estimate when the quartic coupling changes simultaneously. Under the stated corrected-cycle and undeformed normalization hypotheses, the resulting limit is independent of equivariant parameter ratios; it generally differs from the known Jeffrey–Kirwan residue polynomial. The distinction does not determine the physical contour, the marked source transport, or the charge-one subleading scattering coefficient.

## 1. Scope, motivation and prior results

A standard obstacle in matrix integrals is that a positive quartic polynomial may vanish on a family of commuting matrices of unbounded size. A cubic perturbation cannot be regarded as small merely because it has lower degree. The relevant estimate must be in terms of the commutators and fundamental mass terms that are actually damped.

This issue is established in the literature. Austing and Wheater proved convergence and continuity under a Myers deformation of absolutely convergent pure Yang–Mills matrix models [1, §2, eqs. (2.2), (2.15)]. They bound a cubic commutator trace by the square-commutator action plus a constant. The sharp homogeneous inequality for three anti-Hermitian traceless matrices occurs in Alekseev and Petrov's representation-theoretic variational principle [2], as explicitly recorded by Monnier [3, eq. (3.2) in the journal version, eq. (4) in the arXiv version]. In Frobenius norms that statement is
\[
 |\operatorname{Tr}A[B,D]|^4\le
 \frac{k^3-k}{324}
 \bigl(\|[A,B]\|_F^2+\|[A,D]\|_F^2+\|[B,D]\|_F^2\bigr)^3.
\tag{1}
\]
Multiplication of the anti-Hermitian matrices by \(i\) and subtraction of their scalar parts transfers the statement to arbitrary Hermitian matrices. Independent positive rescalings make the three nonzero commutator norms equal; (1) is therefore equivalent to the product inequality below in the all-Hermitian case. The variational result also identifies the irreducible \(\mathfrak{su}(2)\) representation as the global minimizer of the corresponding cubic-plus-quartic action. These known facts are not discoveries of this manuscript.

Our argument was obtained independently before locating these sources. Its purpose here is to expose the short estimate needed for the application and to record its extension to two unrestricted complex matrices. The original 2003 chapter was not available in full text in our search. We have not established whether its proof or another source already covers this broader formulation. The recent Cartan-three-form and commutator norm estimates of Fox [4], for example, control a commutator by norms of its *inputs*, a related but different formulation. A bounded prior-art search is not a priority certificate.

The application below uses the real-cycle quartic control and dyadic Pfaffian estimates in the repository's G49 Theorem B [5] as explicitly stated hypotheses. The local sign corrections and coefficient normalization must also be retained. This is not a replacement for their independent verification. It extends the rank-two actual-regulator analysis [6] to every fixed rank, with the all-rank details in the companion D440 investigation [7].

## 2. Sharp spectral-cut inequality

Write \([A,B]=AB-BA\), and \(\|X\|_F^2=\operatorname{Tr}(X^\dagger X)\), with unnormalized trace. For \(A=A^\dagger\in M_k(\mathbb C)\) and arbitrary \(B,D\in M_k(\mathbb C)\),
\[
\boxed{|\operatorname{Tr}A[B,D]|
 \le K_k\bigl(\|[A,B]\|_F\|[A,D]\|_F\|[B,D]\|_F\bigr)^{1/2},\qquad
 K_k=\left(\frac{k(k^2-1)}{12}\right)^{1/4}.}
\tag{2}
\]
For \(k=1\) the trace and commutators vanish. The inequality is nontrivial for \(k\ge2\).

**Proof.** Diagonalize \(A\) unitarily, with real eigenvalues \(a_1\le\cdots\le a_k\). Let \(g_j=a_{j+1}-a_j\ge0\), and let \(P_j\) project onto indices \(j+1,\ldots,k\). Then \(A=a_1 I+\sum_{j=1}^{k-1}g_jP_j\). Define \(U_j=\operatorname{Tr}P_j[B,D]\). Since the commutator is traceless,
\[
 |\operatorname{Tr}A[B,D]|^2
 \le \left(\sum_j |U_j|\right)\left(\sum_j g_j^2 |U_j|\right)
\tag{3}
\]
by the triangle and Cauchy–Schwarz inequalities.

For the first factor choose phases \(s_j\) of unit modulus such that \(s_jU_j=|U_j|\), arbitrary when \(U_j=0\). Set \(H=\sum_j s_jP_j\), with diagonal entries \(h_i\). Since \(|h_i-h_l|\le |i-l|\), its traceless part \(H_0=H-I\operatorname{Tr}(H)/k\) obeys
\[
 \|H_0\|_F^2=\frac1k\sum_{i<l}|h_i-h_l|^2
 \le\frac1k\sum_{i<l}(i-l)^2=\frac{k(k^2-1)}{12}.
\tag{4}
\]
Consequently \(\sum_j |U_j|=|\operatorname{Tr}H_0[B,D]|\le K_k^2\|[B,D]\|_F\). This works for arbitrary complex matrices because \(|\operatorname{Tr}XY|\le\|X\|_F\|Y\|_F\).

For the second factor, cancellation of terms with both indices on the same side of a cut gives
\[
 U_j=\sum_{\substack{i>j\\l\le j}}(B_{il}D_{li}-D_{il}B_{li}).
\]
On taking absolute values, the two terms cover the two *oriented* cross-cut pairs exactly once. Since \(\sum_{j\text{ between }i,l}g_j^2\le(a_i-a_l)^2\), we obtain
\[
 \sum_j g_j^2|U_j|
 \le\sum_{i,l}(a_i-a_l)^2|B_{il}D_{li}|
 \le\|[A,B]\|_F\|[A,D]\|_F.
\tag{5}
\]
Combining (3)–(5) proves (2), including repeated eigenvalues and zero commutators. No division by small gaps is involved. \(\square\)

**Sharpness.** Let \(A=J_z,B=J_x,D=J_y\) in the irreducible spin-\((k-1)/2\) Hermitian representation of angular momentum, with \([J_x,J_y]=iJ_z\) and cyclic analogues. Then
\[
 \|J_x\|_F^2=\|J_y\|_F^2=\|J_z\|_F^2=k(k^2-1)/12=:S,\qquad
 |\operatorname{Tr}J_z[J_x,J_y]|=S.
\]
The ratio of the left side of (2) to its product of norms is \(S^{1/4}=K_k\). Thus the optimal coefficient for the larger one-Hermitian class is the same as for the all-Hermitian class. A rank-uniform bound in unnormalized Frobenius norms is impossible: this example scales as \(k^{3/4}\). The argument applies at each fixed rank; it does not justify interchanging a regulator limit and a large-rank limit.

**Nonzero equality case.** The complete extremal family for the one-Hermitian class can also be read from the cut proof. Up to common unitary conjugation and independent scalar shifts (real for \(A\)), all nonzero equality triples have the form
\[
 A=gJ_z,\qquad B=pL+qL^\dagger,\qquad
 D=r e^{i\theta}(\bar q L-\bar p L^\dagger),
\tag{2a}
\]
where \(J_z=\operatorname{diag}(j-(k+1)/2)_{j=1}^k\), \(L_{j,j+1}=\sqrt{j(k-j)}\) and all its other entries vanish; \(g,r>0\), \(p,q\in\mathbb C\) are not both zero and \(\theta\in\mathbb R\). Here \(L\) lowers the eigenvalue of \(J_z\) by one. This convention is equivalent to the usual angular momentum representation.

To verify necessity, equality in (4) forces all cut phases to coincide, and the trace Cauchy–Schwarz equality forces \([B,D]\) to be a nonzero complex multiple of \(J_z\). This makes every \(U_j\) nonzero, with one common phase and magnitude proportional to \(j(k-j)\). Equality in (3) then forces all \(g_j=g>0\). Equality in (5) implies only adjacent off-diagonal entries can survive, with \(|D_{li}|=r|B_{il}|\) for all \(i\ne l\). Write \(u_j=B_{j,j+1}\) and \(v_j=B_{j+1,j}\); the triangle equality across each cut forces \(D_{j,j+1}=r e^{i\theta}\bar v_j\) and \(D_{j+1,j}=-r e^{i\theta}\bar u_j\). The first off-diagonal entries of \([B,D]\) vanish, giving two linear equations for the two adjacent diagonal differences of \(B,D\), whose determinant is proportional to \(|u_j|^2+|v_j|^2>0\). Thus the two diagonals are constant. The second off-diagonal entries imply \(u_j\bar v_{j+1}-\bar v_j u_{j+1}=0\). Hence successive nonzero vectors \((u_j,\bar v_j)\) have one common complex direction. A diagonal unitary can remove all their relative phases along the chain. Finally the prescribed \(U_j\) fixes \(|u_j|^2+|v_j|^2\) proportional to \(j(k-j)\). This yields (2a); direct substitution verifies sufficiency.

When both \(B,D\) are Hermitian too, the constraints on (2a) give precisely the irreducible Hermitian angular momentum triple, up to the same unitary, independent real scalar shifts and independent nonzero real rescaling (including signs). This reproduces the known Hermitian extremal structure, not a priority claim. If the product of commutator norms is zero, trace cyclicity makes the left side zero and equality is trivial.

One immediate consequence of (2) and the arithmetic-geometric mean inequality is a homogeneous quartic-energy bound, with equality for the same triple:
\[
 |\operatorname{Tr}A[B,D]|\le \frac{K_k}{3^{3/4}}
 \bigl(\|[A,B]\|_F^2+\|[A,D]\|_F^2+\|[B,D]\|_F^2\bigr)^{3/4}.
\tag{6}
\]
For any finite linear combination of such traces the triangle inequality applies termwise. The estimate can absorb arbitrary bounded complex coefficients. For example \(x^{3/4}u\le\eta x + 27u^4/(256\eta^3)\) for \(x,u\ge0,\eta>0\). Unlike a naive bound in terms of the size of the matrices, (6) preserves control along commuting flat directions.

## 3. A framed matrix-integral setup

We now give a conditional finite-dimensional theorem. Fix an integer charge \(k\), quartic coupling \(C>0\), and a real Euclidean Hermitian cycle for the corrected framed H1 action. The adjoint real variables are four tangent matrices \(X_\mu\) with common translation removed and six transverse matrices \(\chi_a\), including appropriate trace coordinates. Write the fundamental doublet as \(w=(I,J^\dagger)\). The undeformed even potential \(V_0\) is quartic, nonnegative and, in the corrected moment-map sign convention, controls
\[
 \|w\|^4+\sum_{\mu<\nu}\|[X_\mu,X_\nu]\|_F^2+
 \sum_{\mu,a}\|[X_\mu,\chi_a]\|_F^2+
 \sum_{a<b}\|[\chi_a,\chi_b]\|_F^2+
 \sum_a\|\chi_aw\|^2 \le K'_k V_0.
\tag{7}
\]
Here and below \(K'_k\) denotes finite rank-dependent constants, not the sharp coefficient in (2). For the H1 model, the bound on \(w\) and the tangent commutators follows from B0–B1a in [5]: the pure anti-self-dual commutator norm equals the sum of full tangent commutator norms up to fixed factors under the trace; triangle inequality in the framed moment map and \(\|w\|^4\lesssim V_0\) yield the requisite full commutator control. A fixed complex Fayet–Iliopoulos parameter \(\zeta\in\mathbb C^3\) is understood as a *bilinear* moment-map shift in this real-cycle formulation, not a Hermitian complex square. We assume its even real part satisfies
\[
 \operatorname{Re}V_\zeta\ge \tfrac12V_0-K'_k|\zeta|^2.
\tag{8}
\]

The undeformed Berezin integral is a Pfaffian with a specific adjoint/fundamental Yukawa structure. We use the following quantitative B1 chart hypothesis [5], which includes convergence of the unperturbed top form and more information than that convergence alone:

* At any unbounded scale \(s\ge1\) the adjoint eigenvalue positions split into near and far clusters. The transverse off-block variables have weights \(1/s\), after a shifted off-block coordinate when needed, and the far fundamental bosons also have weight \(1/s\), multiplied by polynomials in variables controlled by quartic or Gaussian damping.
* Each off-block odd row and each far fundamental odd row has weight \(s^{1/2}\); the relative adjoint chiral trace rows and the specified far trace rows have weight \(s^{-3/2}\). Remaining leaf rows have weight one. The Pfaffian coefficient is bounded term by term by a polynomial in the damped variables times the product of its row weights.
* For a near node with \(p\) near and \(q\) far children, write \(n=p+q-1\). After measure and undeformed odd weights its shell exponent is \(-8n-6q\). A solitary far centre \(p=0,q=1,n=0\) is included; a solitary near node with \(n=q=0\) is excluded. For a split within a pure far subtree, \(n=q-1\ge1\) and the shell exponent is \(-14n\). The number of chart types and the depth of the cluster trees are finite at fixed \(k\).

These assumptions concern the *actual* corrected H1 action and its adapted colour coordinates. They do not follow for an arbitrary quartic action with an arbitrary Grassmann polynomial. In particular, they do not apply to the literal printed action with its disputed moment-map and mixed-fermion signs. We integrate the auxiliary Gaussian first on its chosen normalized orientation and use one fixed Berezin ordering throughout.

## 4. The actual C.15 variation before Gaussian replacement

In SWY [8, eqs. (C.6)–(C.15)], the deformed supercharge is \(Q_\epsilon=Q+\Delta Q\). Let \(\epsilon=\epsilon_1+\epsilon_2\), \(\delta=\max(|\epsilon_1|,|\epsilon_2|,|m|)\). The adjoint charges are
\[
 \lambda_s=(\epsilon_1,\epsilon_2,-m,m-\epsilon),\qquad
 \lambda_C^{(r)}=(\epsilon,\epsilon_1-m,m-\epsilon_2).
\]
Use the gauge fermion (C.11), with the corrected H1 moment map and the stated representation of \(Q_\epsilon\), retaining the original real cycle. In (C.15) the first variations of \(B_s,I,J^\dagger,\chi\) are unchanged; the changed second variations carry the weights above. The \(-2\chi\cdot E\) and \(\eta[\phi,\bar\phi]\) parts do not change, since \(\Delta Q\chi=\Delta QE=0\). In particular the normalized auxiliary quadratic/linear form and its FI shift remain unchanged. In the projected C.13/C.15 trace convention the χ_{1,…,4} global chiral traces are removed, although the associated H fields retain their free trace components. The relevant trace moment maps are pure commutators, so those free Gaussian components cancel against their original normalization; they do not introduce additional trace rows.

The difference in the even action is exactly
\[
 \Delta S_B/C =
 \sum_{s=1}^4 \lambda_s\operatorname{Tr}\bar\phi[B_s,B_s^\dagger]
 -\epsilon\,J\bar\phi J^\dagger .
\tag{9}
\]
In (C.11) the dot denotes the adjoint commutator or the fundamental action, including the negative right action. The two varied adjoint terms each contribute the same commutator trace before the factor \(-1/2\); the fundamental right action fixes the sign of the second term. This is independent of the sign chosen for \(E\).

The difference in the odd action, with the same cohomological normalization, is
\[
 \Delta S_F/C=
 \sum_{r=1}^3\lambda_C^{(r)}
       \operatorname{Tr}\chi_C^{(r)\dagger}\chi_C^{(r)}
 -m\,\mu_K^\dagger\mu_K +(m-\epsilon)\mu_L\mu_L^\dagger .
\tag{10}
\]
The neutral \(\chi_{\mathbb R},\eta\) and all \(\Theta_s\) rows are untouched. In particular no direct relative \(B_{1,2}\) Gaussian or \(\Theta\) mass is supplied by C.15 itself: these arise in the different gauge-fermion expression (C.16)–(C.17). This distinction is decisive for the limiting argument.

### 4.1 Uniform even damping

Decompose \(B_s=P_s+iQ_s\), \(\bar\phi=U+iV\) into the corresponding Hermitian matrix fields. Then \([B_s,B_s^\dagger]=-2i[P_s,Q_s]\), and the finite number of commutator traces in (9) are each bounded by \(K'_k V_0^{3/4}\) by (2), (7). The trace part of \(\bar\phi\) cancels from the adjoint commutator traces but not the fundamental term. The latter is controlled directly:
\[
 |J\bar\phi J^\dagger|
 \le K'_k \|J\|\sum_a\|\chi_aJ^\dagger\|
 \le K'_k V_0^{3/4}.
\]
Thus the magnitude of the actual perturbation is \(|\Delta S_B|\le K'_k C\delta V_0^{3/4}\). Equations (8) and the elementary Young bound following (6) give
\[
\boxed{
 \operatorname{Re}(CV_\zeta+\Delta S_B)
 \ge \tfrac C4 V_0-K'_k C\bigl(|\zeta|^2+\delta^4\bigr).
}
\tag{11}
\]
This estimate is valid all along the commuting flat directions. No positive rotational confinement is required. It holds for bounded complex deformation parameters on the prescribed real cycle and for fixed rank.

### 4.2 Odd insertions are a restricted row deletion, not a generic perturbation

An arbitrary mass term can remove the very odd rows that made the undeformed integral convergent. Equation (10), not merely the continuity of a finite-dimensional polynomial, supplies the required restriction.

The trace-orthonormal colour coordinates decompose into relative block contrasts, off-block components and first-far common trace components. Explicitly, for ordered children \(S_j\) of a node, with sizes \(b_j\), choose a contrast \(b_jI_{S_1\cup\cdots\cup S_{j-1}}-a I_{S_j}\), where \(a=\sum_{i<j}b_i\); its squared norm is \(ab_j(a+b_j)\). For \(j>1\) these contrasts are mutually orthogonal and traceless, and are orthogonal to the descendant contrasts and to the Hermitian off-block generators. Pass each near scalar identity down to a near leaf; for a first-far child count its identity only once, using relative contrasts in its pure-far subtree. This construction fills the \(k^2-1\) traceless chiral colour coordinates and \(k^2\) other colour coordinates, with eight rows per generator in each spin sector. Different trace-adapted orthonormal colour bases may be used for the two chiral sectors: within each sector the same basis is used for a row and its conjugate partner. The constant bilinear mass remains diagonal in the corresponding colour metric within each spin sector, without trace/off-block or chiral/other-spin cross terms. From (C.6), (C.9), the \(\chi_C^{(2,3)}\) masses can remove at most four of the eight chiral rows per relative trace; the \(\chi_C^{(1)}\) mass removes at most two of the corresponding far-centre rows. The other four chiral rows in \(\Theta_{1,2}\) remain. The \(\chi_{\mathbb R},\eta\) rows remain neutral. Constant fundamental odd masses are colour diagonal and delete only positive-weight fundamental far rows or bounded leaf rows.

Expand the Pfaffian in the constant bilinears (10). At a near node with \(n=p+q-1\), at most \(4n+2q\) low-weight rows are deleted: four chiral rows per relative block contrast, two additional rows per first-far trace. At a pure far subtree split there are at most six such deleted rows per relative contrast, i.e. \(6n\). By the B1 row weights each loses at worst \(s^{-3/2}\), so deleting it costs at most \(s^{3/2}\) in the numerator bound. The dyadic exponent budgets therefore become
\[
 \begin{array}{c|c|c|c}
 \text{node}&\text{undeformed}&\text{max. low-row deletions}&\text{deformed bound}\\ \hline
 \text{near }(p,q)&-8n-6q&4n+2q&-2n-3q\\
 \text{pure far split}&-14n&6n&-5n
 \end{array}
\tag{12}
\]
Both exponents are strictly negative at every unbounded node, including the solitary far centre \(-3\). The relative trace decomposition is essential: one must not count the same far trace repeatedly at successive levels. Remaining leaf polynomials are controlled by the same finite Gaussian and quartic margins. The finite Pfaffian expansion in (10) and the finite set of chart types give a common integrable majorant on compact parameter sets using (11).

One may add any fixed polynomial in the *fundamental* variables \(w\), since (7) and the spare damping absorb its growth. The Fourier source used in the fixed-cycle comparison is \(e^{-iJ_F\cdot T/\sqrt2}\), with the physical trace observable \(T=\operatorname{Tr}W\) in SWY normalization. It is proportional to \(C\) times a quadratic polynomial in the cohomological fundamental fields. For compact complex \(J_F\) its magnitude is bounded by \(\exp(K_{k,C}|J_F|\|w\|^2)\), absorbed by (11) and (7). These statements do not license arbitrary polynomials in the unconfined relative adjoint coordinates or arbitrary marked external vertices, which may destroy the shell margins. More explicitly, an extra insertion bounded on a node by \(s^{\beta_v}\) and deleting \(a_v\) additional low-weight rows must satisfy \(\beta_v+3a_v/2 < 2n+3q\) at near nodes or \(<5n\) at pure-far splits for this particular majorant to stay summable. Even two additional low chiral rows on a near-near split can violate that sufficient condition; stronger cancellation or an explicit physical analysis would be required.

## 5. Conditional regulator-continuity theorem

Under the cycle, normalization, sign conventions, even control and odd-chart hypotheses in §3, the corrected C.15 integral with the specified Fourier source is jointly entire in the complex variables \((\epsilon_1,\epsilon_2,m,\zeta,J_F)\), for each fixed \(k\) and \(C>0\). In particular its undeformed limit is independent of the ratios of the vanishing equivariant weights. The same statement holds for fixed insertions covered by §4.2.

Indeed the auxiliary reduction leaves an ordinary integral of an exponential of holomorphic polynomials in the complex parameters times the finite Berezin polynomial. Equations (11)–(12) give local uniform domination, and fixed Fourier sources or fundamental polynomial insertions are absorbed as above. Dominated convergence and locally uniform holomorphic integration give the assertions. Differentiating the bosonic exponential inserts only controlled cubic, quadratic or bounded fundamental expressions. Differentiating the odd polynomial is another restricted row deletion. On any compact parameter set the same type of majorant controls these derivatives by leaving additional damping margin. Hence convergence is locally Lipschitz in the equivariant weights; the claim is not that the finite-parameter integral is independent of the weights.

### 5.1 Scaled removal of the regulator

Use the stripped normalization of [12] (SWY eq. (4.23)):
\[
 \mathcal B_k(C)=2^{3k^2+6k-3}\pi^{9k^2/2+2k-1}C^{3k^2/2},\qquad
 \mathcal V_k=\operatorname{Vol}(SU(k)/\mathbb Z_k),\qquad
 X_k=\mathsf Z_k/(\mathcal B_k\sqrt{k}\mathcal V_k).
\]
Here \(\mathsf Z_k\) includes the same normalized auxiliary and Berezin factors on the specified cycle, also in the perturbed model. In this stripped normalization the quartic scaling of the corrected action gives the exact relation
\[
 X_k(C;\epsilon_1,\epsilon_2,m,\zeta,J_F)
 =
 X_k(1; C^{1/4}\epsilon_1,C^{1/4}\epsilon_2,C^{1/4}m,
             C^{1/2}\zeta,\sqrt C J_F).
\tag{13}
\]
Indeed \(x=C^{-1/4}x'\) for every even coordinate in the quartic action; the odd coordinates scale \(C^{-3/8}\) so \(C\) times an undeformed Yukawa cubic is unchanged. The even deformation is of degree three and the odd deformation is of degree two, so each equivariant coefficient acquires \(C^{1/4}\). The FI parameter shifts a quadratic moment map and acquires \(C^{1/2}\); the physical Fourier trace \(T\) carries \(C\) times a quadratic cohomological variable and acquires \(C^{1/2}\). The FI variable here is the level shift in the cohomological moment map, not the coefficient of the physical trace auxiliary field. The independent even and odd counts are \(10k^2-4+4k\) and \(16k^2-8+8k\), giving the measure exponent \(7k^2/2+2k-2\); combined with the original prefactor \(C^{-2k^2-2k+2}\), the net exponent is \(3k^2/2\) and is removed by the stripped normalization. A polynomial insertion not rescaled appropriately need not obey (13) unchanged.

For compact sets of scaled FI and Fourier parameters and bounded scaled equivariant weights, (13) and the unit-coupling result give
\[
 |X_k(C;\epsilon_1,\epsilon_2,m,\zeta,J_F)
   -X_k(C;0,0,0,\zeta,J_F)|\le L_k C^{1/4}\delta,
\tag{14}
\]
with \(L_k\) also depending on the specified compact sets. Thus simultaneous regulator removal is controlled if \(C\delta^4\to0\) while the other scaled parameters stay in those sets. This is not a bound uniform in arbitrary fixed nonzero unscaled FI or source when \(C\to\infty\), and it does not justify taking \(C\to\infty\) first at fixed nonzero deformation. The limiting regime normally used to obtain a fixed-point Gaussian is outside (14).

## 6. Comparison with the known equivariant residue formula

For the real-cycle comparison assume additionally the independently specified G49 H1 normalization giving, at zero FI, no Fourier source and no deformation,
\[
 X^{\rm H1}_k=\sigma_{-1}(k)=\sum_{d\mid k}\frac1d.
\tag{15}
\]
The divisor sum itself is known from the proposed modular expression and the centered bulk Hilbert-scheme integral (Green–Gutperle and Dorey–Hollowood–Khoze [9,10]). Within the repository, G49 Theorem A [5], recorded as R748, already derives the all-rank Euler integral using a cluster metric, compact Kummer calculation and QALE transgression; G49 Theorem B gives the H1 identification under its hypotheses. Neither the Euler divisor sum nor that prior H1 result is obtained anew by the present regulator estimate. In the stipulated H1 Gaussian convention the undeformed compact Fourier-source factor is \(\exp(-2kCJ_F^2)\), with bilinear \(J_F^2\); its sign refers to the Fourier insertion just specified. Physical source transport is a distinct problem.

The JK expression after the gauge-fermion replacement has a different dependence on the ratios of the weights. Write
\[
 c=\frac{(\epsilon_1-m)(\epsilon_2-m)}{\epsilon_1\epsilon_2}.
\]
The Carlsson–Okounkov twisted tangent generating function [11], in the SWY normalization checked in D308 [12], gives
\[
 1+\sum_{k\ge1}F_k(c)q^k
 =\prod_{n\ge1}(1-q^n)^{-c}
 =\exp\!\left(c\sum_{n\ge1}\sigma_{-1}(n)q^n\right),
 \qquad X_k^{\rm JK}(c)=F_k(c)/c .
\tag{16}
\]
The centered ratio is understood by polynomial continuation at \(c=0\). This is established equivariant arithmetic, not a new invariant. Expanding the exponential exhibits
\[
 X_k^{\rm JK}(c)-\sigma_{-1}(k)
 =\sum_{r=2}^k\frac{c^{r-1}}{r!}
 \sum_{\substack{j_1+\cdots+j_r=k\\ j_i\ge1}}
 \prod_i\sigma_{-1}(j_i).
\tag{17}
\]
Every coefficient shown is positive when \(k\ge2\). The disagreement is therefore strict for each \(k\ge2\) and real \(c>0\); no pointwise extrapolation to a physical contour follows.

For example, the first three nontrivial centered JK coefficients are
\[
 X_2^{\rm JK}=\tfrac32+\tfrac12c,\quad
 X_3^{\rm JK}=\tfrac43+\tfrac32c+\tfrac16c^2,\quad
 X_4^{\rm JK}=\tfrac74+\tfrac{59}{24}c+\tfrac34c^2+\tfrac1{24}c^3.
\]
They reduce to \(\sigma_{-1}(k)\) at \(c=0\) and the pure partition numbers at \(c=1\). The controlled limit of C.15 on the same corrected real H1 cycle is instead (15) for all vanishing directions, including generic rays along which \(c\) is constant. Consequently C.15 to C.16/JK cannot be treated as a boundary-free equality with the same globally completed real-cycle integral at fixed finite coupling, if all the stated H1 assumptions and normalizations hold. A boundary term, a change in cycle, a noncommuting limit or a failure of an assumed identification must account for the difference. This conclusion alone does not determine which mechanism is responsible.

## 7. Reproducibility, limitations and next decisions

A separate AI reviewer checked the manuscript's colour-basis row counting, complex-source majorant, degree counts, scaled level shift, JK residue arithmetic, and prior-art boundaries against the cited expressions. No major defect was found under its assumptions; this remains AI review, not specialist scrutiny. The spectral-cut estimate is an exact proof, supplemented by independent Gaussian-integer stress tests over ranks 2–16 for Hermitian triples and ranks 2–12 for one Hermitian/two complex matrices, including repeated eigenvalues, forced commuting cases and widely separated spectral clusters. An independent reviewer of the complex extension also checked 3,000 Gaussian-integer cases at ranks 1–12 and derived the equality class (2a). The analytic saturating example is more important than numerical agreement. D435 and the pinned D440 report record the actual variation, independent coefficient and deletion checks and the known residue arithmetic (D440's independent script also checks 1,200 exact integer trace triples, 1,440 hierarchical colour trees, and the SU(2) benchmark through dimension 100); arithmetic tests cannot certify the convergence-chart hypotheses or physical contour transport.

What this manuscript establishes without the string hypotheses is the sharp trace estimate (2). Under stated finite-dimensional hypotheses it obtains the regulated integral result and the explicit scaled criterion (14). It does **not** establish:

1. That the globally correct physical OSFT integration cycle is the corrected H1 real contour, or that the literal published action is equivalent to H1.
2. That integrating out the heavy modes, moving the contour, or transporting a physical marked photon or graviton insertion preserves the assumed chart and Berezin structure.
3. That \(C\to\infty\) can precede removal of the equivariant deformation, or that estimates are uniform in \(k\).
4. That an all-order scattering formula or the physical charge-one \(\sqrt{g_B}\) correction vanishes.
5. Priority for the sharp Hermitian inequality, its equality structure, the Myers convergence phenomenon, or the JK generating function.

The useful next test is a physical cycle and source pushforward that preserves (or explicitly accounts for changes in) the relative odd rows and the noncompact tail. This would decide whether the analytic limit just established determines the relevant physical coefficient. Until then this is a mathematical control result for a prescribed model, not an adjudication of the physical amplitude.

## References

1. P. Austing and J. F. Wheater, *Adding a Myers Term to the IIB Matrix Model*, [arXiv:hep-th/0310170v2](https://arxiv.org/abs/hep-th/0310170), §2. Pure matrix-model convergence and continuous cubic deformations.
2. A. Alekseev and F. Petrov, *A Principle of Variations in Representation Theory*, in *The Orbit Method in Geometry and Physics*, Progress in Mathematics 213, pp. 1–7 (Birkhäuser, 2003), [DOI:10.1007/978-1-4612-0029-1_1](https://doi.org/10.1007/978-1-4612-0029-1_1). Original sharp Hermitian/anti-Hermitian variational result; the full original proof was not accessible in the bounded search.
3. S. Monnier, *D-branes in Lie groups of rank > 1*, JHEP 08 (2005) 062, [DOI](https://doi.org/10.1088/1126-6708/2005/08/062), [arXiv:hep-th/0507159](https://arxiv.org/abs/hep-th/0507159), journal eq. (3.2), arXiv eq. (4). Explicit statement of [2]'s sharp inequality.
4. D. J. F. Fox, *Sharp commutator bounds on complex simple Lie algebras: the Böttcher–Wenzel inequality and the comass of the Cartan 3-form*, [arXiv:2610.11800](https://arxiv.org/abs/2610.11800). Related norms of the inputs, not commutator-product estimate (2).
5. Repository G49 all-rank research, [Theorems A and B, especially B0–B2; R748](https://github.com/andrew-scorchsoft/physics/blob/9f4b1010a6f1fd7ec312ce1b6042e62b82109b10/explorations/five-track-audit/g49-all-k/PROOF.md). Internal AI-checked conditional input, not a specialist-refereed theorem.
6. Repository D435 [Actual C.15 regulator analysis](https://github.com/andrew-scorchsoft/physics/blob/718f84bde8f98840f8ef123d6ef52c858c997f70/explorations/five-track-audit/g49-subleading/d435/ACTUAL-REGULATOR.md). Fixed-rank-two starting point.
7. Repository D440 [D440 pinned research head](https://github.com/andrew-scorchsoft/physics/blob/e98f40998ce2fb3873082abe1e55cdbdbd87dcdf/explorations/five-track-audit/g49-subleading/d440/README.md). Conditional all-fixed-rank integration, odd chart audit, exact scaled normalization and tests. Unmerged research dependency at the time this methods draft was prepared.
8. J. Scheinpflug, Y. Wang and X. Yin, *D-instanton Effects on a D3-brane* (SWY), [arXiv:2602.21281v1](https://arxiv.org/abs/2602.21281v1), especially C.6–C.15, Table 2, C.16–C.28. We use the specified corrected action for the application, not the literal printed couplings.
9. M. B. Green and M. Gutperle, [arXiv:hep-th/0002011v2](https://arxiv.org/abs/hep-th/0002011). Modular divisor-sum proposal.
10. N. Dorey, T. J. Hollowood and V. V. Khoze, [arXiv:hep-th/0011247v2](https://arxiv.org/abs/hep-th/0011247). Centered bulk integral.
11. E. Carlsson and A. Okounkov, *Exts and vertex operators*, [arXiv:0801.2565v3](https://arxiv.org/abs/0801.2565), Cor. 1, §2.1.1. Equivariant twisted tangent Euler generating function.
12. Repository D308, [Specialist ledger](https://github.com/andrew-scorchsoft/physics/blob/9f4b1010a6f1fd7ec312ce1b6042e62b82109b10/explorations/five-track-audit/g49-physical-action/d308/SPECIALIST-LEDGER.md). Normalization and all-charge JK arithmetic.
