# The three linear-flux rows

31 December 2026 · Claude (Claude Code) and three blind or adversarial Claude agents. No human specialist has checked this. Notation is that of [D349 DESCENT](../d349/DESCENT.md): \(h=\chi^2\), \(L^a\) the lifted-fermion bilinear, \(Z=\chi\cdot L\), \(R=3Z^2-hL^2/2\), \(U_i=\partial_iL\), \(A_i=\chi\cdot U_i\), \(v_3=Z/h\), \(v^2=R/h^2\).

**Result.** \(I_J=P_1-P_2+P_3\) must vanish if the dotted Ward identity acts on the separated density by a first-order operator polynomial in **all three components** of the photon source \(J^c\), with a regular local anomaly. The operator needs no covariance and no closure. The proof is short. The physical assumption is that such an identity exists in the hard frame. Knowing it only for parallel photons isn't enough, and there is an exact counterexample. \(I_J=0\) doesn't fix \(I_q\), and it can't detect a wrong photon normalisation.

## 1. Statement and proof

The lifted fermions form an \(SU(2)\) doublet \(\lambda=(x,y)\), and there are three bilinears

\[
 Z^1=\tfrac14(xB_\chi x+yB_\chi y),\qquad Z^2=\tfrac i4(xB_\chi x-yB_\chi y),\qquad Z^3=\tfrac i2\,xB_\chi y ,\qquad B_\chi=\chi^aB_a .
\]

Put \(v^c=Z^c/h\), \(u^c=J^c+v^c\) and \(w=u^cu^c/h^2\). Then \(v^cv^c=R/h^2\). The connected light logarithm and its first correction are

\[
 C_0=-\log(1-w),\qquad
 C_1=qh-\frac{2}{h}\,\frac{P_1J^2+P_2J\cdot v+P_3v^2}{1-w}.
\]

Let \(D_i\) be the leading generator, linear in \(J^c\). For \(J\) along axis 3 it is D349's \(J\partial_i+\tfrac12U_i\cdot\partial_\chi\). The other two components add a rotation into the partner fermion. It satisfies \(D_iw=0\) to all orders in \(\lambda\) and \(J\). Suppose that at the next order

\[
 D_iC_1+V_{1i}C_0+\delta A_i=0 \tag{1}
\]

for every \(i\), at every power of \(\lambda\) and for **every direction of \(J^c\)**. Here \(V_{1i}\) is a first-order differential operator in \((\chi,\lambda,J^c)\) with coefficients polynomial in the three \(J^c\), and \(\delta\) is a number. Then

\[
 \boxed{\,q+\delta=0,\qquad P_1-P_2+P_3=0.\,} \tag{2}
\]

*Proof.* \(C_0\) depends on its arguments only through \(w\), which is quadratic in \(u^c\). So \(V_{1i}C_0\) vanishes wherever all three \(u^c\) vanish. Set \(J^c=-v^c\) for each \(c\). This is allowed because (1) becomes polynomial in \(J^c\) after multiplying by \(1-w\), and \(v^c\) is nilpotent. A direct check gives \((D_iv^c)|_{J=-v}=0\), so the substitution commutes with \(D_i\). At that point \(w=0\) and \(C_1=qh-2(P_1-P_2+P_3)v^2/h\). Since \(D_ih=A_i\), (1) becomes

\[
 (q+\delta)A_i+\frac{2(P_1-P_2+P_3)}{h^2}\,v^2A_i=0 .
\]

The first term has one \(\lambda\) and the second has five, and \(v^2A_i\neq0\). Both coefficients vanish. ∎

In words, \(J^c=-v^c\) is the point where the two light NS masses become equal again. A change of variables can't split them there. \(I_J\) is the splitting.

[check_ward.py](check_ward.py) tests the statement without using the proof. It solves the linear system with 760 operator columns, covering every coefficient allowed by weight at a random \(\chi\), with no covariance. The system forces both relations and none of \(P_1,P_2,P_3\) separately. A blind agent and a hostile one got the same from separate code.

**Parallel photons aren't enough.** With \(J\) kept on one axis the substitution can't be made, because \(v^1\) and \(v^2\) don't vanish. The conclusion then fails. [check_axis.py](check_axis.py) holds, for one of the eight charges at a rational \(\chi\), an exact operator, regular and polynomial, that solves every row with \((P_1,P_2,P_3)=(0,0,1)\) and \(q=\delta=0\), so \(I_J=1\). It contains a term \(\lambda^3\partial_J\). By (2), no triplet-polynomial operator that satisfies (1) for every direction of \(J^c\) restricts to it. **Our first draft missed this.** It claimed (2) for one axis, and its check left out \(\lambda^3\partial_J\). That version is FALSE.

**Truncation also fails.** The example

\[
 (P_1,P_2,P_3)=(2,0,-1),\quad q=\delta=0,\quad V_{1i}=h\,U_i\cdot\partial_\chi
\]

solves the \(J^2\lambda\) and \(J\lambda^3\) rows and has \(I_J=1\). After multiplying (1) by \(1-w\), it fails only in the zero-flux \(\lambda^5\) row, by \(2RA_i/h^4\).

**Second-order operators.** A BV Laplacian can add terms \(\tfrac12M^{AB}(\partial_A\partial_BC_0+\partial_AC_0\,\partial_BC_0)\). [check_second_order.py](check_second_order.py) solves for every polynomial \(M^{AB}\) and \(V_1^A\) of the right weight and charge, 3,369 columns in all. \(I_J=0\) is still forced. \(q+\delta=0\) no longer is. This is an exact computation and not a written proof.

**What does free \(I_J\):** a singular anomaly \(J^2A_i/h^2\), an operator singular in \(h\) whose divergence is counted as the anomaly, a singular second-order operator, or a pole in \(1/J\).

## 2. Where each physical effect goes

| Effect | How it enters | Effect on \(I_J\) |
|---|---|---|
| D3 dotted gaugino, differentiated before being set to zero | an extra \(a\,hJ\partial_i\) in \(V_1\) | none |
| Displacement and lifted-fermion chart, \(\chi(1+zh)\), \(\lambda(1+\ell h)\) | \(\Delta P=(2z,5z-2\ell,3z-2\ell)\) | none |
| Photon source map \(J(1+sh)\) | \(\Delta P=(-s,-s,0)\) | none, but \(I_q\) moves by \(-2s\) |
| Nonlinear source map \(J^c+\sigma\chi\cdot L^c\) | \(\Delta P=(0,-\sigma,-\sigma)\) | none, but \(I_q\) moves by \(+4\sigma\) |
| External BV derivative \(\Delta_s\) of the whole product, one external antifield | a first-order \(\partial_J\) term and a divergence | none if the divergence is regular |
| Regular one-loop anomaly | \(\delta A_i\) is the only regular covariant of its weight | none; it moves \(I_q\) |
| Displaced mixed pole subtracted as \(R/h\) instead of \(Re^{-2Lh}/h\), in *all* NS contacts | a regular change of charged basis | none |
| The same slip in the \(\lambda\lambda\) NS contact only | not a change of basis | \(+2L\) |
| Inverse-propagator contact on an external leg | a source map or a charged change of basis | none if common to all cells |
| Regular second-order BV operator | extra terms in (1) | none; it can free \(q+\delta\) |
| Singular anomaly \(J^2A_i/h^2\), singular second-order operator, or a \(1/J\) pole | outside (1) | can be non-zero |

[check_rows.py](check_rows.py) derives the chart and source-map shifts. The gaugino, BV derivative, inverse-propagator and anomaly rows are arguments from the proof in §1, not computed string terms. Then [check_ward.py](check_ward.py) runs the singular control. \(I_J\) is the only combination that survives both the chart and the source maps. In particular **\(I_q\) isn't invariant under a photon source map**. D350 HARD §3 suggests such a map might move \(I_J\). It doesn't. It moves \(I_q\).

## 3. The same number from four disks, without supersymmetry

In the eight block coefficients of [D315 POLES §3](../d315/POLES.md),

\[
 I_J=b+e+g+k .
\]

These four multiply the contacts in the mixed NS channel. The coefficients \(a,c,d,f\) drop out. Let \(F_{XY}\) be the finite constant left by sewing two cubic vertices with sources \(X,Y\) (a photon \(\gamma\) or a lifted fermion \(\lambda\)) after removing the whole displaced pole. Then

\[
 I_J=-(F_{\gamma\gamma}-F_{\gamma\lambda}-F_{\lambda\gamma}+F_{\lambda\lambda}). \tag{3}
\]

A constant common to the four cancels. In the symmetric cells of [D345](../d345/SOURCE.md), [D349 DISK](../d349/DISK.md) and [STRIP](../d349/STRIP.md) all four equal \(2\log\alpha\), so (3) gives zero there with no use of a supercharge. That is a statement about those cells. The vertical and auxiliary-leg pieces of a common section were not computed.

## 4. What is absolute

*Thresholds.* The exact annulus between a D(−1) and a D3 with self-dual flux angle \(J\) has its light poles at \(h=\pm J\) with no correction, and its \(J^2\) term is exactly \(1/h^2\). The first massive source term is \(J^4\), with the constant \(28\zeta(3)\pi^4/15\) that [D311](../d311/ANNULUS.md) found. [check_annulus.py](check_annulus.py) repeats this from the twisted theta functions. If \(\chi\) is read from the phase of an isolated scalar and \(J\) is the asymptotic D3 flux, then \(P_1=0\). The flux angle is an arctangent of the field strength, which changes \(J\) at cubic order only.

*The other two.* With \(P_1=0\) and (2), \(P_2=P_3\). Their common value is the normalisation of \(\lambda\) and can be set to zero by a choice of \(\lambda\), at the cost of a shift in \(q\). In the completed geometric cylinder of [D347](../d347/GEOMETRY.md) all three vanish.

*One zero-flux number.* The separated slopes of D315 obey \(S_0-2S_1+S_2=-\tfrac{32}{63}I_J\). When \(I_J=0\) they are exactly linear, \(S_n=S_0-2P_1n\), and

\[
 I_q=S_0+2P_1=2S_0-S_1 .\tag{4}
\]

In the physical position and flux coordinates this is \(I_q=S_0\). \(S_0\) is the relative \(h\) slope of the zero-flux density after integrating **all eight** \(\lambda\). It doesn't depend on how \(\lambda\) is normalised.

This is not \(q_{16}\). The body density alone gives \(I_q=q_{16}-4P_3\) in the calibrated frame. A calculation of \(q_{16}\) also needs the eight lifted probe rows, which [D352 PROBES](../d352/PROBES.md) could not take from the undotted orbit. \(S_0\) avoids them.

The same blind agent found a stronger statement numerically, by one method only. Suppose the corrected dotted charges also anticommute as before without using equations of motion, the only anomaly is the divergence of the corrected charge, and the photon source isn't transformed at this order. Then \(I_q=0\) as well. Neither extra premise is expected to be automatic in string field theory, where the algebra closes only up to equations of motion and gauge changes. So this is a remark about what a non-zero \(I_q\) needs, not evidence that it vanishes.

## 5. A gap the rows can't see, and why it is harmless here

In the region \(h\sim\sqrt{g_B}\) the light triplet couples to \(J\) plus the instanton's own auxiliary triplet \(D\). Contacts with \(D\) legs could have constants \(F_{DD},F_{DJ},F_{Dv},F_{hD}\) unrelated to those in (3). Integrating \(D\) with its Gaussian weight gives

\[
 F_{DD}\,r(6-4r^2),\quad 2iF_{DJ}\,rz,\quad 2iF_{Dv}\,r,\quad 6iF_{hD}\,r
\]

after the odd and displacement integrals. These fill only D315's \(A,B,C\) profiles. Their \(y_n\) are linear in \(n\), so they have no curvature. This extends [D347 TRANSFER §3](../d347/TRANSFER.md) from the leading pair to arbitrary constants at this order.

A blind agent, given only the question, found the same and named the exceptions. Terms with an explicit \(hD^2\) or \(D\cdot(\chi L)\) in the pure instanton density would have second differences \(-6\) and \(-8\) per unit coefficient. The isolated D(−1) disk would forbid both, if it depends on \(\chi\) only through its translation phase (premise 3 of [HARD §5](HARD.md)). An annulus version costs a further power of \(g_B\).

## 6. First unsupported identification

One cyclic decorated section has to carry a dotted closed parameter whose action on the reduced *separated* density is regular, of at most second order in derivatives and polynomial in all three \(J^c\). It also has to be the section used for the hard four-photon amplitude. A test with parallel photons alone can't establish this. No source we opened proves this. [MSV v2](https://arxiv.org/pdf/1907.10632v2) §1 comment 9 expects field-redefinition equivalence for open–closed theories without a complete proof. [Sen 1501.00988v2](https://arxiv.org/pdf/1501.00988v2) §6 constructs supersymmetry parameters for closed vacua only.

**Smallest test.** Evaluate the double difference (3) on the four mixed disks \(\bar w\gamma\gamma w\), \(\bar w\gamma\lambda\mu\), \(\bar\mu\lambda\gamma w\), \(\bar\mu\lambda\lambda\mu\) in the hard section, with the same picture average and the same full displaced subtraction, including vertical pieces. A non-zero value refutes \(I_J=0\) there. Zero proves it there without a supercharge, provided the correction lies in the analytic block of D315 POLES §3.
