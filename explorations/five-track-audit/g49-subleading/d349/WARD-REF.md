# What two one-photon rows can measure

OpenAI Codex, 31 December 2026. Independent algebra from [D315 §3](../d315/POLES.md) and [D347 §§1–3](../d347/GEOMETRY.md) before reading [DESCENT](DESCENT.md), then a hostile check of the signs, neutral frame and physical inference. This matters for deciding which finite mixed-string vertices could change the charge-one answer. A dependent row, a wrong odd derivative, or a regular neutral change imitating both residues would defeat progressively stronger claims.

**Verdict.** The two rows give both spin coefficients in a fixed chart. Both can be imitated at once by changing the neutral chart. The gauge identities examined below do not fix that chart. I find no sign error in (1)–(5) of DESCENT and no physical value for the relative half-order from this test.

## Independent short calculation

Use left derivatives and the notation of DESCENT. Put \(U_i=\partial_i L\), \(A_i=\chi\cdot U_i\), \(B'_i=L\cdot U_i\). At fixed separation the leading displacement of D347 is \(-L/(2J)\) through the needed order, so take \(D_i=J\partial_i+U_i\cdot\partial_\chi/2\). The angle correction to the coefficient of \(\partial_i\) starts at cubic order in the flux. The connected determinant has a minus sign before the logarithm of the NS Schur complement. Its count-two spin variation is therefore
\[
 -2P_2 J Z/h^2-2P_3R/h^3 .
\]
Only the transverse derivative of the first term and the odd derivative of the second can give one photon and three odd fields. Removing the factor \(-2J/h^3\) gives
\[
 (6P_3-2P_2)Z A_i+(P_2/2-P_3)h B'_i .
\]
The leading log has the cancellation \((hB'_i-6ZA_i)+\partial_iR=0\). The two coefficients of the variation cannot both vanish for a nonzero pair if the two tensors are independent.

I tested independence directly with the mixed determinant form \(R=Z^2+(xB x/2)(yB y/2)\), avoiding reduction by the same Fierz identity a second time. The coefficient of a four-label product of two alternating forms is the sum over six signed choices of the first pair. Prepending label 0 takes the left derivative on the triples used in DESCENT. In that order at \(\chi=e_0\) I get \(\partial_0 R=(3/2,-1,1/2)\) and \(U_0\cdot\partial_\chi(Z/h^2)=(-1,1,0)\). Thus the signed rows on \((P_2,P_3)\) are \((1,-3),(-1,2),(0,-1)\). The determinant of the first two is −1. This uses the first three vector signs reversed relative to the barred matrices in [SWY (A.6–7)](https://arxiv.org/pdf/2602.21281v1), consistently on both factors. The rank has no dependence on those signs.

## A two-parameter failure test and the surviving combinations

Hold the external source fixed. Take \(\chi_{\rm old}=(1+zh)\chi\), \(\lambda_{\rm old}=(1+\ell h)\lambda\). To this grade the shifts are
\[
 (\delta q,\delta P_1,\delta P_2,\delta P_3)
  =(8z-8\ell,2z,5z-2\ell,3z-2\ell).
\]
The even Jacobian is \(1+8zh\), from six radial rescalings and the derivative of the scale. Eight odd integrations contribute \(1-8\ell h\). The powers of transverse length in the leading terms are −4, −5 and −6, with odd degrees 0, 2 and 4. These give the remaining shifts directly. Consequently
\[
 \binom{\delta d_a}{\delta d_b}
 =\begin{pmatrix}-4&4\\1&-2\end{pmatrix}\binom z\ell .
\]
Its determinant is 4. Even arbitrary simultaneous values of the two singular rows can arise in a chart on the leading solution. A complete pair of linear invariants under these two changes is
\[
 I_q=q+2d_a=q+2P_2-6P_3,\qquad
 I_J=P_1+d_a+2d_b=P_1-P_2+P_3 .
\]
Both rows annihilate the shift, they are independent, and the shift has rank two on four coefficients. The weighted invariant of [TRANSFER (3)](../d347/TRANSFER.md) is \(3I_q-2I_J\). If a calculation supplies the density and the two-photon term on the **same** section, these combinations remove both chart parameters. This statement concerns the displayed reparametrisations only. For example allowing \(J_{\rm old}=(1+s h)J\) with fixed integration variables would shift \((P_1,P_2,P_3)\) by \((-s,-s,0)\), changing the weighted expression by \(-6s\) before any compensation on external marks.

One can see the spurious residues directly in the generators. Inverting the two neutral maps in the chain rule gives the first correction
\[
 V_{1i}\chi=(\ell-z)hU_i/2-zA_i\chi,\qquad
 V_{1i}\lambda_j=-\ell(hJ\delta_{ij}+A_i\lambda_j).
\]
In particular the quadratic odd term remains even at zero flux. Applied to the leading log, the coefficient of \(J/h^3\) at odd degree three is
\[
 (16z-16\ell) Z A_i+(2\ell-z)hB'_i .
\]
It cancels the shifted descent exactly. The divergence of this odd vector against flat coordinates uses a plus sign for the left odd derivatives. The even and odd contributions are \((\ell-8z)A_i\) and \(7\ell A_i\), respectively, cancelling \(D_i(\delta q\,h)\). Thus a regular projected transformation can contribute poles through derivatives of the leading light determinant while its own divergence stays regular.

## Physical scope

[Moosavian, Sen and Verma (1.13–14), (4.18–20)](https://arxiv.org/pdf/1907.10632v2) give gauge invariance on the full doubled 1PI space. Taking two charged derivatives of invariance gives the two changes of basis of DESCENT and a term proportional to the background equations times the second derivative of the transformation. The latter vanishes on a stationary family. In an invertible heavy block the derivatives of either stationary lift pair with zero, by the corresponding left or right heavy equation. This justifies the conditional regular-trace test on the projected charged form. It still requires a tangent symmetry, a compatible gauge slice and a regular projection. MSV §1 comment 6 discusses solvability for the additional fields. Solvability alone gives no uniform regular inverse on a family with mixed eigenvalues tending to zero. Comment 9 distinguishes local-coordinate changes and background independence and leaves a complete proof open there.

[SWY (2.9–12), footnote 4 and (2.14–26)](https://arxiv.org/pdf/2602.21281v1) identify the leading coordinates, address the exceptional gauge quotient and flag the off-shell picture dependence of the odd boundary prescription. At positive displacement the mixed legs of the Hessian have weight \(h\). Identifying a boundary supercharge on physical states therefore does not evaluate its action on this Hessian. In MSV (1.14) one would need the induced open transformation including the compensating gauge parameter and the ordinary-field variations through linear flux. An ordinary fermion variation must be retained until after differentiation. For the quantum measure MSV (5.2–5) includes self-sewings absent from the classical Hessian argument. None of these checks computes the marked finite subtraction or proves the required integrated comparison.

Run [check_ward_ref.py](check_ward_ref.py) for the independent alternating-tensor, rank, pullback and divergence checks. No specialist validation. The outstanding calculation is to evaluate the physical induced transformation, density and source on one projection and test the two invariant rows there, along with the separate finite hard terms in TRANSFER.
