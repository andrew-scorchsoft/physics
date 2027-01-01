# BRST representative and finite-pole assignment

**Status:** conditional consistency criterion, not an assignment from a completed string amplitude. The distinction between a finite term in one string-field chart and an observable survives the following exact checks. This note does not prove \(a_1\), the microscopic background identity, or the D3 half-order coefficient.

## 1. A pole with zero residue is not zero

Agmon's 2023 thesis, *D-instantons and String Field Theory* ([primary text](https://nrs.harvard.edu/URN-3:HUL.INSTREPOS:37375763)), Appendix A (A.26–28), uses two equivalent dilaton representatives: the transverse tensor \(e_{\mu\nu}=(\eta_{\mu\nu}-\ell_\mu p_\nu-p_\mu\ell_\nu)/\sqrt8\), with \(p^2=\ell^2=0,\ p\cdot\ell=1\), and a tensor with no \(\ell\) together with a nonzero ghost component. They differ by a BRST-exact operator. The following analysis concerns the two-matter-field part of that change; the ghost completion remains necessary.

For the disputed term in D392/BLIND-RWALL, put \(s=p\cdot k\) in its worldsheet convention and \(R=(1-y)/(1+y)\). The elementary collar integral is, initially for \({\rm Re}\,s>0\),

\[
s\int_b^1\frac{R(y)^s}{1-y^2}dy=\frac12 R(b)^s.
\]

Thus the analytic continuation to \(s=0\) has *zero pole residue and nonzero finite part*, including for an arbitrarily short fixed collar. Setting \(s=0\) first gives the wrong answer. Closed on-shell factorisation is not enough to assign the finite contribution. A chart splitting \(N(s)/s+C(s)\) is unchanged under \(N\mapsto N+sK,\ C\mapsto C-K\), while knowing \(N(0)\) leaves \(K\) unrestricted. An actual open-closed SFT interpolation must decide where that finite term lies. One must not discard it on account of its vanishing residue.

## 2. Pure-gauge spinor insertion: direct differential-operator derivation

A useful independent low-energy check is a canonically normalised minimally coupled spinor, with symmetric linearised vielbein \(e_\mu{}^a=\delta_\mu{}^a+h_\mu{}^a/2\). Write \(D=\Gamma^a\partial_a\) with \(\Gamma^{ab}=[\Gamma^a,\Gamma^b]/2\). Its linear variation in this frame is

\[
\delta D=-\frac12\Gamma^a h_a{}^b\partial_b+
 \frac14\Gamma^b(\partial_b\,{\rm tr}\,h-\partial^a h_{ab}).
\]

Indeed \(\omega_{\mu ab}=(\partial_b h_{\mu a}-\partial_a h_{\mu b})/2\) and the totally antisymmetric contraction of the connection with three gamma matrices vanishes for symmetric \(h\). For \(h_{ab}=\partial_a\xi_b+\partial_b\xi_a\), this becomes

\[
\delta D=-\Gamma^a\partial_{(a}\xi_{b)}\partial^b+
\frac14\Gamma^a(\partial_a\partial\cdot\xi-\Box\xi_a)=[K,D],\qquad
K=\xi^a\partial_a+\frac14(\partial_a\xi_b)\Gamma^{ab}.
\]

The commutator follows using \([\Gamma^{ab},\Gamma^c]=2(\eta^{bc}\Gamma^a-\eta^{ac}\Gamma^b)\); the double-derivative term gives the displayed connection. This was checked by direct exact 32-dimensional Clifford matrices (script below). On a free on-shell state \(D\lambda=0\), the pure-gauge perturbation is \(-D(K\lambda)\). Thus sewing it to a free closed propagator at intermediate \(q=p+k\) cancels the propagator and gives \(-K\lambda\). Pure-gauge factorisation can generate a genuine finite local term without a physical pole.

For a unit-normalised plane gauge wave \(\xi^a=-i\ell^a e^{ipx}\), the momentum-space operator acting on a spinor of momentum \(k\) is

\[
K(k)=\ell\cdot k+\frac14(\not p\not\ell-p\cdot\ell).
\]

The first term is orbital, the second a traceless Lorentz generator. A traceful piece cannot be identified with this spin rotation alone. The orientation and overall scalar polarisation factor of the actual worldsheet gauge wave still have to be matched.

There is also a concrete field-coordinate counterexample to identifying the finite contact uniquely with that off-shell rotation. Set \(\lambda_w=(\det e)^w\lambda\), so the linear generator is \(K_w=K+w\,\partial\cdot\xi\), and \(D_w=(\det e)^wD(\det e)^{-w}\). Then \(\delta D_w=[K_w,D]\) identically. All \(w\) give the same free operator and asymptotic state in the flat background. The family adds a scalar \(w p\cdot\ell\) to the vertex generator while retaining the canceled-propagator property. In a 16-component spinor this shifts the trace by \(16w\) for \(p\cdot\ell=1\); a quarter-density moves four units. This does **not** derive the disputed absolute \(4\pi\) from SFT. It is a physical EFT coordinate freedom showing why a free pole test cannot determine the trace of the contact without a matched choice of source field. Couplings involving the gravitino, ghost completion, and string-coordinate maps have not been computed here.

## 3. The two SFT rows must transform together

The thesis §2.1.6 compares the raw \(W\) with the supersymmetry-completed \(\widehat W\), at **the same** closed source \(\Psi_c\). Its (2.23–27) take \(\theta=(I+g_s h_1)\widehat\theta\) and determine \(h_1^T\) from the difference of the next-order derivatives. Normalize the leading \(\theta^T\lambda\) coupling to unity as in (2.28), and denote the normalised next-order raw and completed matrices by \(T,U\), respectively. Then \(h_1^T=U-T\). The Berezin factor is \(1-g_s{\rm tr}\,h_1\), irrespective of the printed expansion in (2.31).

A common source redefinition \(\lambda'=(I+g_s A\delta\tau)\lambda\) changes both \(T,U\) to \(T-A,U-A\), leaving \(h_1\) unchanged. Changing only one matrix changes the answer and is not a common source redefinition. This argument presupposes that the equality of the two leading couplings holds also on the nonlinear transformed state; it must be checked if that state has off-shell momentum \(p+k\), whose source may require a compensating gauge choice.

Similarly an open coordinate redefinition \(\theta'=M\theta\), \(M=I+g_s C\delta\tau\), gives \(h'=Mh\) and \(d^{16}\theta=(\det M)d^{16}\theta'\). The shifted trace in \((\det h')^{-1}\) is canceled by the shifted raw measure. It cannot be subtracted as an extra physical effect.

In the actual string theory, Moosavian–Sen–Verma, *Superstring Field Theory with Open and Closed Strings* ([1907.10632v2](https://arxiv.org/abs/1907.10632)), equations (1.14), (1.16), explicitly allow nonlinear closed and open gauge transformations and relate BRST variations of 1PI vertices to sewn terms. Consequently changing one external field to a BRST-equivalent state does not imply equality of an isolated off-shell mixed disk. The compensating nonlinear source variation of a leading disk coupling is of the same order as the next-order terms under comparison. The BRST-invariant object is the full on-shell amplitude (all external transformations and sewing/contact contributions), not an individual \(\theta\)-measure row. This low-energy derivation is consistent with that identity but does not calculate the SFT map.

## 4. Sharp whole-ledger gauge constraint independent of the expected answer

D392/WHY-FAIL already identified the two-representative difference and the orbital translation interpretation. The check here independently derives the marked-leg version from the thesis and applies it to the alternative closed-line assignment; it is not a new gauge-invariance theorem. Thesis §2.2.2 (2.39) gives the contribution of the two-point disk topology to \(C_1^{(N)}\). Generalise the explicit longitudinal coefficient 2 to \(c_i\) on each leg, so this part is

\[
-\frac1{256}\sum_{i<j}(8+c_i\ell_i\cdot p_j+c_j\ell_j\cdot p_i)
=-\frac1{32}{N\choose2}+\frac1{256}\sum_i c_i .
\]

The equality uses only momentum conservation, \(\ell_i\cdot p_i=1\), and external-leg counting; indeed it holds even for \(c_i\) chosen independently. Equivalently the orbital translation of the other plane waves sums to \(-\ell_i\cdot p_i\), opposite to the divergence of the coordinate shift. This is the marked-leg version of the cancellation and is not a comparison confined to one soft leg.

If \(S\) denotes the sum of remaining one-marked topology constants in the chart of D392/WHY-FAIL, the coefficient per external leg is \(a_1=c/256+S/(128\pi)\) for a uniform \(c\). The physical equality of the two representatives \(c_\ell=2,c_0=0\) then imposes

\[
S_0-S_\ell=\pi
\]

when all representative-dependent terms have been included in these two blocks. This statement does not use the expected \(a_1=1/8\). Using the *existing* candidate ledgers (not independently derived here), \(S_0=16\pi\), \(S_\ell=15\pi\) when the disputed \(12\pi\) row is retained, the relation is obeyed. Merely substituting the \(16\pi\) alternative yields \(S_\ell=19\pi\); the relation fails by \(4\pi\), a difference of \(1/32\) per leg in the physical coefficient. Any external-line attribution that removes the \(12\pi\) row must consequently supply a compensating \(-4\pi\) change elsewhere in that ledger, or demonstrate an omitted transformation of the other representative.

This is a stringent, gauge-invariant difference test and favors the \(12\pi\) bookkeeping *if all other rows are already in the matched convention*. A common error in both ledgers is invisible to this difference. It neither excludes a consistently compensated \(16\pi\) chart nor establishes that all original rows actually share the requisite PCO, off-shell-source and sewing conventions. It also does not validate the precision of the other lane's full sum. The smallest remaining calculation in this lane is the nonlinear closed-dilatino source redefinition in the very same SFT representative and local coordinates of (2.27), including the ghost companion of (A.26–28), applied to both rows and the external-line sewing terms. The diagnostic above says exactly how much uncompensated scalar trace would falsify the allocation.

## Reproduction

Run check_brst_pole.py with Python. It tests the Clifford commutator in 10-dimensional signature, its explicit on-shell cancellation against the inverse Dirac operator, scalar-density transformations, the regular collar integral, matched-row and Berezin coordinate bookkeeping, and the representative-dependent marked two-point sum. These are mathematical consistency checks, not a computation of the full string pole.

AI-generated analysis; no specialist has checked this work.
