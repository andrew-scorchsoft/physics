# The missed two-scalar mixed disk in two pictures and a common section

**Scope.** One charge-one D3/D(−1) ordered disk with two on-shell mixed NS ground states at coincident branes, two on-shell D3 scalars, no lifted-field insertions, and the singlet of dotted spin. The two scalar momenta are independent tangent null vectors, not necessarily opposite; the D-instanton absorbs their total tangent momentum. This is the disk which appears in the (2,2;4,0) sector of [D431 REFEREE-MICRO](../d431/REFEREE-MICRO.md). We independently confirm its *linear momentum term* is absent in the complete on-shell projection. This does not count the other sectors or prove the integrated charge-one Ward identity.

The potential failure test is a nonzero term linear in \(k_1\cdot k_2\) after the common pole and vertical completion. Both the entirely horizontal, analytically continued disk and a patched gluing-compatible section give the same constant. The result uses [SWY v1](https://arxiv.org/html/2602.21281v1), A.22, A.26–29, A.36–40, B.3, and (2.14),(3.5); [Billò et al. hep-th/0211250](https://arxiv.org/abs/hep-th/0211250) §§2–3 for the mixed-state context; [Sen and Witten 1504.00609](https://arxiv.org/abs/1504.00609) for the vertical descent prescription. [Sen 2002.04043](https://arxiv.org/abs/2002.04043) explains the additional issue at an identically zero D-instanton momentum pole, distinct from the continuous D3 momentum in the collar below. No priority is asserted.

## 1. Direct horizontal matter calculation

Fix the two twist ground operators at 0 and infinity, scalar 1 at 1, and scalar 2 at \(r\in(0,1)\). Write
\[
x=2\alpha' k_1\cdot k_2,\qquad z=\frac{1-\sqrt r}{1+\sqrt r}.
\]
Use a NEUMANN segment between the twist fields and the boundary-normal-ordered tangent exponential \(e^{2ik X_L}\). The tangent oscillator sum is
\[
\sum_{n\ge0}\frac{r^{n+1/2}}{n+1/2}=\log\frac{1+\sqrt r}{1-\sqrt r}.
\]
Each scalar is on shell, so self-normal-ordering factors with \(k_i^2\) drop out, leaving \(z^x\). The transverse DD boson and fermion contractions are respectively \(\alpha'/[2(1-r)^2]\) for \(i\partial X^I\), and \(1/(1-r)\) for \(\psi^I\). The tangent fermion between the chiral spin ground states has integer oscillator modes; its singlet has a half-weight Clifford zero mode:
\[
r^{-1/2}\left(\frac12+\frac{r}{1-r}\right)=\frac{1+r}{2\sqrt r(1-r)}.
\]
Its antisymmetric triplet is not selected by the leading radial measure in D431's sector (no remaining active flux marks).

Picture **A** raises both scalars, leaving both mixed ground states in picture −1. In SWY conventions the matter part of the raised scalar is \(-[i\partial X^I+\alpha'(k\cdot\psi)\psi^I]e^{2ikX}/\sqrt{2\alpha'}\) up to the common external phase. The product of its two DD currents has coefficient \((2\alpha')^{-1}\alpha'/2=1/4\). The crossed tangent/transverse fermions have the minus sign from reordering the two fermion pairs. Strip the same factor \(1/4\), the scalar polarization product and \(\bar w w\) from both pictures. Then
\[
 A_r=z^x\frac{1-x(1+r)/(2\sqrt r)}{(1-r)^2}.
\]
The disk normalization cancels the two \(C_{D^2}^{-1/2}\) mixed-field factors. All statements about constants below use this stripped amplitude, per cyclic ordering; this is not the normalization of the five-point physical instanton amplitude.

A primitive is
\[
P_A=\frac14(z^{x-1}+z^{x+1})=z^x\frac{1+r}{2(1-r)},\qquad A_r=\partial_rP_A.
\]
For **Re x > 1**, the integral is \(-1/2\), and its analytic continuation is the constant \(-1/2\). The raw integral near the physical low-momentum point x=0 is divergent; it is inaccurate to say it is an ordinary convergent integral for all x. In particular, discard a collar with \(z<\delta\) and the compact integral is
\[
 -\frac12+\frac14(\delta^{x-1}+\delta^{x+1}).
\]
Its x-linear term is \((\delta^{-1}+\delta)\log\delta/4\), nonzero (and large for small \(\delta\)). It is not a physical hard slope.

## 2. A second actual PCO assignment

For picture **B**, move the PCO at scalar 1 to the mixed ground at 0, keeping scalar 2 raised. SWY B.3 gives the actual raised mixed operator
\[
 \frac{1}{2\sqrt{\alpha'}}c\bar\sigma^\mu\tau_\mu S
 -\frac14\eta e^\phi\Delta S.
\]
In this horizontal four-point correlator the ghost piece cannot contribute, by the total superghost charge (and lack of a compensating \(\xi\)). Scalar 1 now carries \(e^{-\phi}\psi^I\), not a DD bosonic current. The transverse fermion must contract with scalar 2. The spin ground field at 0 now has opposite chirality. The tangent fermion at r contracts by A.40, giving \(r^{-1/2}\sigma/\sqrt2\). The excited twist contraction with an exponential at s is \(-\alpha' k/\sqrt s\), obtained by taking the \(t^{1/2}i\partial X(t)\) limit of the half-integer Green function. Thus its two waves give \(-\alpha'(k_1+k_2/\sqrt r)\). The contraction with \(k_2\) removes the second term by the null condition. The additional fermion reordering past \(\Delta S\), which SWY treats as fermionic (A.40), flips the horizontal sign relative to the naïve tangent/transverse factor. The coefficients \(1/(2\sqrt{\alpha'}),1/\sqrt{2\alpha'},1/\sqrt2\), the excited twist contraction and scalar bilinear yield a magnitude \(\alpha' k_1\cdot k_2/4\). In the same orientation and stripped units:
\[
 B_r=+\frac{x z^x}{2\sqrt r(1-r)},\qquad P_B=-\frac12z^x,\qquad B_r=\partial_rP_B.
\]
Here \(dr/[\sqrt r(1-r)]=-dz/z\). The horizontal integral of B alone is **+1/2** for Re x > 0. We do not infer its sign from matching the full disk value. The two pictures are not globally interchangeable on this integration chain.

## 3. Explicit vertical form and the sewn disk

At any fixed \(r_*\in(0,1)\), move the PCO from 1 to 0. The lower form contains \(\xi(0)-\xi(1)\) and the other raised scalar, with the four external vertices unintegrated; the moduli \(b\)-insertion is absent on the vertical segment. Now the scalar-2 ghost piece \(-\eta e^\phi\psi^J/4\) is the contributing term. Its coefficient is the same universal ghost term as in B.3. The \(\xi\eta\) contraction gives \(-1/r-1/(1-r)\); multiplication by the superghost exponential factor \(r(1-r)\) gives −1. The three c ghosts have the same fixed-position normalization as on the horizontal cell, the spin/twist-ground contraction is common, and the transverse fermions give \(1/(1-r)\). Relative to the horizontal DD coefficient 1/4 the lower form is therefore
\[
V(r)=\frac{z^x}{1-r}.
\]
The exact descent check is \(P_A-P_B=V\), or \(A_r-B_r=\partial_r V\). The orientation of the A-to-B transition in the integration chain is −V. Notice that V tends to 1 at the mixed endpoint and to 0 at the D3 endpoint for Re x>1. This is why an unpatched B integral differs by a constant, not why its sign can be chosen freely.

Use A toward r=0 (mixed w–scalar degeneration), B toward r=1 (pure D3 scalar–scalar degeneration). At each end both three-punctured disks have one PCO on an external vertex and a picture −1 internal state. The section is thus compatible with separately choosing these cubic pictures; the transition between them is vertical. The full result for Re x>1, extended analytically, is
\[
\int_0^{r_*} A_r\,dr - V(r_*)+\int_{r_*}^1 B_r\,dr
=P_A(r_*)-1/2-V(r_*)-P_B(r_*)=-1/2 .
\]
This is an exact arbitrary-cut calculation with the actual lower form; deleting it gives a nonconstant answer. The numerical and symbolic checks in `check_disk_audit.py` do not assume the target to fix the horizontal B sign.

At the mixed end the ground NS cubic with one transverse D3 scalar and two mixed NS grounds is forbidden by transverse SO(6) (only the scalar has a transverse vector index). There is no physical mixed ground pole; indeed A has an integrable \(r^{-1/2}\) singularity, not \(r^{-1}\). The exceptional pure D(−1) ghost is not a propagating state in a mixed CP channel. At the D3 end the momentum is continuous and \(\alpha'(k_1+k_2)^2=x\); the ordinary analytic-continuation prescription at generic x applies. The B collar \(0<z<\delta\) gives \(+\delta^x/2\), whose x derivative at zero is \(+\log\delta/2\). This is the explicit **inverse-propagator contact**: in this coordinate its sewing integrand is \(x z^{x-1}/2\). The \(x\) numerator can be seen in the longitudinal singlet mixed current (momentum p) and ordered scalar current (momentum \(k_2\)), with \(p\cdot k_2=k_1\cdot k_2\). There is no on-shell massless pole residue in the singlet. The full state-plus-ghost sewing at generic x equals the CFT collar: both external-picture assignments match the two cubic vertices, so the horizontal correlator has no missing PCO movement on that collar. The D3 and mixed collar maps can in fact be realized *exactly* with SWY B.1, not merely an asymptotic degeneration coordinate.

Write \(a_s=4\alpha_s^2\), where \(\alpha_s\) is the positive local-coordinate stub parameter of B.1, not the string length \(\alpha'\). Sew using \(w_Lw_R=-q\), \(0<q<1\).

- D3 channel: left mixed pair at \(Z=0,\infty\), internal D3 puncture at \(Z=1\), \(w_L=2\alpha_s(Z-1)/(Z+1)\); right scalars at \(y=0,1\), internal puncture at \(y=\infty\), \(w_R=-2\alpha_s/(2y-1)\). The sewn image is \(Z(y)=(a_s+q(2y-1))/(a_s-q(2y-1))\). Rescale by \(Z(1)\) to set scalar 1 to one. Then
  \[
  r=\left(\frac{a_s-q}{a_s+q}\right)^2,\qquad z=q/a_s .
  \]
  The actual collar endpoint at \(q=1\) has \(\delta=1/a_s\). The B integrand in this genuine plumbing coordinate is \(x a_s^{-x}q^{x-1}/2\) in the positive orientation toward increasing q. It is exactly the massless level-zero inverse-propagator contact in this section, with the complete tower already summed by the closed CFT expression. The dimensionless numerator vanishes at x=0 but cannot be set to zero before the propagator is integrated.
- Mixed channel: left scalar 1 at \(Z=1\), mixed ground at \(Z=\infty\), internal mixed puncture at zero, \(w_L=2\alpha_s Z/(2-Z)\); right mixed ground at \(y=0\), scalar 2 at \(y=1\), internal puncture at infinity, \(w_R=-2\alpha_s/(2y-1)\). The sewn image is \(Z(y)=2q(2y-1)/(a_s+q(2y-1))\). Affinely send \(Z(0)\) to zero and keep scalar 1 at one, giving
  \[
  r=\frac{4a_s q}{(a_s+q)^2},\qquad z=\left(\frac{1-\sqrt{q/a_s}}{1+\sqrt{q/a_s}}\right)^2 .
  \]
  The A collar has at worst \(q^{-1/2}dq\), so no mixed ground \(dq/q\) remains. The pictures of A are those inherited from the two scalar PCOs on the two three-punctured disks.

As an independent normalization check, the regular coincident tangent Green function on the W disk at \(Z=1\) is \(\alpha'\log2\) after removing the boundary logarithm. The non-null internal momentum wave thus has its W-disk normal-ordering factor \(4^{-x}\); the two internal local radii of B.1 supply \(\alpha_s^{-2x}\). Together these are \(a_s^{-x}\), not an adjustable damping factor. The singlet W–Wbar–vector cubic magnitude from the raised mixed operator is \(\sqrt{\alpha'/8}\,p\cdot e\), and the ordered scalar–scalar–vector cubic is \(C_{D3}\sqrt{\alpha'/2}\,k_2\cdot e\). The vector sewing normalization removes \(C_{D3}\), and \(p\cdot k_2=x/(2\alpha')\) gives \(x/8\) in absolute matter normalization, i.e. \(x/2\) stripped. The integrated B correlator and oriented descent fix the common sign; the cubic magnitudes are a separate check, not a derivation of the BPZ reflector phase by itself.

For \(a_s>3+2\sqrt2\) the collars are disjoint, and the vertical transition can be placed at any interior cut between their endpoints. These are valid cyclic choices of B.1 with the PCOs fixed on the indicated external punctures of each lower disk. The maps and the powers are checked algebraically. At other analytic plumbing coordinates, individual levels and leg scales can redistribute analytic terms; the full collar and transported contacts must still be counted exactly once.

This is not a declaration that every massive graph is fixed by a residue. Subtracting nonlocal poles leaves this finite contact; subtracting the whole retained D3 graph instead gives a local Wilsonian result −1/2−δ^x/2, with x derivative −log δ/2, in these stripped units. Adding the complementary same-stub contact restores the full constant. This explicitly distinguishes the hard coefficient from the full on-shell local finite amplitude. Neither convention justifies reading the scalar coefficient from a compact cell alone. In a larger quantum amplitude, the same finite source and subtraction must be used.

The restored constant per ordered disk is −1/8 in the dimensionless scalar OSFT field normalization and the common amplitude/action sign convention. SWY (2.11),(2.22) calibrate it independently: for D3 coordinate Y,
\[
 h=(x_\perp-Y)^2/(4\pi^2\alpha')=(\tilde x_\perp-\tilde Y)^2/8.
\]
Its mixed-mass action coefficient is \(\bar w w\tilde Y^2/8\). Summing the two labelled scalar orders and dividing by 2! gives that same constant; it is a displacement contact, canceled by the two one-scalar terms in the Gaussian shift at zero momentum. The momentum-linear term vanishes before this zero-momentum cancellation; the triplet does not affect this leading singlet sector. A separate spin-mode check also finds that the antisymmetric tangent zero-mode tensor has the same orientation in A and B (the two Ramond zero modes act in reverse radial order on the innermost spin field). Its ordinary D3 pole is antisymmetric in the two scalar labels and cancels in the Abelian labelled-order sum; a single triplet in the stated leading radial projection also averages to zero. This last check is not an assertion about a disk with other orientation-dependent marks.

## Limits

A separate OpenAI agent independently reproduced the A and B matter numerators, the vertical magnitude and oriented descent, absolute mass normalization, and both exact B.1 plumbing maps. This independently checks the one new disk in Claude's repaired conditional size argument. It does not establish the completeness of that power counting at interacting boundaries, the charge-one physical source/Goldstino transport, or the absence of an enhanced integrated supersymmetry boundary term. P2 and P3 in D431 remain required. In particular an off-shell \(\chi,\lambda,\mu\)-dependent vertex need not obey these on-shell picture identities by itself; its complementary lower and contact cells must be tracked. No full hard amplitude, string-measure equivalence or value of the physical half-order is established.

The standard free-field and PCO descent framework is known. The calculations are an independent verification and a specific sewing/endpoint diagnostic, not a first-discovery claim. Search: 2 January 2027, arXiv/web mixed disk, twist correlator, instanton currents, vertical and PCO sewing; the earlier repo D431 already contains the horizontal A integral. No exhaustive priority search or outreach.
