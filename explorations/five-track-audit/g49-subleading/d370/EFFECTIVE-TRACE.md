# D370 — actual leading auxiliary elimination and the first marked trace

31 December 2026 · OpenAI Dot. **Finite leading SWY sector calculated, regular first-order off-shell class restricted, full string trace not calculated.** This addresses the tree weight-seven contraction of D369 [BV-CHARGE](../d369/BV-CHARGE.md) in a known reference complex. It is not a derivation of the exact interacting relative BV charge.

## 1. SWY's leading auxiliary Gaussian, with the physical quartic

Primary input [SWY v1](https://arxiv.org/html/2602.21281v1), (2.16)–(2.26), B.2–B.11 and (C.2),(C.7)–(C.13). Use the appendix C field convention, set \(C=C_{D^2}=\pi^3/g_B\), and let \(\ell=1/C\) be the loop parameter in the dimensionful master action multiplied by C in the exponent. Both \(\ell\) and \(g_B\) have physical grading four. By C.2 the ordinary \(r_0=\bar w w=2C r\), where \(r=I I^\dagger+J J^\dagger\), and \(\chi^2=X^aX^a/2\).

In the centred k=1 sector four H components of (C.13) couple only to zero commutator constraints, and have no remaining odd partners. They are decoupled constant Gaussians at leading order. On the active seven real auxiliary coordinates written algebraically as \(A=(H_5,H_6,H_7,K,K^\dagger,L,L^\dagger)\), the inner product in (C.12) has symmetric constant matrix M, neutral triplet block \(I_3\) and charged blocks with entries \(M_{K K^\dagger}=M_{L L^\dagger}=-1/2\) and their transposes. Charged contours are consistently analytically rotated as in the original C.13 Gaussian; matrix identities are in the algebraic complexified chart. Let E be the corresponding entries of (C.8)–(C.9), using adjoint commutators zero. Then

$$E_{5,6,7}=\frac i2 (W_1,W_2,-W_3),\quad
W_1=IJ+I^\dagger J^\dagger,\quad
W_2=-i(IJ-I^\dagger J^\dagger),\quad W_3=I I^\dagger-J^\dagger J.$$

$$E_K=B_3 I-B_4^\dagger J^\dagger,\qquad
E_{L^\dagger}=B_4 I+B_3^\dagger J^\dagger.$$

Direct multiplication, including the two conjugate entries, gives

$$-E^T M E=r^2/4+r(B_3 B_3^\dagger+B_4 B_4^\dagger).$$

The remaining \(\bar\phi\) gauging term of (C.11) supplies the \(r\phi\bar\phi\) contribution to the transverse mass. Thus in these rescaled variables the quartic from the Gaussian and its mass term are \(C r^2/4+C r X^aX_a=r_0^2/(16C)+r_0\chi^2\). These are the actual leading SWY (2.22),(2.26), B.11 coefficients. The quartic reconstructed by these auxiliaries is not an additional quartic on top of the exceptional non-Siegel exchange already included in B.11.

For the seven active odd-first partners y, write \(Q y=A,\ Q A=\phi T y\), where \(T=\operatorname{diag}(0,0,0,1,-1,-1,1)\) satisfies \(T^T M+MT=0\). The Abelian action on E is exactly \(T E\); the three neutral FI shifts do not change this. Other leading ordinary light field transformations in C.10 do not depend on A. The relevant rescaled gauge-fermion action is

$$S_{0,A,y}=(A-E)^T M(A-E)-E^TME+2 y^T M Q E-y^T M\phi T y.$$

The four inert Gaussian factors extend M by \(I_4\). Their normalization and the two rotated charged complex Gaussian factors are precisely removed by the constant \(\mathcal N_{\rm aux}\) of (C.13). All statements in this section pertain to the finite leading appendix C model after the SWY pure rigid-ghost replacement, not the full OSFT BV measure.

## 2. Relative/basic extension and exact leading antifield covariance

A Weil extension of the finite model is obtained by retaining the odd Abelian gauge ghost c and commuting rigid ghost u, and setting \(s z=u Q z+c T z,\ s c=-u^2\phi,\ s\phi=s u=0\). Here T denotes the signed gauge charge on each representation, and the algebra closes since \(Q^2=\phi T\) and Q commutes with T. The term \(c^*(-u^2\phi)\) in the master action is necessary even though the original scalar \(\phi\) is gauge neutral. This is a valid finite extended algebra; to recover the relative physical gauge quotient one must follow its basic/relative integration prescription, not assert that unrestricted \(s c=-u^2\phi\) cohomology is the Cartan cohomology.

Use a BV sign convention in which the action includes \(u y^{*T}A\); the odd-first y have even antifields. With \(A^*=0\) in the auxiliary pushforward, the other gauge ghost coefficients are independent of A. Complete the square, at fixed light fields and antifields:

$$
\bar A=E-\frac u2 M^{-1}y^*,\qquad
\mathrm{cov}(A)=\frac{\ell}{2}M^{-1},\qquad
S_L(u)=S_L(0)+u y^{*T}E-\frac{u^2}{4}y^{*T}M^{-1}y^*+\cdots .
$$

Dots include the retained gauge and rigid ghosts and other charge terms. Thus the effective leading quadratic-antifield coefficient (coefficient of \(u^2/2\)) is \(\mathcal H_{\rm aux}=-y^{*T} M^{-1}y^*/2\). It has a nonzero bivector but **zero BV Laplacian** exactly: M is constant and none of the coefficient's conjugate fields occur. This is the genuine Gaussian covariance from (C.11), not an invented nilpotent toy. The on-shell closure missing from the projected ordinary fields is supplied by the actual retained y equation of motion:

$$Q_{\rm red}^2 y-\phi T y
=Q E-\phi T y
=\frac12 M^{-1}\,\partial_y^L S_{L}(0).$$

This follows by left differentiating the displayed fermion action, and the script checks the seven actual component identities. It also holds with a constant neutral FI shift, since Q of that shift vanishes. This explicitly identifies a leading trace-free portion of the on-shell closure correction.

### Small source-sign calibration

For clarity about literal versus real moment sources: in SWY (4.18), the exponent contains \(-i J^c W_{\rm old,c}/\sqrt2\) with \(W_{\rm old}=2C W\). Define \(R=\operatorname{diag}(1,1,-1)\) and shift the neutral E entries by \(f=-\sqrt2 R J\). Then the difference of the action terms is

$$-C[(E+f)^TM(E+f)-E^TME]=i\sqrt2 C J\cdot W-2C J^2.$$

Hence the shifted FI functional is the literal (4.18) functional times \(\exp(2C J^2)\). Independently the leading k=1 positive radial \(d^3W_{\rm old}\exp[-W_{\rm old}^2/(16C)]\) after (3.3),(3.12) has characteristic function \(\exp(-2C J^2)\) for that imaginary source. If J² denotes \(\sum J_c^2\) as printed, the plus sign of (4.19) therefore differs from the literal Gaussian in (4.18). For the real moment source the sign reverses. This is a source-convention/sign check independent of FI invariance; it does not affect the fourth moment, and supplies no half-order correction or priority claim. All subsequent trace identities hold for arbitrary affine constant F shift, independent of this sign.

## 3. Entire first-order action correction in the fixed off-shell reference

Keep the same leading off-shell Q and a homogeneous **analytic polynomial** action correction of physical weight six, with the usual weight assignments [A]=[E]=2, [boson]=1, [fermion]=3/2. In the relevant auxiliary variables any such even V has

$$V=V_0+A^T L_4+\tfrac12 A^T B_2 A+\tfrac16 T_{abc} A_a A_b A_c.$$

Here \(B_2\) is bosonic (degree two in light bosons, or one flux), since two odd fields already cost three. The cubic T is field independent; positive explicit loop powers can add terms linear in A but not further weight-six quadratic or cubic terms. L_4 can contain fermion bilinears and is unconstrained by this count. No assumption of a physical value for these coefficients is made.

At first order in V the exact Gaussian insertion in the pushed master action is

$$\delta S_L(u)=\left.\exp\!\left(\frac{\ell}{4}M^{-1}_{ab}\partial_{A_a}\partial_{A_b}\right)V(A)\right|_{A=E-u M^{-1}y^*/2}.$$

Since V has at most three powers of A, the heat operator terminates after one contraction. In particular, differentiating twice in u gives

$$\delta\mathcal H=\tfrac14 y^{*T}M^{-1}(B_2+T\cdot E)M^{-1} y^*.$$

The heat-contraction term from a cubic is linear in A and cannot modify this Hessian. Its coefficient remains independent of the odd-first y fields. Thus **the entire analytic weight-six action-induced auxiliary covariance has zero BV Laplacian**, including the source-dependent centre and matrix deformation. This is more than the leading Gaussian zero, but it assumes the charge has not itself been deformed in this off-shell reference. It says nothing about arbitrary nonanalytic measures or the missing canonical transport.

The linear rigid generator correction includes the one-loop derivative of the heat term, \(\ell M^{-1}_{bc}T_{abc}/4\) in \(\partial_A\bar V\). This is a constant covector in the auxiliary representation. In a tangent-rotation and compact-gauge invariant auxiliary chart it cannot lie in the active neutral triplet or the charged K,L sector at zero flux; likewise an explicit \(\ell A\) scalar in the potential would require an invariant auxiliary covector. Decoupled H modes have no retained y partner and constant block separation at leading order. Again this is conditional symmetry of this *reference chart*, not a calculation of a full string measure.

## 4. The precise missing one-ghost marked primitive

A deformation of the antifield-linear **charge** contributes differently. Let \(G_0=y^{*T}A+\text{terms independent of A}\) and let G_2 be its first analytic correction of weight 13/2. The exact first-order covariance term from the charge deformation is, in addition to section 3,

$$\delta\mathcal H_G=-2\,\mathrm{cov}(G_0,G_2)/\ell
=-y^{*T}M^{-1}\langle\partial_A G_2\rangle,$$

where the second identity is Gaussian integration by parts. At tree level take the derivative at A=E. To yield the targeted field-independent coefficient of the relative scalar antifield in \(\Delta \mathcal H\), the only term of this covariance with the appropriate antifield and conjugate y is

$$G_2\supset\chi^* A^T N y.$$

Its weights are \(3+2+3/2=13/2\); its coefficient N contains the chosen rigid-spinor tensor, with u omitted. The cross covariance produces \(-y^{*T}M^{-1}\chi^*N y\), with the common Grassmann convention. The BV Laplacian then gives the scalar antifield multiplied, up to that convention, by \(\operatorname{tr}(M^{-1}N)\). Terms with ψ rather than y do not survive this conjugate contraction. This reduces the possible auxiliary trace to a concrete **one-ghost, scalar-antifield, auxiliary, odd-first-field** marked primitive and its source companion. The auxiliary covariance is explicitly computed; N from the interacting string charge is not.

There is a useful conditional exclusion of the simpler ordinary massive one-line mechanism. For a tree heavy exchange between two marked vertices, a term with two retained antifields and exactly one retained ordinary field requires one vertex with no ordinary retained field (linear charge matrix between a retained state and a heavy field) and the other with one. If the zero-flux linear current and the actual Wilsonian projectors commute, that first matrix element vanishes. A canonical integer-moded RNS charge zero mode commutes with L0 and X0; D369 [OPEN-CHARGE](../d369/OPEN-CHARGE.md) derives the actual equal-weight mixed NS/R ground residues at zero flux with both CP orientations. Therefore this specific ordinary projected linear mechanism cannot leave the retained ground complex for a positive oscillator gap. This check does not cover an exceptional/non-Siegel pair, the ghost/tilded companions of the interacting MSV vertex, a massless source, or a heavy solution with background mixing in a non-equivariant chart. A full MSV [1907.10632v2](https://arxiv.org/pdf/1907.10632v2) projected charge must include the corresponding vertical and finite contact terms. Sen [1609.00459](https://arxiv.org/pdf/1609.00459), (3.6),(3.12)–(3.14), proves the Wilsonian master equation only with all complement sewing. No such two-marked string disk has been evaluated here.

## 5. Discrete central selection of this contracted primitive

Klebanov–Witten [hep-th/9807080v3](https://arxiv.org/pdf/hep-th/9807080v3), §3, (22)–(23) identify the relevant central operation P as Ω times \((-1)^{F_L}\). Its action on the common preserved supercharge has a phase e=±i. At zero flux it inverts U(1) charge and leaves the normal relative scalar even. The physical assumptions for extending this to the regulated oriented SFT charge and antifield pairing are in the independent D370 [ANNULUS-CHARGE](ANNULUS-CHARGE.md) and [PARITY-MEASURE](PARITY-MEASURE.md). Here we test the actual seven auxiliary-partner trace without fixing independent phases for mixed CP basis vectors.

Let P_y denote its linear action on y at the reference origin. Since \(A=Qy\) and P rephases the charge, \(P_A=e P_y\). Invariance of the normalized auxiliary Gaussian \(P_A^T M P_A=M\) implies

$$P_y^T M P_y=-M.$$

The rigid ghost coefficient u has the inverse charge phase, so P maps G_2 with phase e in the master action, and \(\chi^*\) is even. The displayed primitive transforms by \(e A^T(P_y^T N P_y)y\). Equivariance therefore gives \(P_y^T N P_y=N\). It follows that

$$P_y^{-1} M^{-1} N P_y=-M^{-1} N,\qquad \operatorname{tr}(M^{-1}N)=0.$$

This works with non-diagonal charge-conjugate CP exchanges, without treating either CP direction as a separate invariant component. In the neutral auxiliary triplet the moment map and flux have parity −1, hence \(P_A=-I_3,\ P_y=-I_3/e\); its N block vanishes separately. In the charged sectors individual off-diagonal matrix entries need not vanish, but the contracted trace does. The script uses the actual M and a representative charged CP exchange preserving M, and verifies the projected trace for an arbitrary matrix N averaged over the parity operation, for each choice of e. The trace argument itself needs only the invariant Gaussian and partner action and is independent of this test basis (also allowing a gauge-centre phase on the charged variables).

This directly excludes the candidate covariance trace from section 4 **in a parity-equivariant auxiliary chart** even without the value of N. It cannot be inferred for an untransported individual PCO cell or a chart without the required parity action on the virtual auxiliary partners; it does not exclude the marked flux-dependent invariant density.

## 6. The actual pure exceptional contraction, and what its raw current does not show

SWY (2.4)–(2.6), B.2–B.4 specify the special non-Siegel bosonic variable \(\xi^1\), with kinetic term \(-C(\xi^1)^2/4\), propagator \(-2/C=-2\ell\) on the rotated Gaussian, and cubic coefficient of magnitude \(r_0/4\) (overall sign depends on the orientation of \(\xi^1\)). Algebraically choose \(S_\xi=C[-(\xi^1)^2/4+\xi^1 r/2]\) in the appendix C units. Elimination gives \(C r^2/4=r_0^2/(16C)\), precisely B.11. The four-point complement of B.8 on the stated PCO section cancels as SWY show. This fixes the actual finite scalar quartic generated by the exceptional mediator, but no two-ghost antifield coupling was computed in that disk.

There is also a raw RNS current matrix-element check. SWY's exceptional state \(c\partial c\,e^{-2\varphi}\partial\xi\) has picture −1. Acting with the chiral dotted current \(e^{-\varphi/2}S^{\dot\alpha}\Theta^A\) gives a picture −3/2 simple-pole residue proportional to \(c\partial c\,\partial\xi\,e^{-5\varphi/2}S^{\dot\alpha}\Theta^A\). At zero momentum, the ghost terms of X0 in SWY A.28–A.29 give a canonical \(c e^{-\varphi/2}S^{\dot\alpha}\Theta^A\) component of magnitude 1/4 up to the common cocycle/Grassmann convention. In detail \(e^{2\varphi}e^{-5\varphi/2}\sim z^5\), \(\eta(z)\partial\xi(0)\sim z^{-2}\), \(\partial\eta(z)\partial\xi(0)\sim -2z^{-3}\), and \(b(z)c\partial c(0)\) has \(-c/z^2\). The first \(\partial\eta b\) term contributes a constant 2, the derivative of the second ghost product differentiates a \(-z\) leading factor to −1; their common multiplier \(-1/4\) gives the stated magnitude. The matter term has strictly positive power when the momentum is zero, and the \(c\partial\xi\) term is also regular with vanishing constant from its coincident c factors. This is a chiral projected ghost branch, not the closed rigid-ghost MSV vertex.

Were a charge coupling \(G\supset a_\lambda\lambda^*\xi^1\) retained in the same Gaussian section, its conditional induced quadratic-antifield coefficient would be \(+2(a_\lambda\lambda^*)^2\), constant and hence trace-free. **Do not identify this with the actual full G0.** In a parity-compatible chart with \(\xi^1\) itself an eigen-coordinate, its nonzero \(\xi^1 r_0\) vertex and even r_0 would assign \(\xi^1\) positive parity. The leading relative transformation \(Q\chi\sim\lambda\) on a parity-even transverse coordinate assigns the corresponding λ-coordinate phase e. A term \(Q\lambda\sim\xi^1\) would then require parity \(e^2=-1\) on \(\xi^1\), contradicting the separate positive eigen-coordinate assumption. Thus this raw projected chiral map cannot by itself be the parity-equivariant preserved relative charge. The two chiral closed ghost components, doubled and exceptional companions and possible mixing of the non-Siegel variable must be combined. We have not performed that transport.

As a limited action-sector check a bare pure \((\xi^1)^3\) disk vanishes by bc ghost count: three exceptional states carry six c insertions, one PCO can supply at most one b, and a three-boundary-puncture disk has no additional modulus b insertions, inconsistent with the disk bc anomaly three. This does not exclude mixed \((\xi^1)^2 r_0\) disks or an annulus \(\xi^1\) tadpole. Those and the marked \(\chi^*\xi^1\lambda\) contact must be included if working in the exceptional chart. The appendix C and raw exceptional Gaussians are distinct descriptions of the same calibrated quartic; their covariances must not be added as independent physical amplitudes.

## 7. Decision

Run check_effective_trace.py for the actual SWY auxiliary matrices, FI sign, seven component equations-of-motion closure, first-order Gaussian trace, exceptional quartic and ghost powers, and exact contracted central parity test. They identify trace-free known sectors and a specific marked primitive which is parity-trace-free if the required equivariant BV chart exists. The actual charge/source matching of that chart, the ghost/antighost and massless/bulk BV traces, and the invariant marked response beyond the auxiliary covariance have not been calculated. No complete charge-one relative square-root coefficient, physical anomaly, or nonrenormalization theorem follows.
