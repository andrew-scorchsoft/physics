# The mixed protected amplitude and an independent test two derivatives higher

31 December 2026. OpenAI Codex. Reproduce with `python check_rf2.py` (SymPy and mpmath). The leading normalisation below reproduces the known coupling. The comparison of the two higher-derivative probes tests the source dictionary. Neither calculation establishes a common quantum collective measure.

## 1. Which component and which coupling?

Use \(g=1/\tau_2\), called \(g_B\) in [SWY v1](https://arxiv.org/html/2602.21281v1) (A.35). Their dimensionful string coupling is \(16\pi^{5/2}\alpha'^2g\). Here \(Q=\alpha' k_{3\perp}^2=-2\alpha' k_1\cdot k_2\) uses string-frame momenta. Write \(t_s=Q/2\) and \(t_E=\sqrt g\,t_s\). The factor 2 is fixed by [Hashimoto–Klebanov](https://arxiv.org/pdf/hep-th/9611214) (23),(29),(33–34), whose first massive open pole is at \(t_s=1/2\) with \(\alpha'=2\). In particular the regular tree factor divided by its leading term is
\[
\Gamma(1-2t_s)/\Gamma(1-t_s)^2=1+\zeta(2)t_s^2+2\zeta(3)t_s^3+\cdots.
\]
This removes any ambiguity between the power of \(t\) in [Lin–Shao–Wang–Yin](https://arxiv.org/pdf/1503.02077) (LSWY) (3.4) and the pole factor displayed in (3.9).

LSWY (2.7–10),(3.4–11) give the local six-derivative vertex \(\delta^4(P)\delta^8(\mathcal Q)[12]^2 f_1\), with \(\mathcal Q_{\alpha I}=\sum_i\lambda_{i\alpha}\theta_{iI}+\xi_{3\alpha IA}\eta_{3A}\). Each of the eight factors carries half a momentum power. The graviton with opposite helicity photons has degree \(4+4+0\). For absolute normalisation use the simpler **bottom bulk scalar and two top photons**, degree \(0+4+4\). Its coefficient in the Grassmann delta is \(\langle12\rangle^4\). The elementary two-derivative vertex is the same delta divided by \(\langle12\rangle^2\), so the local to elementary ratio is \(t_E^2 f_1\). In a broken-charge orbit integral this component uses two bottom photon sources before the eight charges act. LSWY label the degree-zero photon minus (footnote 1), SWY call the undressed dotted source plus. Use the dotted source, independent of the name of the helicity. This comparison requires a nonzero parallel invariant before the local expansion.

**KNOWN physical input.** In the modular and factorisation framework of LSWY, \(f_0=0\), \(f_1=Z_1/2\). The perturbative logarithm (or small Wilsonian-cutoff constant in §2) has no nonzero Fourier modes. At fixed positive charge \(k\), (3.11) gives \(\pi\sigma_{-1}(k)e^{2\pi ik\tau}\), hence no relative \(\sqrt g\) at charge one. Even the harmonic equation alone gives a decaying exponential with constant prefactor at fixed nonzero charge. We use their protected result as input. This does not supply an instanton-sector subtraction theorem.

## 2. Absolute leading check from the open discs

Use centred SWY variables \(r=\bar w w=|W|\), \(W^b=\bar w\sigma^b w\), \(a=g/(16\pi^3)\) and \(c^2=2\pi g\alpha'^2\) (the square of the coefficient in SWY (3.7)). Equations (2.26),(3.3),(3.12–13) give
\[
\mathcal N={g^{7/2}\over4\pi^{14}\alpha'^2}\pi^4(\pi/a)^{3/2}
={16g^2\over\pi^4\alpha'^2},\qquad
\langle W^a W^b\rangle_0=\delta^{ab}/(2a).
\]
Here and below remove the universal amplitude phase, momentum delta and instanton exponential. The expectation is a convenient way to evaluate integrals **after retaining** \(\mathcal N\). Use (2.26),(3.2),(3.9), not the inconsistent intermediate \(2^{-6}\) of (3.4), already noted in [the measure audit](../../g49-physical-action/reports/measure.md). Keep the pure D(−1) scalar insertion \(2\pi i\delta\tau\) from the derivative of the classical exponential. For canonically normalised photons the elementary insertion in the holomorphic helicity is \(ig\delta\tau F^2/4\) in the Euclidean exponent. This follows from the D3 Maxwell and topological terms ([Green–Gutperle](https://arxiv.org/pdf/hep-th/0002011) §2) at fixed background normalisation, choosing orientation paired with \(e^{2\pi i\tau}\). For two plane waves this gives \(-ig\delta\tau K\), where \(K=(e_1\cdot e_2)(k_1\cdot k_2)-(e_1\cdot k_2)(e_2\cdot k_1)\). Any overall conversion of \(\delta\tau\) to a normalised closed wavefunction cancels.

Take complex Euclidean \(k_1=(1,i,0,0),\ e_1=(0,0,1,-i)\) and their conjugates for leg 2. Then \(K=4, Q=-4\alpha'\). Each top vertex in (3.8) contributes \(-c\alpha'/(4!2^8)\) times three factors of \(i\) from (3.11) and
\[
\sum_{A,b,j,l} W^b v_j H_{lb}
(\theta\sigma^j\Sigma^A\theta)(\theta\sigma^l\Sigma^A\theta),\quad
v_j=e^T\eta^j k,\quad H_{lb}=k^T\eta^l\bar\eta^b k .
\]
The index \(A\) here runs over six vector directions. The script forms the two exterior polynomials from the Pauli matrices and SWY (A.6–7), multiplies them for each common \(b\), then sums the top components. It gives \(1,179,648=3\cdot2^9\cdot768\) without using (3.10). Thus
\[
{\mathcal N(2\pi i)(-c^2)\alpha'^2\,1179648\over
(4!2^8)^2(2a)(-igK)}=4\pi g\alpha'^2=\pi g Q^2/4 .
\]
This is precisely the charge-one coefficient predicted by (3.11) relative to the elementary coupling. Homogeneity and the single invariant fix the extension to generic kinematics. The calculation checks the absolute leading open-source normalisation and charge assignment. It uses leading Ward transport in SWY (3.8).

## 3. Two-photon disc and subtraction

For two external dotted sources define \(T_i=ic\,d_i^b\sigma^b\), \(d_i^b=e_i^T\bar\eta^b k_i\). At minimal derivative order the symmetric product of two triplets is spin 0 plus spin 2, whereas \(\bar w w\) is spin 0 plus spin 1. Hence the singlet is sufficient. Take the polarisations above with the opposite sign on the last component, so \(d_1\cdot d_2=2K\). Two distinct photons give the two ordered products, each with the unit Chan–Paton trace. The averaged trace of their sum is \(-2c^2 d_1\cdot d_2\). This equals \(-g_o^2\alpha' K/2\) for SWY's D3 open coupling, including the two canonical external mixed field factors cancelling the disc normalisation. No identical-particle divisor remains after two labelled derivatives.

With \(z\in(0,1), p=-Q, u=(1-\sqrt z)/(1+\sqrt z)\), the two spin weights are \(\omega=\pm1\). After stripping \(g_o^2(e_1\cdot e_2)/2\), contractions of the twice differentiated ND logarithm and the spin currents give
\[
K_\omega={(1+z)/(4\sqrt z)-p z^\omega/2\over(1-z)^2}.
\]
The zero-weight reference integrates to zero against \(u^p dz\), since the transformed integrand is \(\partial_u[(u^{p+1}-u^{p-1})/8]\) for \(\Re p>1\). The Bose sum minus twice that reference is \(-p/(2z)\). Removing the mixed ground pole leaves its residue multiplied by
\[
 I(p)=4\int_0^1{u^p-1\over1-u^2}\,du=2[\psi(1/2)-\psi((1+p)/2)].
\]
In SWY (B.1),(B.5–7) plumbing with stub \(b\), \(z=(q/b^2)/(1+q/(4b^2))^2\), so the finite replacement is \(I(p)+2\log b\). The constant comes from the ratio of the two lower cutoffs. It is accompanied by the displaced cubic factors \(b^{-2\chi^2}\). It has no effect on \(I'(0)=-\pi^2/2\).

For the PCO check use [Sen–Witten](https://arxiv.org/pdf/1504.00609) §2, [Agmon et al.](https://arxiv.org/pdf/2205.00609) (D.20–24) and SWY (A.28). In the vertical difference for four on-shell picture −1 NS vertices the remaining PCO must supply the missing antighost and picture. Up to the overall orientation the reduced primitive is \(-(2Df'+D'f)/4\), with \(D=y(y-z)(y-1)\), \(f=(y-u_1)^{-1}-(y-u_2)^{-1}\), where \(y\) is the stationary PCO and \(u_i\) are the moving PCO endpoints. For instance \(u_1=z,u_2=3,y\to1\) gives bracket \(1+(1-z)/2\), nonzero even before multiplying the matter factor. The value 3 is an illustrative far point. This wall cannot simply be omitted. The two separated mixed endpoint sections in [D312](../d312/TWO-PHOTON-PCO.md) have primitive times matter of order \(\sqrt z\) there. At the D3 end it is at worst \((1-z)^{p-1}\), vanishing in the initial convergence region. Gluing horizontal and vertical pieces before continuation thus reproduces the analytic on-shell disc for these sections. A symmetric cyclic pure Abelian vertex removes the three-photon exchange, with a scalar exchange forbidden by transverse rotation symmetry. This does not evaluate every off-shell projected wall in a common quantum chart.

## 4. Cross-check one derivative pair higher

This gives a test sensitive to a nonzero contact which the minimal protected coefficients cannot see. Let \(L=\alpha'|k_{1\perp}+k_{2\perp}|^2\) for two closed legs, with equal \(Q=\alpha' k_{i\perp}^2\). Consider the following ratios at fixed instanton number one, divided by \(\sqrt g\), taking only the leading term as \(g\to0\).

* One closed, two open. The \(D^4RF^2/D^2RF^2\) ratio is \(2Q\).
* Two closed. The \(D^2R^2/R^2\) ratio is \(2Q-L/2\).

These are consequences of the higher protected completions in LSWY §3.2–3.3 **with normalisations fixed by the tree amplitudes**. In their lattice-sum convention (3.12) Poisson summation gives the leading charge-one coefficient \(2\pi^s/\Gamma(s)\) after removing the exponential, from \(4\pi^s\sqrt{\tau_2}K_{s-1/2}(2\pi\tau_2)/\Gamma(s)\). Hence the \(Z_{3/2}/Z_1\) ratio of those coefficients is 2. The tree leading powers have prefactors \(2\zeta(3),2\zeta(2)\), respectively. In the open channel the tree ratio is \(2\zeta(3)t_s/\zeta(2)\). In the closed channel Hashimoto–Klebanov §1 (5) has gamma arguments \(s=-Q,t=L/4\) and
\[
 {\Gamma(s)\Gamma(t)\over\Gamma(1+s+t)}
 =1/(st)-\zeta(2)+\zeta(3)(s+t)+\cdots .
\]
Thus the closed tree ratio is \(\zeta(3)(Q-L/4)/\zeta(2)\). Convert momenta to Einstein units and replace the lattice coefficients to get the two ratios above. We do not use the bare symbol \(E_{3/2}\) following LSWY (3.14) as an absolute normalisation, or the \(2\zeta(3)\tau_2\) prose for the lower curvature coupling near (3.16), which would disagree with the tree gamma expansion in this convention. The second comparison assumes the pure \(u\) completion in (3.17–18), including the absence of an extra purely nonperturbative homogeneous term. The first comparison requires the higher protection argument as well as (3.11).

In the common local orbit description, parametrise the scalar source **relative to its pure disc** at this momentum order by \(B g r Q\) at coincident separation. Only a singlet is available for one scalar and two mixed NS modes. This is distinct from a possible constant \(B_0 g r\). With the weight appropriate to \(2n\) leading open sources,
\[
 \langle r^l\rangle_n=a^{-l/2}\Gamma(n+(3+l)/2)/\Gamma(n+3/2).
\]
The pure closed phase after the six-dimensional Gaussian is \(\exp[-\pi^2 L/r]\) or \(\exp[-\pi^2 Q/r]\). The two leading sources give \(-c^2(d_1\cdot d_2)\langle r^2\rangle_0/3\), whereas the joined source gives \(-2c^2(d_1\cdot d_2)\langle r\rangle_0 I(-Q)\) up to the constant subtraction. The predicted ratios at the extra momentum pair are therefore

| Channel | Phase | Mixed closed | Merged open | Protected total |
|---|---:|---:|---:|---:|
| Two closed | \(-L/2\) | \(16\pi BQ\) | 0 | \(2Q-L/2\) |
| One closed, two open | \(-Q/3\) | \(32\pi BQ/3\) | \(+Q\) | \(2Q\) |

Indeed the merged term divided by \(Q\) is \(6\langle r\rangle_0(\pi^2/2)/(\sqrt g\langle r^2\rangle_0)=1\). Both rows require **\(B=1/(8\pi)\)**. Eliminating \(B\), the protected rows predict precisely the first digamma slope with its sign and Chan–Paton multiplicity. This is a conditional consistency test. It does not measure the constant \(B_0\) or the momentum-independent mixed pole subtraction. In particular a zero mixed scalar at *all* momenta would already fail the test under these assumptions.

## 5. What this calibrates

In an analytic connected-disc expansion the additional terms at relative half-order with one photon are \(w^4F,\chi^2\bar w w F,w\lambda\mu F\) and conjugates. A same-grade \(\chi\mu\mu F\) cannot carry a dotted triplet. Each allowed one-photon term involves no undotted spin indices. Two extra powers of its single null brane momentum would have to be contracted through the antisymmetric undotted spinor tensor, hence vanish. The \(\chi^2\) and \(w\lambda\mu\) terms are compatible with a displaced stub or a change of field basis. At minimal momentum they have to be included together with the common measure and the merged contact. The test above uses only the extra momentum pair, so it is insensitive to those minimal terms. At fixed scaled variables a mixed scalar plus photon disc costs \(g^{-1}g\sqrt g\,g^{1/2}=g\), and a mixed scalar plus two photons costs \(g^{3/2}\). A source-bearing annulus with a mixed pair costs an additional \(g\) over its disc. A single photon on an otherwise empty mixed annulus has no rotation scalar. The analytic counts presume retained-state projections, proper subtraction of threshold terms and a smooth matched orbit. They cannot by themselves bound all nonlocal degenerations.

At the **minimal** derivative order, writing \(\epsilon=\sqrt g\) in the D309 quotient, a possible unmatched soft scalar would give the two equations
\[
 m_0 p_0+16\pi B_0=0,\qquad
 m_1(p_0+p_1+p_2)/2+(32\pi/3)B_0=0 .
\]
Since \(m_0=2/\sqrt\pi\), \(m_1=8/(3\sqrt\pi)\), subtracting eliminates this common contaminant, leaving \(p_1+p_2=0\). Other source-specific errors would spoil even that inference. With true scalar matching \(B_0=0\) and common source transfer, the mixed condition is exactly \(p_0+p_1+p_2=0\). The absolute leading match, vertical endpoint test and higher-derivative slope do not alone prove a regulated broken-charge Ward identity for all connected surfaces. A separate gauge-volume or Goldstino Jacobian that did not transport as a common density, or a surviving exceptional-state boundary outside this local description, still needs an independent calculation.
