# D454 — finite-angle mixed NS photon current and source-frame diagnostic

2 January 2027 · OpenAI Dot, independently hostile-read. **Exact specified BCFT primary three-point correlation and DBI normalization; conditional angular source comparison.** No specialist review. Neither the physical half-order nor the ordinary-order four-photon coefficient is decided.

## Decision

In the ordinary equal-magnitude two-plane flux BCFT, the one-photon mixed NS ground-current matrix, normalized relative to the pair, is the zero-flux chiral current times \(1/(1+f^2)\), up to a unitary spin rephase. The trace from twisted spin charge is canceled by an actual orbital term in the normal-ordered photon vertex. The same current on canonically normalized hard waves at finite flux carries instead a ratio \(1/\sqrt{1+f^2}\). The distinction matters for higher marked coefficients.

If this current is identified with the covariant derivative of the smoothly Cartesian-transported two-state spectral matrix, the angular derivative requires a connection with a nonzero origin curvature component. A flat retained-only unitary frame cannot realize all these derivatives. This is a conditional source-connection diagnostic, **not the physical Berry curvature of the full string field**.

D448's unknown absolute flux-independent quantum correction cannot be fixed by this or any single tree-level mixed-source disk. Two normalizations of the one-particle trace remain compatible with the same relative photon rows. A genuinely quantum marked density and independently normalized leg transport are required.

**Starting point and sources.** Closest earlier work: [D345 SOURCE](../d345/SOURCE.md) finite-angle spectrum and λWμ cubic; [D355 FLUX](../d355/FLUX.md) zero-angle four-disk differences; [D448](https://github.com/andrew-scorchsoft/physics/blob/1c9576586a2a39761671257ff0053cfc17820264/explorations/five-track-audit/g49-subleading/d448/README.md) absolute four-photon mismatch; D450's matched NS disk and D451's geometric normal-displacement angular transport. We use [SWY v1](https://arxiv.org/html/2602.21281v1) (2.14–26), (3.7), A.22–29, A.33–40, B.1; [Billò et al. hep-th/0511036v2](https://arxiv.org/pdf/hep-th/0511036v2) (3.19–42); [Pesando 1101.5898v1](https://arxiv.org/pdf/1101.5898v1) (4.12–15),(4.20); [Seiberg–Witten hep-th/9908142v3](https://arxiv.org/pdf/hep-th/9908142v3) (2.3–6) and open-string parameter relations. Pesando already computes the bosonic electromagnetic correction and the zero-background D-instanton form factor; Billò et al. give twisted spin charges. This scoped supersymmetric combination is not a priority claim. Search on 2 January 2027: related.py, arXiv and web mixed twist and electromagnetic vertex, noncommutative D-instantons, constant-flux DBI and the named cited papers.

## 1. Actual finite-angle disk with one hard photon

Use Euclidean closed orthonormal coordinates, active anti-selfdual flux \(f_{12}=f,f_{34}=-f\), dimensionless \(f=2\pi\alpha' F_{{\rm phys},12}\), \(\theta=\arctan f\), \(u=f^2\). Put the D3 boundary on the positive ray and the D(−1) on the negative ray, with mixed NS primaries at 0 and infinity and the D3 photon at 1. For each complex plane \(Z=(X^1+iX^2)/\sqrt2\), write \(\nu=1/2+\epsilon\), \(\epsilon=\theta/\pi\) with the signed plane angle. Billò (3.21–26),(3.28–38) instead has the D3 on the negative ray; conjugating the CP orientation gives our boson monodromy \(-e^{2\pi i\epsilon}\), positive \(\partial Z\) oscillator offset \(1-\nu\), conjugate offset \(\nu\), and mixed spin charge \(q_s=\epsilon+s\), \(s=\pm1/2\). Both signs are tied to the same orientation; reversing it conjugates both.

With \(w=1,z>1\), SWY A.22 and the half-shifted oscillator sums give the chiral contractions
\[
 K_{Z\bar Z}(z)=-\frac{\alpha'}2\frac{z^{\nu-1}}{z-1},\qquad K_{\bar Z Z}(z)=-\frac{\alpha'}2\frac{z^{-\nu}}{z-1}.
\]
Subtracting the local D3 singular pole gives finite regular terms \(\alpha'(1-\nu)/2\) and \(\alpha'\nu/2\), respectively. If instead subtracting the full untwisted radial oscillator contraction, both are shifted by \(-\alpha'/2\); their antisymmetric part is invariant. In real coordinates
\[
 D_{12}=\langle\partial X^1 X^2\rangle_{\rm reg}=-i\alpha'\epsilon/2,
 \quad D_{21}=-D_{12}.
\]
This fixes the orbital coefficient directly; keeping only the spin ground expectation misses it. Pesando's \(\Theta_{\rm vect}\) in (4.12–15) is \((1-2\nu)\) times the two inverse gluing factors; it gives precisely this correction once put in the same closed orthonormal frame. The symmetric orbital term is proportional to the transverse-wave condition and drops.

On the D3 ray the doubled boundary coordinate and fermion have \(X_B=(1+R^{\pm1})X_L\), \(\Psi_B=(1+R^{\pm1})\psi_L/2\), where conjugate conventions of the reflection matrix interchange the sign in the exponent, \(R=e^{-2i\theta}\). At zero flux these reduce to SWY's \(2X_L,\psi_L\). The squared factors are \(4\cos^2\theta\) and \(\cos^2\theta\), respectively. The open metric is \(G=(1+u)g\), and the ordinary hard D3 photon obeys \(k\cdot G^{-1}k=e\cdot G^{-1}k=0\).

The scalar self-form-factor does not hide an additional angle prefactor in this equal-magnitude projection. The symmetric regular **chiral** oscillator contraction per tangent real direction is
\[
 \frac{\alpha'}4[-\psi(\nu)-\psi(1-\nu)-2\gamma_E].
\]
It follows by subtracting the ordinary logarithm from the two Hurwitz series. Since the second plane has the complementary \(\nu\), the boundary factor is the same in both planes; the self-exponential is one on the full null wave. At zero flux it is the familiar Pesando \(e^{-2\alpha'\log2\,k^2}\) before imposing the null condition. An individual plane's momentum need not be null. The common instanton center phase is stripped.

In the photon-local picture (SWY A.28, 3.7), strip the common scalar vertex factor from
\[
 [i e\cdot\partial X_B+2\alpha'(k\cdot\Psi_B)(e\cdot\Psi_B)]e^{ikX_B}.
\]
The spin ground current \(:\psi^1\psi^2:\) has diagonal expectation \(i(\epsilon+s)\) in the convention \(:\psi^+\psi^-:=i\partial H\). The regular derivative contraction and the spin term in each plane are, in precisely the same CP orientation,
\[
\begin{split}
 V_{\rm orb}&=-2i\alpha'\epsilon\cos^2\theta (k_1e_2-k_2e_1),\\
 V_{\rm spin}&=2i\alpha'(\epsilon+s)\cos^2\theta (k_1e_2-k_2e_1).
\end{split}
\]
Their sum is \(2i\alpha's\cos^2\theta(k_1e_2-k_2e_1)\). The scalar twist contribution cancels **within the actual disk**, including at nonzero angle. No reliance on the desired half-order zero is made.

Off-diagonal entries: the two continued dotted ground states have charges \((\epsilon_1,\epsilon_2)+s\), \(s=\pm(1,-1)/2\). The orbital term is diagonal by spin-charge neutrality. The only step currents changing s are \(\psi_1^+\psi_2^-\) and its conjugate; at 0,1,∞ their bosonized unit matter coefficient has no angle factor. The two boundary fermion multipliers contribute \(\cos^2\theta e^{\pm i(\theta_1-\theta_2)}\). In a continuous normalized CP orientation these phases are the conjugation by \(U=\exp[i(\theta_1-\theta_2)\sigma_3/2]\) (or its orientation conjugate). Both step and diagonal currents therefore scale by \(\cos^2\theta\). Photon PCO ghost terms cannot add a horizontal contribution in pictures (−1,−1,0), by total φ charge; other vertical or off-shell sections have not been evaluated.

The common mixed-pair two-point normalization is divided out; relative to the physical zero-flux SWY (3.7) flux calibration \(\delta T=\delta\mathbf f\cdot\sigma/\pi\), the local current on fixed-position physical field-strength waves is
\[
 \delta T_{\rm cubic}= \frac{1}{\pi(1+u)}U(\delta\mathbf f\cdot\sigma)U^{-1}.
\]
For the diagonal parallel variation this is exactly the derivative of the spectral angle \(d(\arctan f/\pi)/df\), derived independently rather than imposed. This is a linear-source coefficient, not a calculation of a four-photon amplitude.

**Off-shell qualification.** The mixed primaries have \(L_0=h\pm\arctan f/\pi\), where h is physical normal separation in SWY units. At nonzero f they cannot both be on shell at the same ordinary separation. The calculation is of the pair-normalized local horizontal primary correlation with PCO on the **on-shell D3 wave**, after stripping the stated external-radius powers. A diagonal threshold branch can be on shell at an appropriate real h, and the other defined by analytic continuation; the off-diagonal matrix is not an on-shell two-species scattering assertion. At finite stubs the external factors must be restored. A smooth cocycle frame fixes the relative ladder phases; other frames require corresponding transformations. No normalized interacting annulus, full BV/PCO section or source-dependent measure is fixed by this result.

## 2. Conditional angular connection obstruction

Let \(\mathbf f=f\,n\), \(f>0\), \(t=\arctan f/\pi\). The geometrical spectral two-state matrix is \(T=t\,n\cdot\sigma\). Its Cartesian derivative on a fixed parallel axis has coefficients
\[
 c_\parallel=\frac1{\pi(1+f^2)},\qquad c_\perp=\frac{\arctan f}{\pi f}.
\]
After rephasing the cubic as above, its transverse coefficient is also \(c_\parallel\), not \(c_\perp\). For an identification \(D_iT=\partial_iT+[A_i,T]\) with this current in a smooth Cartesian retained two-state chart, a compensating angular connection is
\[
 A_i=i a(f)(n\times e_i)\cdot\sigma,\qquad
 a(f)=\frac{c_\perp-c_\parallel}{2t}
 =\frac12\left[\frac1f-\frac{1}{(1+f^2)\arctan f}\right]
 =f/3+O(f^3).
\]
At \(n=e_3\), the commutators of \(A_1=i a\sigma_2,A_2=-i a\sigma_1\) with \(T=t\sigma_3\) change the transverse coefficient by exactly \(c_\parallel-c_\perp\). At the origin the Lie algebra connection is smooth, with curvature crossing two Cartesian flux directions
\[
 F_{ij}(0)=\partial_iA_j-\partial_jA_i+[A_i,A_j]
 =\frac{2i}{3}\epsilon_{ijk}\sigma_k .
\]
A smooth rotationally equivariant ambiguity commuting with T has su(2) part proportional to \(i f_i(\mathbf f\cdot\sigma)\) to leading nonzero order, and an identity term proportional to \(i f_i I\). Neither cancels this transverse curvature at the origin. More generally the linear term of a smooth commuting su(2) correction must be \(i b_i\mathbf f\cdot\sigma\): a linear map taking every vector to a parallel vector is scalar. Its origin curvature only spans \(\sigma_i,\sigma_j\), not \(\sigma_k\) for distinct i,j,k. Thus no smooth **flat** pure retained unitary connection realizes all those covariant derivatives under this identification. An ordinary basis transform on the whole Hilbert space can of course yield a curved projected connection after eliminating other modes.

This is a conditional diagnostic on the source dictionary and smooth lift of the local directed current, **not a calculation of the physical BRST Berry curvature**. It is not licensed to infer an anomaly or claim an obstruction to the full string transition. A separate concurrent lane (D455) is investigating the normalized free-strip mode connection and its Fock extension; it independently finds the same coefficient in the one-particle projected connection. Its full Fock/BRST source matching has not been established, and is not counted here as independent verification of the physical source. Ordinary D451 normal mass angular transport provides a distinct example of how missing inverse-matrix partner terms arise.

## 3. Actual hard-wave normalization from DBI

At the same Euclidean anti-selfdual background use \(\mathcal F=2\pi\alpha'F_{\rm phys}\) and \(v_\pm=\mathcal F_\pm:\mathcal F_\pm/4\), with \(\mathcal F_\pm=(\mathcal F\pm *\mathcal F)/2\). The exact determinant is \(1+2(v_++v_-)+(v_+-v_-)^2\). Expand its square root about \(v_-=u,v_+=0\), including arbitrary small fluctuations \(b=\delta\mathcal F\). The quadratic term (tension stripped) is
\[
 \frac14\left[b_-:b_-+\frac{1-u}{1+u}b_+:b_+\right]
 =\frac{b:b-u\,b:*b}{4(1+u)}.
\]
The second term on the right is topological at fixed constant background. With any constant axion it changes a topological term, not the photon kinetic residue. The Maxwell kinetic coefficient is \(1/(1+u)\) times the vacuum one, consistent with Seiberg–Witten open metric \(G=(1+u)g\), open coupling \(G_s=g_s(1+u)\). Four-dimensional Maxwell kinetic contractions are invariant under the common conformal metric factor. Thus a canonically normalized hard wave at the background has physical field strength \(\delta F_{\rm phys}=g_{\rm YM}(0)\sqrt{1+u}\,\delta F_{\mathrm{can},f}\) at fixed closed coordinates, rather than the vacuum conversion. The finite-angle mixed-current ratio for such a hard wave is \((1+u)^{-1/2}\) instead of \((1+u)^{-1}\).

For four hard legs the conversion from vacuum-referenced external wave normalisations to finite-background ones multiplies the amplitude at fixed f by \((1+u)^2\). Its coefficient of u is shifted by twice the zero-background amplitude. For six hard legs the factor is \((1+u)^3\). This is not a change of a physical S-matrix at fixed variables; it exhibits the source-normalization contributions that must be transported when comparing finite-flux background derivatives with vacuum hard/soft marks. The Goldstino charge convention and all bulk legs must also be transported. The calculation is in the Euclidean or analytically continued complex chiral background near zero f. A real Lorentzian selfdual finite electromagnetic field is not implied; the continued quadratic residue is the analytic calibration relevant here.

## 4. Why the absolute ordinary-order correction is still unknown

D448's two candidate one-particle traces have the same normalized relative coefficients but distinct flux-independent quantum terms, \(\gamma=-2,-10\), in a family
\[
 Z(u)=e^{a u/(1+u)}(1+H u+\cdots)(1+\gamma/a+\cdots),\qquad a=4\pi y.
\]
At fixed 2n marks its relative coefficient in units 1/a is \(d_n=-n(n-1)+Hn+\gamma\). No relative photon ratio or tree-level source derivative can determine γ. In particular a source-independent factor 1+κ/a leaves every tree current and relative row intact. The finite-background hard-wave conversion above also shows why an isolated-state Goldstino prefactor alone does not identify H for a physical mark.

A genuinely independent quantum datum is an absolute, charge-one R² or D²RF² ordinary-order coefficient together with its independently established closed-leg transport to the same physical measure. One cannot identify those protected coefficients with the n=0 and n=1 rows by fiat: if all n=0,1,2 were the same naive family and all three uncorrected, then d0=d1=0 would force γ=H=0, giving d2=−2. This is a contradiction of that simple common-family **assumption**, not of the protected-curvature results. Independent closed-leg/source terms or a different physical response family are necessary. A direct actual ordinary-order quantum marked density, including retained and exceptional contacts in one common source scheme, would break the absolute-factor ambiguity; the present disk cannot.

**What remains.** The off-shell source/antifield lift, simultaneous marked contours, higher mixed sectors, quantum density and independent physical leg maps remain unproved. The finite-angle cubic and DBI Hessian are actual local controls, and the curvature calculation is a conditional obstruction to one simple source connection. No physical half-order, ordinary-order photon correction or all-coupling theorem follows. No priority or outreach claim.
