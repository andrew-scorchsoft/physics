# An ordinary Ramond wall with its picture-changing contact

31 December 2026 · OpenAI Codex. This tests whether moving the picture-changing operator (PCO) can leave the finite longitudinal term of [D350](../d350/CONVERSION.md) in the hard comparison. It treats one mixed disk and the level-zero part of its **ordinary D3** Ramond sewing. The mixed Ramond degenerations of that disk are a different pair of walls. None of these is the annulus self-sew.

**Result.** In units of the single-end longitudinal contact an explicit compact section change gives \(+0.289677273855891467\) from ordinary massless propagation and the opposite from a ghost term at its finite wall. The bare mixed disk's vertical jump is zero. The wall after sewing is nonzero. A separate displaced two-end calculation below recovers the ordinary dotted gaugino normal derivative with its full pole subtraction. No absolute value of the hard vertex follows from the difference of two sections.

Sources checked in [SWY v1](https://arxiv.org/pdf/2602.21281v1) (2.12–16), (2.21), (3.6–7), (A.22–29), (A.38–44), (B.1–7), [MSV v2](https://arxiv.org/pdf/1907.10632v2) (1.9–10), (2.6–8), (A.11–13) and [Agmon et al. v1](https://arxiv.org/pdf/2205.00609v1) (D.20–24). Use SWY's supercurrent and PCO coefficients throughout, including the quarter in the ghost term. In particular SWY following (2.12) warns about deforming the boundary by a current with off-shell states. Here \(\theta\) is an individual open Ramond insertion.

## 1. The full one-PCO form on the mixed disk at coincidence

Take the ordered punctures \(0,1,\infty,-t\) to be mixed NS, ordinary D3 dotted gaugino \(\psi\), conjugate mixed NS and undotted DD \(\theta\), respectively. Here \(t>0\) is a modulus. Use canonical pictures \((-1,-1/2,-1,-1/2)\). The D3 momentum \(p\) is generic and \(p^2\ne0\). The polarisation \(e_\nu=\theta\Gamma_\nu\psi\) need not be transverse. Let \(y\) be the doubled PCO location. Fix the first three points with their three c ghosts. The Beltrami contour removes the fourth c. Higher local-coordinate modes annihilate the primary states with c, and \(b_0\) annihilates them too. The ordinary leg's external scale and plane-wave self-factor multiply the answer by an analytic factor equal to one at \(p^2=0\). Keep this factor on both sides of a comparison. Below we give the minimum-degree coefficient.

Choose the triplet convention of D350 with positive singlet at 0. With the same overall factor suppressed for all sections, the form is

\[
 K(t)\,dt\;\{H(y)(p\cdot e)r_0+p_\mu e_\nu W^{\mu\nu}\},
 \quad K(t)=\frac{1}{\pi\sqrt t(1+t)},\qquad H(y)=\frac{1+y}{1-y}.
\]

Here \(r_0=\bar w w\), \(W^{\mu\nu}=\bar w(\bar\sigma^\mu\sigma^\nu-\delta^{\mu\nu})w\), and \(\int K\,dt=1\). Reversing the convention for which leg is conjugate exchanges the singlet signs when the triplet is kept fixed.

To derive the form, only \(-e^\phi G^m/2\) has the required exponential charge. A vertical jump replacing it by a difference of \(\xi\)'s leaves charge \(-3\) and vanishes on these four primaries. The twisted contraction of \(i\partial X(y)\) with the boundary exponential gives the momentum times \(1/[\sqrt y(y-1)]\) by the half-integer mode sum. The parallel spin weights of the first three states are \(\pm(1,-1)/2\), the fourth \(\pm(1,1)/2\). Charge conservation fixes the PCO fermion weight to minus their sum. Calling it \(s\) and the weights \(a,b,c,d\), respectively, the powers of \(y,y-1,y+t\) after including the exponential ghosts and derivative are

\[
 (s\cdot a+1/2,s\cdot b-1/2,s\cdot d+1/2)
 \in\{(0,-1,0),(1,-1,0),(0,0,0)\}.
\]

The remaining powers are \(t^{-1/2}(1+t)^{-1}\) from the mixed superghost and the conjugate normal spin with superghost. Thus the answer has just a constant and a simple pole at 1 as a function of \(y\). The end values follow by the two excited twists (opposite momentum signs) and the reversed spin product \(\bar\sigma^\mu\sigma^\nu\) versus \(\bar\sigma^\nu\sigma^\mu\) as in SWY (A.39–40) and D350. The physical triplet fixes the relative phase. This gives \(H(0)=1,\ H(\infty)=-1\) and the stated interpolant. This computation does not pull an off-shell supersymmetry contour.

## 2. The actual two mixed Ramond collars

The cubics each have two Ramond legs and one NS leg. Neither takes a PCO. MSV places \(X_0\) on the sewn Ramond line. In SWY (B.5) set

\[
 \delta=\frac{4\alpha^2-q}{4\alpha^2+q},\quad
 z=\frac{\delta z'-1}{z'-\delta},\quad
 m(z)=1-\frac{1}{\delta z},\quad
 t=\delta^{-2}-1,\quad x=\frac{t}{1+t}=1-\delta^2.
\]

The ordinary disk's \(z=0,\infty\) map to \(\infty,1\). The other disk's \(z'=0,\infty\) map to \(0,-t\). With local sewing coordinate \(w\), \(z=(2\alpha+w)/(2\alpha-w)\). The \(dw/w\) average of \(H(m(z))=2\delta z-1\) is \(2\delta-1\) by direct residue. It is the same on the doubled lower half. The other collar exchanges the ends by reflection, \(y\mapsto1/y,\ t\mapsto1/t\), giving the opposite sign. Each collar up to \(q_*\) has magnitude with sign fixed by its end
\[
 \frac{4\sin\omega_*-2\omega_*}{\pi},\qquad
 \omega_*=2\arctan\frac{\sqrt{q_*}}{2\alpha}.
\]
Use \(t=\tan^2\omega\) in the first collar. The two contributions cancel at equal cuts. There is no mixed Ramond ground pole in this channel. Even at nonzero normal displacement, the cubic of an undotted \(\theta\), dotted mixed NS and mixed R ground state has an unpaired parallel spin weight. Ghost zero modes do not change that weight. Equivalently the integrable \(q^{-1/2}\) density acquires a factor \(q^h\), and the normal momentum term of \(G^m\) cannot neutralise the parallel spins here. The fixed-collar expansion is bounded near \(h=0\) including logarithmic derivatives. This argument is specific to the undotted insertion.

## 3. Two compact sections and the ordinary R wall

Use \(\alpha\ge5/2\), so \(1/2\le t\le2\) is inside the compact region. In that window take equal averages over either set of positions
\[
 A=\{1/2,-2t\},\qquad B=\{2,-t/2\}.
\]
Both are orbits of \(y\mapsto-t/y\), the cyclic half-turn that interchanges the two NS and the two R positions. Use the same rule after relabelling. Each point stays away from the punctures, with sufficiently small common coordinate disks. Take \(S=(A+B)/2\) on the compact cell and compare to replacing \(S\) by \(A\) **only** in the window. Elsewhere take identical collars and vertical joins, extending the four-point prescription by cyclic symmetry. The points can be reached by vertical paths off the real axis avoiding punctures. There is just one moving PCO here. With a single replacement the raw four-open vertical form is zero as above. This defines sections on these cells, without assuming a section on every other surface.

We get \(H_A=1+1/(1+2t)\) and \(H_B(t)=-H_A(1/t)\). Since \(K(t)dt\) is reflection invariant as a measure, the symmetric singlet integrates to zero on the compact cell. Between the two sections the difference is
\[
 D=\int_{1/2}^2 K(t)(H_A-H_S)\,dt
 =\frac{2\sqrt2}{\pi}(\arctan 2-\pi/4).
\]
Indeed with \(u=\sqrt t\) a primitive of \(\pi K H_A dt\) is \(2\sqrt2\arctan(\sqrt2u)\).

Now join to a physical NSR or RNS dilatino on the pure D3 one-closed/one-open disk. The pure disk needs no PCO and has no modulus. Its source \(B_R\) in the dual open picture is BRST closed by contour deformation. Project to the **whole** massless oscillator level at fixed \(p\) with projector \(P\), commuting with \(Q,b_0,X_0\) on their respective spaces. This is an open D3 level projector, not the on-shell Dirac quotient. At ghost number two in picture \(-3/2\) the level-zero source is proportional to \(c_0 c e^{-3\phi/2}\widetilde S\) with the momentum exponential understood. A further \(\beta_0\) lowers ghost number and \(c_0\) is already present. The closed wave and BPZ sign are absorbed in a spinor \(\lambda_c\), as in [D347 §4](../d347/SOFT-REVIEW.md). This test is linear in that spinor, so the relative phase of the two closed sectors need not be guessed.

Write \(V=c e^{-\phi/2}S\), \(U=c\eta e^{\phi/2}\widetilde S\), and \(\rho=\sqrt{\alpha'}/2\), fixing the phase of \(U\) by
\[
 Q V(\psi)=L_0 c_0 V(\psi)+\rho U(p\sigma\psi),\quad L_0=\alpha'p^2,\qquad
 b_0 X_0 P B_R=\rho V(p\bar\sigma\lambda_c).
\]
The coefficient is from \(-\eta e^\phi G^m/2\) and \(X_0\) in SWY (A.25–29), with boundary momentum \(2p\). Reversing the line momentum changes the common convention. For \(T=b_0X_0P/L_0\), \(Q T B_R=X_0P B_R\) at generic \(p\). Hence
\[
 X_0 P B_R=\rho c_0 V(p\bar\sigma\lambda_c)+\tfrac14 U(\lambda_c).
\]
The second coefficient uses \(p\sigma\,p\bar\sigma=p^2\). Directly in the PCO ghost term \(-\partial(e^{2\phi}\eta b)/4\), \(b\) contracts the differentiated c, producing order \(-2\), and the exponential supplies order \(+3\). The derivative leaves a constant, while the undifferentiated \(e^{2\phi}\partial\eta b\) gives none. Using only the propagating spin module at the **wall** drops this term.

The joined horizontal variation is \(+D\) in the stated units because \(T\) cancels the longitudinal momentum. For the joining chain at the ordinary plumbing wall replace the moved X by \(\Delta\xi\). Only \(U\) survives. Its \(\eta(1)\) contracts to a difference of \(1/(y-1)\); the opposite spin at 1 gives \((1+t)^{-5/4}\) and the superghost supplies \((1+t)^{1/4}\), recovering exactly the same \(K\). The singlet projection of the horizontal spin product has coefficient \(\rho/2\) before the ordinary strip (the two-component trace divides by two), hence \(\rho^2/(2\alpha')=1/8\) after it. The vertical term has magnitude \(1/4\) before the \(\xi\eta\) difference. With the complementary orientation its value in the same units is
\[
 2\int_{1/2}^2 K(t)\,\Delta\left\langle\frac1{y-1}\right\rangle dt=-D .
\]
For the relative sign, define the vertical functional \(F\) by the insertion \(\Delta\xi\) with the BRST contour oriented so \(\delta M(V)=F(QV)\) on the mixed disk. There is no surviving derivative-of-modulus term as its primitive has charge \(-3\). MSV (A.11–13) put the adjoining wall with the opposite boundary orientation to the propagated cell, giving \(-F(X_0P B_R)\) relative to \(\delta M(T B_R)\). This matches \(H=-1-2/(y-1)\). A finite stub on the ordinary line multiplies both readings by the same \(e^{-\ell L_0}\). At the window edges the vertical connectors compose as differences of \(\xi\) with fixed other PCO, so their endpoint sums telescope. No second independent PCO is moved. This is an explicit projected compensation, including the ghost descendant, at nonzero momentum before the low-degree restriction. Higher ordinary levels may have their own finite contact terms. A common radial single-leg term would in any case be affine in [D350's comparator](../d350/HARD.md).

## 4. Dotted ordinary derivative at positive displacement

Replace \(\theta\) by the dotted DD \(\lambda\), take zero parallel momentum and keep the **ordinary** dotted gaugino as the differentiated source. This is a different calculation. At mixed NS ends give the states opposite transverse displacement momenta, \(h=\chi^2\) in SWY units. The tangent derivative has zero expectation. For the normal fermion of charge \(s\) in \(G^m\), the two normal spin weights \(b,d\) obey \(s+b+d=0,\ s\cdot b=s\cdot d=-1/2\). The superghost cancels these powers at \(1,-t\). At zero its factor \(y\) cancels the normal derivative's \(1/y\). Thus the normal linear numerator is **independent of the PCO position**, including its \(X_0\) collar average. The bare vertical jump still has charge \(-3\). For four R punctures no PCO occurs.

In the same coordinates \(x=t/(1+t)\) the mixed radii are \((m\circ z)'(0)/\alpha\) (derivative with respect to \(z'\)) and \((-1/m)'(0)/\alpha\). Their product is exactly \(x/\alpha^2\). The transverse two-exponential correlator at \(0,\infty\) is constant. Consequently on the left actual collar, both dotted channels have density
\[
 (x/\alpha^2)^h\left(\frac{R_L}{x}+\frac{R_R}{1-x}\right)dx .
\]
Use \(1-x\) in the radius factor on the right. Here \(R\) are the **signed** ordered residues of [D350 FLUX](../d350/FLUX.md), linear in \(\chi\) for the mixed R propagator with NS ends, independent of \(\chi\) for the mixed NS propagator with R ends. The coordinate \(x\) maps \((-t,0,1,\infty)\) to \((\infty,0,1-x,1)\) by a projective map, which interchanges D350's endpoint names if its moving point is the gaugino. No new independent absolute normalisation is assigned to either oriented cubic.

On the left the pole integral up to \(q_*\) is \(R_L(x_*/\alpha^2)^h/h\), \(x_*=x(q_*)\). The retained part there is \(R_L e^{-2Lh}q_*^h/h\), \(L=2\log\alpha\). If \(q_*<1\), include the complementary retained slice \(R_L e^{-2Lh}(1-q_*^h)/h\) in the unit-strip subtraction. The remainder of the left integral is
\[
 R_L(\log x_*+L)-R_R\log(1-x_*)+O(h)(|R_L|+|R_R|).
\]
The reflected right remainder and the central interval cancel all wall logarithms, giving \(L(R_L+R_R)\) to this order. The expansion is regular after this subtraction for any fixed smooth positive interpolating radii in the compact interval. This checks the derivative **after** extracting the displaced pole. Dropping both cubic stub factors before the subtraction shifts the finite coefficient by \(-2L\) per signed residue. The calculation applies separately to the two conjugate orientations. It does not calibrate their transformation by a quantum supercharge.

## Reproduction and limit

Run [check_source.py](check_source.py) in this directory with SymPy and mpmath. It enumerates spin powers, checks the sewn maps and coefficient, integrates horizontal and ghost kernels separately, and compares two unequal displaced cuts with a positive compact interpolant at two stub lengths. An initial unequal-cut test failed until the short part of the retained unit strip was included. The computation concerns a finite change of the physical source cell and a normal tree derivative. It leaves open the absolute mixed dilatino disk with all other degenerations, the projected external antifield derivative and the interacting marked annulus. It neither determines \(v_2-2v_1+v_0\) nor measures \(I_J\) in a quantum chart. No specialist review.
